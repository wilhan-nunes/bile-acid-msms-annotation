"""GNPS2 / MZmine input files: feature (quant) table, library matches, network graphml.

Three optional inputs that sit alongside the MS/MS spectrum:

  * quant table   -- MZmine / IIMN feature table with per-sample peak areas
  * library hits  -- GNPS2 library-search TSV (or the library columns of the graphml)
  * graphml       -- GNPS2 molecular-network export

They are *context*, never ground truth. Library matches in particular are only a
hypothesis to be reconciled with the skill's own reasoning (see SKILL.md); nothing
here turns a library name into an annotation.

Join key: for GNPS2 feature-based jobs the graphml node id, the quant table `row ID`
and the library-hit `query_scan` are the same integer (checked on one real job:
node 1 = row ID 1 = query_scan 1, m/z 476.3058, RT 2.47 min). When the user's spectrum
does not carry that id, `resolve_feature` falls back to precursor m/z + RT and reports
an ambiguous match as ambiguous rather than choosing.

Units: quant-table retention time is in **minutes** (MZmine convention); the graphml
`RTMean` attribute is in seconds. Everything exposed here uses minutes.
"""

from __future__ import annotations

import csv
import os
import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from typing import Iterable, Optional, Sequence

import numpy as np


class InputFormatError(ValueError):
    """An input file is not in a shape this module understands. The message says why."""


# --------------------------------------------------------------------------
# Small helpers
# --------------------------------------------------------------------------

_NULLS = {"", "n/a", "na", "nan", "none", "null"}


def _clean(value) -> Optional[str]:
    if value is None:
        return None
    text = str(value).strip()
    return None if text.lower() in _NULLS else text


def _float(value) -> Optional[float]:
    text = _clean(value)
    if text is None:
        return None
    try:
        return float(text)
    except ValueError:
        return None


def _int(value) -> Optional[int]:
    number = _float(value)
    return None if number is None else int(round(number))


def _bool(value) -> Optional[bool]:
    text = _clean(value)
    if text is None:
        return None
    return text.lower() in ("true", "1", "yes")


def normalize_adduct(label) -> Optional[str]:
    """One spelling per adduct: `[M+NH3+H]1+` and `[M+NH4]+` are the same ion.

    GNPS2 writes charge as `1+` and ammonium as `NH3+H`; MZmine and the rest of this
    skill use `+` and `NH4`. Unrecognised labels are returned unchanged (cleaned), not
    dropped.
    """
    text = _clean(label)
    if text is None:
        return None
    text = text.replace(" ", "")
    match = re.match(r"^\[(.+)\](\d*)([+-])$", text)
    if not match:
        return text
    core, charge, sign = match.groups()
    core = core.replace("+NH3+H", "+NH4").replace("+H+NH3", "+NH4")
    charge = "" if charge in ("", "1") else charge
    return f"[{core}]{charge}{sign}"


def is_ammonium_adduct(label) -> bool:
    return normalize_adduct(label) == "[M+NH4]+"


def _sniff_delimiter(path: str) -> str:
    with open(path, "r", encoding="utf-8-sig", errors="replace") as handle:
        first = handle.readline()
    return "\t" if first.count("\t") >= first.count(",") and "\t" in first else ","


def _pick(header_map: dict, aliases: Sequence[str]) -> Optional[str]:
    """First alias present in the header (case/space-insensitive), as the real column name."""
    for alias in aliases:
        key = alias.strip().lower()
        if key in header_map:
            return header_map[key]
    return None


# --------------------------------------------------------------------------
# Quant / feature table
# --------------------------------------------------------------------------

@dataclass
class FeatureRow:
    row_id: int
    mz: float
    rt_min: float
    correlation_group: Optional[str] = None
    network: Optional[str] = None
    best_ion: Optional[str] = None          # normalized adduct label
    neutral_mass: Optional[float] = None
    is_isf: Optional[bool] = None            # in-source fragment flag (aligned-features table)
    isf_parent_id: Optional[int] = None
    partners: Optional[str] = None
    total_area: float = 0.0

    def to_dict(self) -> dict:
        return {
            "row_id": self.row_id, "mz": self.mz, "rt_min": self.rt_min,
            "correlation_group": self.correlation_group, "network": self.network,
            "best_ion": self.best_ion, "neutral_mass": self.neutral_mass,
            "is_isf": self.is_isf, "isf_parent_id": self.isf_parent_id,
            "partners": self.partners, "total_area": self.total_area,
        }


class QuantTable:
    """MZmine/IIMN feature table: one row per feature, one area column per sample."""

    def __init__(self, rows: list, areas: np.ndarray, sample_names: list, source: str = ""):
        self.rows = rows
        self.areas = areas                      # shape (n_rows, n_samples), 0 = not detected
        self.sample_names = sample_names
        self.source = source
        self._by_id = {row.row_id: i for i, row in enumerate(rows)}
        self._mz = np.array([row.mz for row in rows], dtype=float)
        self._rt = np.array([row.rt_min for row in rows], dtype=float)

    def __len__(self) -> int:
        return len(self.rows)

    def by_id(self, row_id: int) -> Optional[FeatureRow]:
        index = self._by_id.get(row_id)
        return None if index is None else self.rows[index]

    def areas_for(self, row_id: int) -> Optional[np.ndarray]:
        index = self._by_id.get(row_id)
        return None if index is None else self.areas[index]

    def find(self, mz: float, rt_min: Optional[float], mz_tol: float = 0.01,
             rt_tol_min: float = 0.1) -> list:
        """Features at this m/z (and RT, when given), nearest first."""
        mask = np.abs(self._mz - mz) <= mz_tol
        if rt_min is not None:
            mask &= np.abs(self._rt - rt_min) <= rt_tol_min
        indices = np.nonzero(mask)[0]
        if rt_min is None:
            order = sorted(indices, key=lambda i: abs(self._mz[i] - mz))
        else:
            order = sorted(indices, key=lambda i: (abs(self._rt[i] - rt_min), abs(self._mz[i] - mz)))
        return [self.rows[i] for i in order]

    def coeluting_with(self, row: FeatureRow, rt_tol_min: float = 0.05) -> list:
        """Other features that co-elute with `row`: same correlation group, or within the RT window."""
        out = []
        for other in self.rows:
            if other.row_id == row.row_id:
                continue
            same_group = (row.correlation_group is not None
                          and other.correlation_group == row.correlation_group)
            if same_group or abs(other.rt_min - row.rt_min) <= rt_tol_min:
                out.append(other)
        return out


_QUANT_ID = ("row ID", "row_id", "feature_id", "id")
_QUANT_MZ = ("row m/z", "mz", "m/z")
_QUANT_RT = ("row retention time", "rt", "retention time", "rt_min")


def load_quant_table(path: str, load_areas: bool = True) -> QuantTable:
    """Read an MZmine/IIMN feature table (`... Peak area` columns) or the aligned-features CSV.

    Needs `row ID`, `row m/z` and `row retention time`; area columns are those ending in
    ` Peak area`. Optional columns (ion-identity `best ion`/`adduct`, `neutral M mass`/
    `parent_mass`, `correlation group ID`, `is_isf`, ...) are used when present.
    """
    delimiter = _sniff_delimiter(path)
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle, delimiter=delimiter)
        try:
            header = next(reader)
        except StopIteration:
            raise InputFormatError(f"{path} is empty")

        header_map = {name.strip().lower(): name for name in header}
        index_of = {name: i for i, name in enumerate(header)}

        id_col = _pick(header_map, _QUANT_ID)
        mz_col = _pick(header_map, _QUANT_MZ)
        rt_col = _pick(header_map, _QUANT_RT)
        missing = [label for label, col in
                   (("row ID", id_col), ("row m/z", mz_col), ("row retention time", rt_col)) if col is None]
        if missing:
            raise InputFormatError(
                f"{os.path.basename(path)} does not look like an MZmine/IIMN feature table: "
                f"missing column(s) {missing}. First columns found: {header[:8]}"
            )

        optional = {
            "group": _pick(header_map, ("correlation group ID",)),
            "network": _pick(header_map, ("annotation network number",)),
            "best_ion": _pick(header_map, ("best ion", "adduct")),
            "neutral": _pick(header_map, ("neutral M mass", "parent_mass")),
            "isf": _pick(header_map, ("is_isf",)),
            "isf_parent": _pick(header_map, ("isf_parent_id",)),
            "partners": _pick(header_map, ("partners",)),
        }
        area_cols = [name for name in header if name.strip().lower().endswith(" peak area")]
        area_idx = [index_of[name] for name in area_cols]

        rows, area_rows = [], []
        for line_number, record in enumerate(reader, start=2):
            if not record:
                continue

            def cell(col):
                if col is None:
                    return None
                i = index_of[col]
                return record[i] if i < len(record) else None

            row_id = _int(cell(id_col))
            mz = _float(cell(mz_col))
            rt = _float(cell(rt_col))
            if row_id is None or mz is None or rt is None:
                raise InputFormatError(
                    f"{os.path.basename(path)} line {line_number}: row ID / m/z / retention time "
                    f"is missing or not numeric ({record[:3]})"
                )

            areas = np.zeros(len(area_idx), dtype=np.float32)
            if load_areas:
                for j, i in enumerate(area_idx):
                    if i < len(record):
                        value = _float(record[i])
                        if value is not None:
                            areas[j] = value
            rows.append(FeatureRow(
                row_id=row_id, mz=mz, rt_min=rt,
                correlation_group=_clean(cell(optional["group"])),
                network=_clean(cell(optional["network"])),
                best_ion=normalize_adduct(cell(optional["best_ion"])),
                neutral_mass=_float(cell(optional["neutral"])),
                is_isf=_bool(cell(optional["isf"])),
                isf_parent_id=_int(cell(optional["isf_parent"])),
                partners=_clean(cell(optional["partners"])),
                total_area=float(areas.sum()),
            ))
            area_rows.append(areas)

    matrix = np.vstack(area_rows) if area_rows else np.zeros((0, len(area_idx)), dtype=np.float32)
    samples = [re.sub(r"\s+peak area$", "", name, flags=re.IGNORECASE) for name in area_cols]
    return QuantTable(rows, matrix, samples, source=path)


# --------------------------------------------------------------------------
# Library matches
# --------------------------------------------------------------------------

@dataclass
class LibraryHit:
    """One library match for one query feature. A hypothesis, not an annotation."""

    query_id: Optional[int]
    name: Optional[str]
    adduct: Optional[str] = None
    cosine: Optional[float] = None
    matched_peaks: Optional[int] = None
    mass_diff: Optional[float] = None
    query_precursor_mz: Optional[float] = None
    library_precursor_mz: Optional[float] = None
    smiles: Optional[str] = None
    inchi: Optional[str] = None
    ion_mode: Optional[str] = None
    library_quality: Optional[str] = None
    spectrum_id: Optional[str] = None
    source: str = ""

    def to_dict(self) -> dict:
        return dict(self.__dict__)


_LIB_ALIASES = {
    "query_id": ("query_scan", "#Scan#", "scan", "feature_id", "row ID"),
    "name": ("NAME", "Compound_Name", "library_compound_name"),
    "adduct": ("ADDUCT", "Adduct"),
    "cosine": ("cosine", "MQScore"),
    "matched_peaks": ("matched_peaks", "SharedPeaks"),
    "mass_diff": ("delta_mz", "MassDiff"),
    "query_precursor_mz": ("query_precursor_mz", "SpecMZ"),
    "library_precursor_mz": ("library_precursor_mz",),
    "smiles": ("SMILES", "Smiles"),
    "inchi": ("INCHI", "InChI"),
    "ion_mode": ("IONMODE", "IonMode"),
    "library_quality": ("LIBRARYQUALITY", "LibraryQualityString"),
    "spectrum_id": ("USI", "SpectrumID", "SPECTRUMID"),
}


def load_library_hits(path: str) -> dict:
    """GNPS2 library-search table -> {query id: [LibraryHit, best cosine first]}."""
    delimiter = _sniff_delimiter(path)
    hits: dict = {}
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        if not reader.fieldnames:
            raise InputFormatError(f"{path} is empty")
        header_map = {name.strip().lower(): name for name in reader.fieldnames}
        columns = {key: _pick(header_map, aliases) for key, aliases in _LIB_ALIASES.items()}
        if columns["query_id"] is None or columns["name"] is None:
            raise InputFormatError(
                f"{os.path.basename(path)} does not look like a GNPS2 library-match table: "
                f"needs a query id column (one of {_LIB_ALIASES['query_id']}) and a compound-name "
                f"column (one of {_LIB_ALIASES['name']}). Found: {list(reader.fieldnames)[:8]}"
            )

        def col(row, key):
            return row.get(columns[key]) if columns[key] else None

        for row in reader:
            query_id = _int(col(row, "query_id"))
            if query_id is None:
                continue
            hits.setdefault(query_id, []).append(LibraryHit(
                query_id=query_id,
                name=_clean(col(row, "name")),
                adduct=normalize_adduct(col(row, "adduct")),
                cosine=_float(col(row, "cosine")),
                matched_peaks=_int(col(row, "matched_peaks")),
                mass_diff=_float(col(row, "mass_diff")),
                query_precursor_mz=_float(col(row, "query_precursor_mz")),
                library_precursor_mz=_float(col(row, "library_precursor_mz")),
                smiles=_clean(col(row, "smiles")),
                inchi=_clean(col(row, "inchi")),
                ion_mode=_clean(col(row, "ion_mode")),
                library_quality=_clean(col(row, "library_quality")),
                spectrum_id=_clean(col(row, "spectrum_id")),
                source=os.path.basename(path),
            ))

    for query_hits in hits.values():
        query_hits.sort(key=lambda h: -(h.cosine if h.cosine is not None else -1.0))
    return hits


# --------------------------------------------------------------------------
# Network graphml
# --------------------------------------------------------------------------

@dataclass
class NetworkNode:
    node_id: str
    mz: Optional[float] = None
    rt_min: Optional[float] = None
    best_ion: Optional[str] = None
    neutral_mass: Optional[float] = None
    component: Optional[int] = None
    ion_mode: Optional[str] = None
    library_name: Optional[str] = None
    library_adduct: Optional[str] = None
    library_score: Optional[float] = None
    library_shared_peaks: Optional[int] = None
    library_mass_diff: Optional[float] = None
    library_spectrum_id: Optional[str] = None
    library_smiles: Optional[str] = None
    feature_keys: tuple = ()          # other ids the file gives this node (cluster index, name, ...)

    def to_dict(self) -> dict:
        out = dict(self.__dict__)
        out["feature_keys"] = list(self.feature_keys)
        return out


@dataclass
class NetworkEdge:
    source: str
    target: str
    cosine: Optional[float]
    mass_difference: Optional[float]  # the file's stored delta, as written; its sign is not trusted
    edge_type: Optional[str] = None
    scan1: Optional[str] = None
    scan2: Optional[str] = None


# Signed delta between two nodes: agreement window for the file's stored |delta|.
EDGE_ATTR_AGREE_DA = 0.005


class Network:
    def __init__(self, nodes: dict, edges: list, source: str = "", edges_filtered: bool = False,
                 fields_used: Optional[dict] = None, focus_scope: Optional[str] = None):
        self.nodes = nodes
        self.edges = edges
        self.source = source
        self.edges_filtered = edges_filtered
        self.fields_used = fields_used or {}
        self.focus_scope = focus_scope
        self._adjacency: dict = {}
        for edge in edges:
            self._adjacency.setdefault(edge.source, []).append(edge)
            self._adjacency.setdefault(edge.target, []).append(edge)
        # Feature id -> node, from the alternative id attributes. Cytoscape exports key nodes by
        # SUID and keep the GNPS feature id in "name" / "shared name"; only unique keys are used.
        index: dict = {}
        for node in nodes.values():
            for key in set(node.feature_keys):
                index.setdefault(key, []).append(node.node_id)
        self._by_feature_key = {k: v[0] for k, v in index.items() if len(v) == 1}

    @property
    def mass_data(self) -> str:
        """'nodes' (node m/z present: signed deltas), 'edges_only' (only the stored |delta|) or 'none'."""
        if any(node.mz is not None for node in self.nodes.values()):
            return "nodes"
        if any(edge.mass_difference is not None for edge in self.edges):
            return "edges_only"
        return "none"

    def node(self, node_id) -> Optional[NetworkNode]:
        node = self.nodes.get(str(node_id))
        if node is None:
            key = self._by_feature_key.get(str(node_id))
            node = self.nodes.get(key) if key is not None else None
        return node

    def node_key(self, node_id) -> Optional[str]:
        """The graphml node id for a feature id (itself when it is already a node id)."""
        node = self.node(node_id)
        return None if node is None else node.node_id

    def neighbors(self, node_id) -> list:
        """[(neighbour node, edge)] for one node, strongest cosine first."""
        node_id = self.node_key(node_id) or str(node_id)
        out = []
        for edge in self._adjacency.get(node_id, []):
            other = edge.target if edge.source == node_id else edge.source
            neighbour = self.nodes.get(other)
            if neighbour is not None:
                out.append((neighbour, edge))
        out.sort(key=lambda pair: -(pair[1].cosine or 0.0))
        return out

    def signed_delta(self, from_id: str, edge: NetworkEdge) -> dict:
        """delta = m/z(from_id) - m/z(other end), computed from the two nodes' m/z.

        The file's stored edge delta is kept only as a check: its sign is not consistent between
        exports (seen on a real Cytoscape file: +13.979 and -30.010 stored for two edges whose
        node-computed differences are +13.979 and +30.010)."""
        other_id = edge.target if edge.source == from_id else edge.source
        a, b = self.nodes.get(from_id), self.nodes.get(other_id)
        attr = edge.mass_difference
        out = {"from": from_id, "to": other_id, "delta_attr": attr}
        if a is not None and b is not None and a.mz is not None and b.mz is not None:
            delta = a.mz - b.mz
            out.update(delta=round(delta, 5), sign="known", source="node m/z")
            if attr is not None:
                out["attr_agrees"] = abs(abs(attr) - abs(delta)) <= EDGE_ATTR_AGREE_DA
                out["attr_sign_flipped"] = (abs(delta) > EDGE_ATTR_AGREE_DA and attr * delta < 0)
        elif attr is not None:
            out.update(delta=round(abs(attr), 5), sign="unknown", source="edge attribute (|value|; node m/z missing)")
        else:
            out.update(delta=None, sign="unknown", source="no node m/z and no edge delta in the file")
        return out

    def component_size(self, node_id) -> Optional[int]:
        node = self.node(node_id)
        if node is None or node.component is None:
            return None
        return sum(1 for other in self.nodes.values() if other.component == node.component)

    def library_hit(self, node_id) -> Optional[LibraryHit]:
        """The library match GNPS2 wrote onto the node, as a `LibraryHit`, if there is one."""
        node = self.node(node_id)
        if node is None or node.library_name is None:
            return None
        return LibraryHit(
            query_id=_int(node.node_id), name=node.library_name, adduct=node.library_adduct,
            cosine=node.library_score, matched_peaks=node.library_shared_peaks,
            mass_diff=node.library_mass_diff, query_precursor_mz=node.mz,
            smiles=node.library_smiles, ion_mode=node.ion_mode,
            spectrum_id=node.library_spectrum_id, source="graphml",
        )


# Attribute names differ between GNPS2, classic GNPS and Cytoscape re-exports. For each field
# the first name present on an element wins; `Network.fields_used` records which one was read.
_GRAPHML_NODE_FIELDS = {
    "mz": (("mz", "precursor mass"), _float),
    "rt_seconds": (("RTMean",), _float),
    "rt_min": (("rt_min", "rt", "RTConsensus"), _float),
    "best_ion": (("Best Ion",), normalize_adduct),
    "neutral_mass": (("neutral M mass",), _float),
    "component": (("component", "componentindex"), _int),
    "ion_mode": (("IonMode",), _clean),
    "library_name": (("Compound_Name", "library_compound_name", "LibraryID"), _clean),
    "library_adduct": (("Adduct", "library_adduct"), normalize_adduct),
    "library_score": (("MQScore", "library_score"), _float),
    "library_shared_peaks": (("SharedPeaks",), _int),
    "library_mass_diff": (("MassDiff",), _float),
    "library_spectrum_id": (("SpectrumID",), _clean),
    "library_smiles": (("Smiles", "library_SMILES", "SMILES"), _clean),
}
_GRAPHML_NODE_KEYS = ("cluster index", "name", "shared name", "scans")
_GRAPHML_EDGE_FIELDS = {
    "cosine": (("cosine_score", "EdgeScore", "Cosine", "score"), _float),
    "mass_difference": (("mass_difference", "DeltaMZ", "deltamz"), _float),
    "edge_type": (("EdgeType",), _clean),
    "scan1": (("scan1", "node1"), _clean),
    "scan2": (("scan2", "node2"), _clean),
}
_GRAPHML_WANTED = ({n for names, _ in _GRAPHML_NODE_FIELDS.values() for n in names}
                   | set(_GRAPHML_NODE_KEYS)
                   | {n for names, _ in _GRAPHML_EDGE_FIELDS.values() for n in names})


def _pick_fields(data: dict, spec: dict, used: dict, prefix: str) -> dict:
    out = {}
    for attr, (names, convert) in spec.items():
        for name in names:
            if name in data:
                value = convert(data[name])
                if value is not None:
                    out[attr] = value
                    used.setdefault(f"{prefix}.{attr}", name)
                    break
    return out


def _local(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def load_graphml(path: str, focus_ids: Optional[Iterable] = None) -> Network:
    """Stream a GNPS2 network graphml.

    Real exports are large (72 MB for ~5,000 nodes / ~9,000 edges plus per-node file
    lists), so this parses incrementally and keeps only the attributes the skill uses.
    With `focus_ids`, only the edges of the focus nodes' network components are kept (nodes are
    always kept, since their attributes are small): the analog table walks the whole component.
    The component is read from the nodes' `component` attribute, which exporters write before
    the edges; when a focus node has none (or appears after the first edge), every edge is kept.
    """
    focus = None if focus_ids is None else {str(i) for i in focus_ids}
    keys: dict = {}                      # key id -> (attr.name, for)
    nodes: dict = {}
    edges: list = []
    used: dict = {}
    saw_graph = False
    scope = None                         # decided at the first edge

    def edge_scope():
        focus_nodes = []
        for fid in focus:
            node = nodes.get(fid)
            if node is None:
                matches = [n for n in nodes.values() if fid in n.feature_keys]
                node = matches[0] if len(matches) == 1 else None
            focus_nodes.append(node)
        if any(n is None for n in focus_nodes):
            return ("all", None, None)
        ids = {n.node_id for n in focus_nodes}
        comps = {n.component for n in focus_nodes}
        if None in comps:
            return ("all", None, None)
        comps.discard(-1)                # GNPS marks singletons as component -1
        return ("component", ids, comps)

    try:
        context = ET.iterparse(path, events=("end",))
        for _, elem in context:
            tag = _local(elem.tag)
            if tag == "key":
                keys[elem.get("id")] = (elem.get("attr.name"), elem.get("for"))
            elif tag == "node":
                data = {}
                for child in elem:
                    if _local(child.tag) == "data":
                        name = keys.get(child.get("key"), (None, None))[0]
                        if name in _GRAPHML_WANTED:
                            data[name] = child.text
                node = NetworkNode(node_id=str(elem.get("id")))
                for attr, value in _pick_fields(data, _GRAPHML_NODE_FIELDS, used, "node").items():
                    if attr == "rt_seconds":
                        continue
                    setattr(node, attr, value)
                if node.rt_min is None and "RTMean" in data and _float(data["RTMean"]) is not None:
                    node.rt_min = _float(data["RTMean"]) / 60.0
                    used.setdefault("node.rt_min", "RTMean (s)")
                node.feature_keys = tuple(dict.fromkeys(
                    str(_int(data[k]) if _int(data[k]) is not None else _clean(data[k]))
                    for k in _GRAPHML_NODE_KEYS if _clean(data.get(k)) is not None))
                nodes[node.node_id] = node
                elem.clear()
            elif tag == "edge":
                source, target = str(elem.get("source")), str(elem.get("target"))
                if focus is not None and scope is None:
                    scope = edge_scope()
                keep = focus is None or scope[0] == "all"
                if not keep:
                    ids, comps = scope[1], scope[2]
                    keep = source in ids or target in ids or any(
                        nodes.get(end) is not None and nodes[end].component in comps for end in (source, target))
                if keep:
                    data = {}
                    for child in elem:
                        if _local(child.tag) == "data":
                            name = keys.get(child.get("key"), (None, None))[0]
                            if name in _GRAPHML_WANTED:
                                data[name] = child.text
                    fields = _pick_fields(data, _GRAPHML_EDGE_FIELDS, used, "edge")
                    edges.append(NetworkEdge(source, target, fields.get("cosine"),
                                             fields.get("mass_difference"), fields.get("edge_type"),
                                             fields.get("scan1"), fields.get("scan2")))
                elem.clear()
            elif tag == "graph":
                saw_graph = True
    except ET.ParseError as exc:
        raise InputFormatError(f"{os.path.basename(path)} is not valid GraphML/XML: {exc}")

    if not saw_graph and not nodes:
        raise InputFormatError(f"{os.path.basename(path)} contains no GraphML <graph>/<node> elements")
    focus_scope = None if focus is None else ("component" if scope and scope[0] == "component" else "all edges")
    return Network(nodes, edges, source=path, edges_filtered=focus is not None and focus_scope == "component",
                   fields_used=used, focus_scope=focus_scope)


# --------------------------------------------------------------------------
# Joining the spectrum to the three inputs
# --------------------------------------------------------------------------

@dataclass
class FeatureResolution:
    """How (or whether) the query spectrum was tied to a feature in the GNPS2 inputs."""

    status: str                       # "matched" | "ambiguous" | "not_found" | "no_inputs"
    feature_id: Optional[int] = None
    method: Optional[str] = None
    detail: str = ""
    candidates: list = field(default_factory=list)

    def to_dict(self) -> dict:
        return dict(self.__dict__)


def resolve_feature(precursor_mz: Optional[float], rt_seconds: Optional[float],
                    quant: Optional[QuantTable] = None,
                    network: Optional[Network] = None,
                    library_hits: Optional[dict] = None,
                    feature_id: Optional[int] = None,
                    mgf_scan: Optional[int] = None,
                    mz_tol: float = 0.01, rt_tol_min: float = 0.1) -> FeatureResolution:
    """Tie the spectrum to a feature id. Ambiguity is reported, never resolved by picking.

    Order: an explicit `feature_id`; then the MGF scan number *if* it is verified against
    the precursor m/z in a supplied table; then precursor m/z + RT against the quant table.
    """
    if quant is None and network is None and not library_hits:
        return FeatureResolution(status="no_inputs", detail="no GNPS2 inputs were supplied")

    if feature_id is not None:
        return FeatureResolution(status="matched", feature_id=feature_id, method="explicit feature id",
                                 detail=f"feature id {feature_id} given by the user")

    if mgf_scan is not None and precursor_mz is not None:
        node = network.node(mgf_scan) if network is not None else None
        row = quant.by_id(mgf_scan) if quant is not None else None
        for label, mz in (("quant table", row.mz if row else None), ("network", node.mz if node else None)):
            if mz is not None:
                if abs(mz - precursor_mz) <= mz_tol:
                    return FeatureResolution(
                        status="matched", feature_id=mgf_scan, method="MGF scan = feature id",
                        detail=f"scan {mgf_scan} equals a {label} feature whose m/z agrees with the precursor "
                               f"(Δ {abs(mz - precursor_mz):.4f})")
                break

    if precursor_mz is None:
        return FeatureResolution(status="not_found",
                                 detail="the spectrum has no precursor m/z, so it cannot be matched to a feature")

    rt_min = None if rt_seconds is None else rt_seconds / 60.0
    if quant is not None:
        source_name = "quant table"
        found = [{"id": row.row_id, **row.to_dict()}
                 for row in quant.find(precursor_mz, rt_min, mz_tol=mz_tol, rt_tol_min=rt_tol_min)]
    elif network is not None:
        source_name = "network"
        found = [{"id": _int(node.node_id), "mz": node.mz, "rt_min": node.rt_min}
                 for node in network.nodes.values()
                 if node.mz is not None and abs(node.mz - precursor_mz) <= mz_tol
                 and (rt_min is None or node.rt_min is None or abs(node.rt_min - rt_min) <= rt_tol_min)]
        found = [entry for entry in found if entry["id"] is not None]
    else:
        return FeatureResolution(
            status="not_found",
            detail="only library hits were supplied and no feature id: give --feature-id, or a quant "
                   "table / graphml to match precursor m/z + RT against")

    if len(found) == 1:
        return FeatureResolution(status="matched", feature_id=found[0]["id"],
                                 method=f"precursor m/z + RT ({source_name})",
                                 detail=f"unique feature within ±{mz_tol} m/z"
                                        + ("" if rt_min is None else f" and ±{rt_tol_min} min"))
    if len(found) > 1:
        return FeatureResolution(
            status="ambiguous",
            detail=f"{len(found)} features in the {source_name} match precursor m/z + RT; none was chosen",
            candidates=found[:10])
    return FeatureResolution(
        status="not_found",
        detail=f"no feature in the {source_name} matches this precursor m/z"
               + ("" if rt_min is None else " and retention time"))
