"""Network analogs in the report context: build the locked block, and enforce it at render time.

prefill_context.py calls `context_block()` to copy the analog table annotate_spectrum.py wrote
(prepass.json -> gnps2.network.analogs) into ctx["network_analogs"]. render_report.py calls
`validate()` and `recheck_graphml()` before rendering, and refuses the report when:

  * a graphml was supplied (ctx["network_supplied"]) but ctx["network_analogs"] is missing;
  * an N id is cited (tree node, cargo refs or text) that is not in the analog index;
  * an N row's delta, m/z, cosine or library name differs from what the graphml gives today
    (the graphml is read again, with the same streaming loader and analog builder);
  * a text field that talks about the network (neighbour, edge, node, analog, component, graphml)
    contains a decimal number that is none of: an extracted delta, node m/z, cosine or ppm, a
    delta-table value for a listed candidate, a bile-acid-layer delta, or an m/z/calc value of an
    evidence or precursor row. The fix is to cite the N row, never to retype the number.

This is what "use the graphml's values, never assumed ones" means in code (SKILL.md, "Network
analogs"). Network rows are context: they never raise a tier.
"""

from __future__ import annotations

import os
import re
from typing import Optional

import delta_lookup
import gnps2_io
import network_analogs

ID_RE = re.compile(r"(?<![A-Za-z0-9])N(\d+)(?![A-Za-z0-9])")
NETWORK_WORDS_RE = re.compile(r"\b(neighbou?r\w*|network\w*|edges?|nodes?|analogs?|analogues?|graphml|component)\b",
                              re.IGNORECASE)
NUMBER_RE = re.compile(r"(?<![\w.])[+\-−]?\d+\.(\d{2,})(?![\d])")
PDF_NAME_CHARS = 60
# Keys whose text is mechanical or not prose about the network.
SKIP_TEXT_KEYS = {"network_analogs", "spectrum_image_src", "spectrum_caption", "footer_text", "pdf_href",
                  "final_structures", "source_file", "skill_name", "annotation_started_at", "run_time_text"}


# ---------------------------------------------------------------------------- prefill side

def _short(text: Optional[str], n: int = PDF_NAME_CHARS) -> Optional[str]:
    if text is None:
        return None
    text = text.strip().strip('"')
    return text if len(text) <= n else text[: n - 1].rstrip() + "…"


def context_block(prepass: dict, todo: str) -> Optional[dict]:
    """ctx keys for Section 11's analog table, or None when no graphml was supplied.

    Rows shown in the PDF: every library-annotated node and every direct neighbour; the index
    (used by the render-time checks) holds every row of the component."""
    gnps2 = prepass.get("gnps2") or {}
    if not (gnps2.get("supplied") and (gnps2.get("inputs") or {}).get("network")):
        return None
    network = gnps2.get("network")
    resolution = gnps2.get("feature_resolution") or {}
    if network is None:
        reason = f"the spectrum was not tied to a network node ({resolution.get('status')}: {resolution.get('detail')})"
        analogs = {"computed": False, "reason": reason}
    elif not network.get("available"):
        analogs = {"computed": False, "reason": network.get("reason"), "source": network.get("source")}
    else:
        analogs = network["analogs"]
    graphml = analogs.get("source") or (network or {}).get("source")
    if not analogs.get("computed"):
        return {"network_supplied": True, "network_analogs": {
            "computed": False, "graphml": graphml, "reason": analogs.get("reason"),
            "intro": f"A network graphml was supplied, but no analog table was built: {analogs.get('reason')}. "
                     "No network statement is made in this report."}}

    index, shown = {}, []
    for row in analogs["rows"]:
        index[row["id"]] = {
            "node_id": row["node_id"], "mz": row["mz"], "delta": row["delta"], "delta_sign": row["delta_sign"],
            "best_err_ppm": row["best_err_ppm"], "edge_cosine": row["edge_cosine"], "min_cosine": row["min_cosine"],
            "hops": row["hops"], "library_name": row["library_name"],
            "candidate_deltas": sorted({c["delta_theo"] for c in row["candidates"]}),
            "hop_deltas": [h["delta"] for h in row["path_hops"] if h["delta"] is not None],
        }
        if row["library_name"] or row["hops"] == 1:
            cos = row["edge_cosine"] if row["hops"] == 1 else row["min_cosine"]
            via = row["path"][1:-1]
            shown.append({
                "id": row["id"], "node_id": row["node_id"], "library_name": _short(row["library_name"]) or "unannotated",
                "mz": "—" if row["mz"] is None else f"{row['mz']:.4f}",
                "hops": str(row["hops"]) + (f" (via {' → '.join(via)})" if via else ""),
                "cosine": "—" if cos is None else f"{cos:.3f}" + ("" if row["hops"] == 1 else " (path min)"),
                "delta": ("—" if row["delta"] is None else f"{row['delta']:+.4f}"
                          + (" (sign unknown)" if row["delta_sign"] != "known" else "")),
                "best_err_ppm": "—" if row["best_err_ppm"] is None else f"{row['best_err_ppm']:+.1f}",
                "candidates": row["candidate_labels"][:3] or ["no table entry"],
                "hop_candidates": [f"{h['hop']}: {h['delta']:+.4f} → {'; '.join(h['candidates']) or 'no table entry'}"
                                   if h["delta"] is not None else f"{h['hop']}: Δ not computable"
                                   for h in row["hop_candidates"]],
                "ion_form_flag": row["ion_form_flag"],
                # The Node column carries the name; the implication names the node by id.
                "implication": row["implication"].replace(row["library_name"] or "\0", f"node {row['node_id']}"),
            })
    q = analogs["query"]
    hidden = len(analogs["rows"]) - len(shown)
    fields = ", ".join(f"{k.split('.', 1)[1]} ← {v}" for k, v in sorted(analogs["fields_used"].items()))
    return {"network_supplied": True, "network_analogs": {
        "computed": True, "graphml": graphml, "query_node": q["node_id"],
        "intro": (f"Network analogs from {os.path.basename(graphml)}: query node {q['node_id']} "
                  f"(m/z {q['mz']}), component of {analogs['component_size']} node(s), "
                  f"{analogs['n_direct_neighbours']} direct neighbour(s), {analogs['n_library_annotated']} "
                  "library-annotated. Shown: every library-annotated node and every direct neighbour."),
        "rows": shown, "index": index, "n_total": len(analogs["rows"]), "n_shown": len(shown),
        "footer": (f"{analogs['sign_convention']} {analogs['note']} Graphml fields read: {fields}. "
                   f"Edge-stored deltas ({analogs['n_edges_checked']} component edges): {analogs['n_edge_attr_disagree']} "
                   f"disagree in magnitude with the node m/z and {analogs['n_edge_attr_sign_flipped']} carry the "
                   "opposite sign to m/z(source) − m/z(target); node m/z was used throughout."
                   + (f" {hidden} further node(s) of the component are listed in prepass.md / prepass.json."
                      if hidden else "")),
        "reading": todo + (" one to three sentences: which N rows bear on the calls (cite N ids; a library name is "
                           "a hypothesis), what each delta_lookup.py --hypothesis check found, or that no "
                           "analog bears on the call"),
    }}


# ---------------------------------------------------------------------------- render side

class NetworkContextError(ValueError):
    pass


def _strings(obj, path=""):
    if isinstance(obj, dict):
        for key, value in obj.items():
            if str(key).startswith("_") or key in SKIP_TEXT_KEYS:
                continue
            yield from _strings(value, f"{path}.{key}" if path else str(key))
    elif isinstance(obj, list):
        for i, value in enumerate(obj):
            yield from _strings(value, f"{path}[{i}]")
    elif isinstance(obj, str):
        yield path, obj


def _numbers(obj) -> list:
    out = []
    if isinstance(obj, (int, float)) and not isinstance(obj, bool):
        out.append(float(obj))
    elif isinstance(obj, str):
        out += [float(m.group(0).replace("−", "-")) for m in NUMBER_RE.finditer(obj)]
    elif isinstance(obj, list):
        for v in obj:
            out += _numbers(v)
    elif isinstance(obj, dict):
        for v in obj.values():
            out += _numbers(v)
    return out


def _allowed_values(context: dict) -> list:
    block = context.get("network_analogs") or {}
    vals = []
    for entry in (block.get("index") or {}).values():
        for key in ("mz", "delta", "best_err_ppm", "edge_cosine", "min_cosine"):
            if entry.get(key) is not None:
                vals.append(float(entry[key]))
        vals += [float(x) for x in entry.get("candidate_deltas", []) + entry.get("hop_deltas", [])]
    for row in delta_lookup.load_tables()["bile_acid"] or []:
        vals.append(float(row["delta_theo"]))
    for table in ("confirmatory_evidence_rows", "exclusionary_evidence_rows"):
        for row in context.get(table, []) or []:
            for key in ("mz", "calc", "observed", "theoretical"):
                if key in row:
                    vals += _numbers(row[key])
    vals += _numbers(context.get("precursor_rows") or [])
    return [abs(v) for v in vals]


def _matches(value: float, decimals: int, allowed: list) -> bool:
    tol = 0.5 * 10 ** (-decimals) + 0.0006
    return any(abs(abs(value) - a) <= tol for a in allowed)


def _texts(context: dict):
    """Every prose string, plus the analog block's own `reading` (the one field in it the agent writes)."""
    yield from _strings(context)
    reading = (context.get("network_analogs") or {}).get("reading")
    if isinstance(reading, str):
        yield "network_analogs.reading", reading


def cited_ids(context: dict) -> set:
    ids = set()
    for _, text in _texts(context):
        ids |= {f"N{m}" for m in ID_RE.findall(text)}
    return ids


def validate(context: dict) -> None:
    """Structural and text checks; raises NetworkContextError naming the field."""
    supplied = bool(context.get("network_supplied"))
    block = context.get("network_analogs")
    if supplied and not isinstance(block, dict):
        raise NetworkContextError("a graphml was supplied (network_supplied) but network_analogs is missing: keep the "
                                  "block prefill_context.py wrote; it is the only source of network values")
    index = (block or {}).get("index") or {}
    if block is not None and block.get("computed") and not index:
        raise NetworkContextError("network_analogs.index is empty: re-run prefill_context.py instead of editing the block")
    # Without a graphml there are no N rows, and "N2" in prose is far more often nitrogen than an id;
    # an N id in a tree node's evidence list is still rejected by render_report as an unknown id.
    unknown = sorted(i for i in cited_ids(context) if i not in index) if supplied else []
    if unknown:
        raise NetworkContextError(f"N id(s) cited that are not in the analog table: {unknown}")
    if block is not None:
        for i, row in enumerate(block.get("rows") or []):
            entry = index.get(row.get("id"))
            if entry is None:
                raise NetworkContextError(f"network_analogs.rows[{i}]: id {row.get('id')!r} is not in the index")
            shown = row.get("delta", "—").split(" ")[0]
            if shown != "—" and (entry["delta"] is None or abs(float(shown) - entry["delta"]) > 0.00051):
                raise NetworkContextError(f"network_analogs.rows[{i}] ({row['id']}): delta {shown} does not match the "
                                          f"extracted value {entry['delta']}; do not edit the analog rows")
    if not supplied and block is None:
        return
    allowed = _allowed_values(context)
    for path, text in _texts(context):
        if not (NETWORK_WORDS_RE.search(text) or path == "network_analogs.reading"):
            continue
        for m in NUMBER_RE.finditer(text):
            value = float(m.group(0).replace("−", "-"))
            if not _matches(value, len(m.group(1)), allowed):
                raise NetworkContextError(
                    f"{path}: the number {m.group(0)} appears in text about the network but is not a value extracted "
                    "from the graphml (delta, node m/z, cosine), a delta-table value or an evidence-row m/z. Cite the "
                    "N row instead of typing a network value")


def recheck_graphml(context: dict, graphml: Optional[str] = None) -> None:
    """Read the graphml again and compare every N entry with it. Raises NetworkContextError."""
    block = context.get("network_analogs") or {}
    if not block.get("computed"):
        return
    path = graphml or block.get("graphml")
    if not path or not os.path.exists(path):
        raise NetworkContextError(f"the graphml the analog table came from is not available ({path!r}); pass "
                                  "--graphml <file> to render_report.py so the network values can be checked")
    network = gnps2_io.load_graphml(path, focus_ids=[block["query_node"]])
    fresh = network_analogs.build_analogs(network, block["query_node"])
    if not fresh.get("computed"):
        raise NetworkContextError(f"the graphml no longer yields an analog table: {fresh.get('reason')}")
    by_id = {r["id"]: r for r in fresh["rows"]}
    for nid, entry in block["index"].items():
        row = by_id.get(nid)
        if row is None or row["node_id"] != entry["node_id"]:
            raise NetworkContextError(f"{nid}: node {entry['node_id']} is not the graphml's {nid} "
                                      f"({row['node_id'] if row else 'missing'}); re-run the fast path")
        for key, fresh_key in (("mz", "mz"), ("delta", "delta"), ("edge_cosine", "edge_cosine"),
                               ("min_cosine", "min_cosine")):
            a, b = entry.get(key), row.get(fresh_key)
            if (a is None) != (b is None) or (a is not None and abs(a - b) > 1e-4):
                raise NetworkContextError(f"{nid} ({entry['node_id']}): {key} {a} differs from the graphml ({b})")
        if (entry.get("library_name") or None) != (row.get("library_name") or None):
            raise NetworkContextError(f"{nid} ({entry['node_id']}): library name differs from the graphml")
