#!/usr/bin/env python3
"""Section 10: draw the proposed final structures and standardize their names.

    python3 final_structures.py --context OUT/ctx.json [--cache OUT/context_<N>.json] [--no-pubchem]

Step 11, part of every report. It runs after the reasoning (Steps 1-9) has filled OUT/ctx.json and
before render_report.py; it feeds nothing back into any earlier step, evidence row or tier. When
it has not run, render_report.py draws the entries itself (without the --cache mass check). A
report with no bile-acid structure to draw sets `final_structures: []` and
`final_structures_reason`, and Section 10 says why.

The reasoning step writes one entry per structure it still supports: the named compound in
Section 3 plus each isomer its suffix keeps open, or, when no compound can be named, one partial
structure that draws what is claimable and marks what is not:

    "final_structures": [
      {"name": "taurochenodeoxycholic acid (TCDCA)", "smiles": "<isomeric SMILES>",
       "tier": "probable", "differs_by": "C3/C7 stereochemistry unresolved (Section 6)"},
      {"name": "taurocyamine conjugate of an oxo-dihydroxy C24 acid",
       "smiles": "<the claimable skeleton: ring substituents whose positions are open left off,
                  stereocentres the evidence does not set left undefined>",
       "tier": "tentative",
       "unplaced": [{"group": "OH", "count": 2}, {"group": "=O", "count": 1, "rings": ["A", "B", "C"]}],
       "tentative_parts": [{"smarts": "NC(=N)NCCS(=O)(=O)O", "note": "cargo: formula fit only"}],
       "not_resolved": ["hydroxyl / oxo split between ring positions", "5α/5β ring fusion"],
       "assumed": ["C24 side chain with the cargo amidated at C-24"]},
      ...
    ]

`name`, `smiles` and `tier` are required; `tier` is copied as given and never changed.
  * unplaced         substituents the evidence counts but cannot place. They are not drawn on an
                     atom: the drawing's legend lists them, the rings (`rings`: A/B/C/D/"side
                     chain") or ring positions (`positions`: steroid numbers) where they may sit
                     are shaded, and they count in the formula and mass. Groups: UNPLACED_GROUPS.
  * tentative_parts  SMARTS for units drawn but weaker than the rest (a formula-only cargo); they
                     are highlighted in the palette colour of `role` (default "cargo").
  * undefined stereocentres in `smiles` are drawn with wavy bonds (stereochemistry unresolved).
  * not_resolved, assumed   lists of short texts shown in the Notes column.

This script adds, recomputed on every run:

  * formula, monoisotopic_mass   the whole compound (drawn skeleton + unplaced groups);
    formula_drawn                the skeleton alone, when they differ
  * inchikey, canonical_smiles   RDKit (no InChIKey for a partial skeleton: it is not the compound)
  * representation, drawing_key  "complete" or "partial", and one line per drawing convention used
  * mass_check            only with --cache: the mass vs the cache's xic_basis neutral mass
  * name_cleaned, display_name, pubchem_cid, pubchem_title, match_via, naming_note,
    name_conflict         the metabolite-annotation-cleanup skill, vendored unchanged in
                          metabolite_annotation_cleanup/: its cleaning cascade, then a PubChem
                          lookup by the structure's InChIKey/SMILES (skipped for a skeleton with
                          unplaced groups), then its display-label chain
                          (PubChem title > cleaned label > name as proposed)
  * svg, orientation      the drawing, ABCD rings in the standard bile-acid orientation

The PubChem title is used as the name only when it is PubChem's name for the very compound
proposed: matched by structure (InChIKey or SMILES, never a name search), every stereocentre
defined, and the proposed name among that record's synonyms. Otherwise the cleaned label is shown
and the note says why ("name_conflict" when the structure's record does not know the proposed
name). Naming never changes a tier.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
from collections import Counter

from rdkit import Chem
from rdkit.Chem import Descriptors, rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
from rdkit.Geometry import Point2D

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "metabolite_annotation_cleanup"))
sys.path.insert(0, os.path.join(HERE, "report_template"))

from annotation_rules import make_modified_annotation, resolve_display_label  # noqa: E402
import pubchem_enrich  # noqa: E402
from render_report import TIERS, load_palette  # noqa: E402

DERIVED = ("formula", "formula_drawn", "monoisotopic_mass", "inchikey", "canonical_smiles", "mass_check",
           "name_cleaned", "display_name", "pubchem_cid", "pubchem_title", "match_via", "naming_note",
           "name_conflict", "svg", "orientation", "representation", "drawing_key")
# Substituents that may be listed as `unplaced`: what each adds to the drawn skeleton's formula
# when it replaces a hydrogen (=O replaces CH2 hydrogens with an oxo; C=C removes two H).
UNPLACED_GROUPS = {
    "OH": {"O": 1}, "=O": {"O": 1, "H": -2}, "C=C": {"H": -2}, "OSO3H": {"S": 1, "O": 4},
    "CH3": {"C": 1, "H": 2}, "NH2": {"N": 1, "H": 1},
}
RINGS = {"A": (1, 2, 3, 4, 5, 10), "B": (5, 6, 7, 8, 9, 10), "C": (8, 9, 11, 12, 13, 14),
         "D": (13, 14, 15, 16, 17), "side chain": (20, 21, 22, 23, 24)}
UNPLACED_ROLE = "position_indicator"   # palette role shading where unplaced groups may sit
TENTATIVE_ROLE = "cargo"               # default palette role for a tentative unit
TINT = 0.45
MASS_TOLERANCE_PPM = 10.0
PUBCHEM_SECONDS = 30
N_SYNONYMS = 1000      # every synonym PubChem lists, to check the proposed name against
SVG_SIZE = (340, 210)
SVG_BOND_PX = 25

# --------------------------------------------------------------------------- orientation

# Textbook steroid layout (unit bond length, y up): ring A lower left, B to its right sharing
# C5-C10, C above-right of B sharing C8-C9, five-membered D at the far right sharing C13-C14,
# angular methyls C18/C19 pointing up, side chain C20->C24 zig-zagging to the right from C17.
_R3 = 3 ** 0.5
_D_CENTER = (2 * _R3 + 0.688191, 1.5)          # apothem of a unit pentagon
_D_RADIUS = 0.850651                            # circumradius of a unit pentagon


def _pentagon(angle_deg: float) -> tuple:
    import math
    a = math.radians(angle_deg)
    return (_D_CENTER[0] + _D_RADIUS * math.cos(a), _D_CENTER[1] + _D_RADIUS * math.sin(a))


_C17 = _pentagon(72)
_C20 = (_C17[0] + _R3 / 2, _C17[1] + 0.5)
TEMPLATE = {
    1: (0.0, 1.0), 2: (-_R3 / 2, 0.5), 3: (-_R3 / 2, -0.5), 4: (0.0, -1.0), 5: (_R3 / 2, -0.5),
    10: (_R3 / 2, 0.5), 6: (_R3, -1.0), 7: (1.5 * _R3, -0.5), 8: (1.5 * _R3, 0.5), 9: (_R3, 1.0),
    11: (_R3, 2.0), 12: (1.5 * _R3, 2.5), 13: (2 * _R3, 2.0), 14: (2 * _R3, 1.0),
    15: _pentagon(-72), 16: _pentagon(0), 17: _C17,
    18: (2 * _R3, 3.0), 19: (_R3 / 2, 1.5),
    20: _C20, 21: (_C20[0], _C20[1] + 1.0), 22: (_C20[0] + _R3 / 2, _C20[1] - 0.5),
    23: (_C20[0] + _R3, _C20[1]), 24: (_C20[0] + 1.5 * _R3, _C20[1] - 0.5),
}

# The tetracyclic ring system with steroid numbering as atom maps. Bonds are `~` (any order), so
# ketones, ring double bonds and 5alpha/5beta all match. Patterns are tried longest first.
_RINGS = ("[#6:1]1~[#6:2]~[#6:3]~[#6:4]~[#6:5]2~[#6:6]~[#6:7]~[#6:8]3~[#6:9](~[#6:10]~2~1{c19})"
          "~[#6:11]~[#6:12]~[#6:13]4{c18}~[#6:14]~3~[#6:15]~[#6:16]~[#6:17]~4{side}")
_SIDE = "-[#6:20](-[#6;D1:21])-[#6;!D1:22]"
CORE_PATTERNS = [Chem.MolFromSmarts(_RINGS.format(c19=c19, c18=c18, side=side)) for c19, c18, side in (
    ("-[#6;D1:19]", "(-[#6;D1:18])", _SIDE + "-[#6:23]-[#6:24]"),
    ("-[#6;D1:19]", "(-[#6;D1:18])", _SIDE + "-[#6:23]"),
    ("-[#6;D1:19]", "(-[#6;D1:18])", _SIDE),
    ("-[#6;D1:19]", "(-[#6;D1:18])", ""),
    ("", "", ""),
)]


def core_match(mol) -> dict:
    """{steroid position: atom index} for the largest template that matches, or {}."""
    for pattern in CORE_PATTERNS:
        match = mol.GetSubstructMatch(pattern, useChirality=False)
        if match:
            return {pattern.GetAtomWithIdx(q).GetAtomMapNum(): idx for q, idx in enumerate(match)}
    return {}


def orient(mol) -> tuple:
    """Compute 2D coordinates with the ABCD core pinned to the template; return (mol, orientation)."""
    rdDepictor.SetPreferCoordGen(False)
    positions = core_match(mol)
    if not positions:
        rdDepictor.Compute2DCoords(mol)
        return mol, "default (no ABCD steroid core found)"
    scale = 1.5  # RDKit's depiction bond length
    cmap = {idx: Point2D(TEMPLATE[pos][0] * scale, TEMPLATE[pos][1] * scale) for pos, idx in positions.items()}
    rdDepictor.Compute2DCoords(mol, coordMap=cmap)
    return mol, "standard ABCD"


def _tint(hex_color: str) -> tuple:
    """The palette colour blended with white. Opaque: RDKit applies an alpha twice (colour and opacity)."""
    h = hex_color.lstrip("#")
    return tuple(TINT * int(h[i:i + 2], 16) / 255 + (1 - TINT) for i in (0, 2, 4))


def draw_svg(mol, atom_colors: dict | None = None, bond_colors: dict | None = None, legend: str = "") -> str:
    """Undefined stereocentres are drawn with wavy bonds; highlights are (r, g, b, a) per atom/bond index."""
    drawer = rdMolDraw2D.MolDraw2DSVG(*SVG_SIZE)
    opts = drawer.drawOptions()
    opts.fixedBondLength = SVG_BOND_PX
    opts.addStereoAnnotation = False
    opts.unspecifiedStereoIsUnknown = True
    opts.padding = 0.06
    opts.legendFontSize = 13
    opts.highlightBondWidthMultiplier = 12
    atom_colors, bond_colors = atom_colors or {}, bond_colors or {}
    drawer.DrawMolecule(mol, highlightAtoms=list(atom_colors), highlightAtomColors=atom_colors,
                        highlightBonds=list(bond_colors), highlightBondColors=bond_colors, legend=legend)
    drawer.FinishDrawing()
    svg = drawer.GetDrawingText()
    svg = re.sub(r"<\?xml[^>]*\?>\s*", "", svg)
    w, h = SVG_SIZE
    # Scale with the table cell instead of forcing a fixed width onto the page.
    return svg.replace(f"width='{w}px' height='{h}px'", f"width='100%' style='max-width:{w}px'", 1)


# --------------------------------------------------------------------------- partial structures

def _formula_counts(formula: str) -> Counter:
    return Counter({el: int(n or 1) for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula)})


def _hill(counts: Counter) -> str:
    first = ["C", "H"] if counts.get("C") else []
    order = first + sorted(el for el in counts if el not in first)
    return "".join(el + (str(counts[el]) if counts[el] != 1 else "") for el in order if counts[el])


def _mass(counts: Counter) -> float:
    table = Chem.GetPeriodicTable()
    return sum(n * table.GetMostCommonIsotopeMass(el) for el, n in counts.items())


def _where_text(item: dict) -> str:
    if item.get("positions"):
        return "C" + "/C".join(str(p) for p in item["positions"])
    rings = item.get("rings") or ["A", "B", "C", "D"]
    names = [r for r in rings if r != "side chain"]
    text = ("ring " if len(names) == 1 else "rings ") + "–".join([names[0], names[-1]] if len(names) > 2 else names) if names else ""
    return " or ".join(t for t in (text, "side chain" if "side chain" in rings else "") if t)


def check_partial(entry: dict, where: str) -> None:
    for item in entry.get("unplaced", []):
        if item.get("group") not in UNPLACED_GROUPS:
            raise ValueError(f"{where}: unplaced group must be one of {sorted(UNPLACED_GROUPS)}, got {item.get('group')!r}")
        if not isinstance(item.get("count", 1), int) or item.get("count", 1) < 1:
            raise ValueError(f"{where}: unplaced count must be a positive integer")
        unknown = [r for r in item.get("rings", []) if r not in RINGS]
        unknown += [p for p in item.get("positions", []) if p not in TEMPLATE]
        if unknown:
            raise ValueError(f"{where}: unplaced {item['group']}: unknown rings/positions {unknown}")
    for field in ("not_resolved", "assumed"):
        if not isinstance(entry.get(field, []), list):
            raise ValueError(f"{where}: {field} must be a list of short texts")


def mark_partial(entry: dict, mol, roles: dict, where: str) -> tuple:
    """Highlights, legend and drawing-key lines for what the drawing does not claim."""
    positions = core_match(mol)
    by_atom = {idx: pos for pos, idx in positions.items()}
    atom_colors, bond_colors, key = {}, {}, []

    unknown = [a for a, label in Chem.FindMolChiralCenters(mol, includeUnassigned=True,
                                                            useLegacyImplementation=False) if label == "?"]
    if unknown:
        named = sorted(by_atom[a] for a in unknown if a in by_atom)
        others = len(unknown) - len(named)
        at = ", ".join(f"C{p}" for p in named) + (f"{', ' if named else ''}{others} other" if others else "")
        key.append({"text": f"Wavy bonds: stereochemistry not resolved at {at}"})

    unplaced = entry.get("unplaced", [])
    if unplaced:
        if not positions:
            raise ValueError(f"{where}: unplaced groups need the ABCD steroid core in the SMILES")
        color = _tint(roles[UNPLACED_ROLE]["color"])
        groups = {}                     # where-text -> ["2 × OH", ...], so one line per shaded region
        for item in unplaced:
            steroid = item.get("positions") or [p for r in (item.get("rings") or ["A", "B", "C", "D"]) for p in RINGS[r]]
            atoms = {positions[p] for p in steroid if p in positions}
            if item.get("positions"):   # candidate positions: a disc on each atom
                atom_colors.update({a: color for a in atoms})
            else:                       # candidate rings: a band along their bonds
                bond_colors.update({b.GetIdx(): color for b in mol.GetBonds()
                                    if b.GetBeginAtomIdx() in atoms and b.GetEndAtomIdx() in atoms})
            groups.setdefault(_where_text(item), []).append(f"{item.get('count', 1)} × {item['group']}")
        for where_text, parts in groups.items():
            key.append({"text": f"{' and '.join(parts)} on {where_text} (shaded); positions not resolved",
                        "color": roles[UNPLACED_ROLE]["color"]})

    for item in entry.get("tentative_parts", []):
        pattern = Chem.MolFromSmarts(item.get("smarts", ""))
        if pattern is None:
            raise ValueError(f"{where}: tentative_parts SMARTS {item.get('smarts')!r} does not parse")
        match = mol.GetSubstructMatch(pattern)
        if not match:
            raise ValueError(f"{where}: tentative_parts SMARTS {item['smarts']!r} matches nothing in the SMILES")
        role = item.get("role", TENTATIVE_ROLE)
        if role not in roles:
            raise ValueError(f"{where}: unknown role {role!r}; palette roles are {sorted(roles)}")
        color, atoms = _tint(roles[role]["color"]), set(match)
        atom_colors.update({a: color for a in atoms})
        bond_colors.update({b.GetIdx(): color for b in mol.GetBonds()
                            if b.GetBeginAtomIdx() in atoms and b.GetEndAtomIdx() in atoms})
        key.append({"text": f"Highlighted unit: {item.get('note') or 'tentative'}", "color": roles[role]["color"]})

    legend = ("+ " + ", ".join(f"{i.get('count', 1)} {i['group']}" for i in unplaced)
              + " (positions not resolved)") if unplaced else ""
    return atom_colors, bond_colors, legend, key


# --------------------------------------------------------------------------- naming

def _norm(text: str) -> str:
    text = re.sub(r"\s\([^)]*\)", " ", text or "")        # drop a trailing "(TCDCA)"-style abbreviation
    text = text.lower().replace("α", "alpha").replace("β", "beta")
    return re.sub(r"[^a-z0-9]", "", text)


def standardize_names(entries: list, lookup: bool, cache_path: str | None) -> None:
    names = [e["name"] for e in entries]
    # A skeleton with unplaced groups is not the compound, so its structure keys look up nothing.
    whole = [i for i, e in enumerate(entries) if not e.get("unplaced")]
    hits = pubchem_enrich.enrich(names, lookup=False, cache_path=None)
    if whole:
        found = pubchem_enrich.enrich([names[i] for i in whole], inchikeys=[entries[i]["inchikey"] for i in whole],
                                      smiles=[entries[i]["canonical_smiles"] for i in whole], cache_path=cache_path,
                                      lookup=lookup, max_seconds=PUBCHEM_SECONDS, n_synonyms=N_SYNONYMS)
        for i, hit in zip(whole, found):
            hits[i] = hit
    titles = []
    for entry, hit in zip(entries, hits):
        if entry.get("unplaced"):
            entry["name_cleaned"] = hit["modified_annotation"]
            entry["match_via"] = "none"
            entry["naming_note"] = "partial structure (substituent positions not resolved): no PubChem lookup; cleaned label shown"
            titles.append("")
            continue
        structural = hit["match_via"] in ("inchikey", "smiles")
        entry["name_cleaned"] = hit["modified_annotation"]
        entry["match_via"] = hit["match_via"]
        entry["pubchem_cid"] = hit["pubchem_cid"] if structural else ""
        entry["pubchem_title"] = hit["pubchem_title"] if structural else ""
        cid = f"PubChem CID {hit['pubchem_cid']} (“{hit['pubchem_title']}”, matched by {hit['match_via']})"
        known = {_norm(s) for s in [hit["pubchem_title"]] + hit["synonyms"].split("; ") if s}
        # The title becomes the name only when it is PubChem's name for the very compound proposed: an
        # exact, fully stereo-defined structure match whose synonyms include the proposed name. A record
        # for a structure with undefined stereocentres can be titled anything from the racemate to
        # "Ox bile extract", and a rare epimer's record is often titled "<drug> impurity 101".
        if structural and not entry["_stereo_defined"]:
            entry["naming_note"] = f"{cid} not used as the name: the structure has undefined stereocentres; cleaned label shown"
        elif structural and _norm(entry["name_cleaned"] or entry["name"]) in known:
            titles.append(hit["pubchem_title"])
            entry["naming_note"] = f"PubChem CID {hit['pubchem_cid']}, matched by {hit['match_via']}"
            continue
        elif structural:
            entry["naming_note"] = f"{cid} not used as the name; cleaned label shown"
            entry["name_conflict"] = (f"“{entry['name']}” is not among PubChem's names for this structure — "
                                      "confirm that the SMILES is the compound named")
        elif hit["match_via"] == "pending" or not lookup:
            entry["naming_note"] = "PubChem not reached; cleaned label shown"
        else:
            entry["naming_note"] = "no PubChem record for this structure; cleaned label shown"
        titles.append("")
    labels = resolve_display_label({"pubchem_common_name": titles,
                                    "modified_annotation": [e["name_cleaned"] for e in entries],
                                    "annotation": names})
    for entry, label in zip(entries, labels):
        entry["display_name"] = label
        del entry["_stereo_defined"]


# --------------------------------------------------------------------------- main

def neutral_mass_from_cache(path: str) -> float | None:
    with open(path, encoding="utf-8") as handle:
        return (json.load(handle).get("xic_basis") or {}).get("neutral_mass")


def build(entries: list, lookup: bool = True, cache_path: str | None = None,
          neutral_mass: float | None = None) -> list:
    """Enrich `final_structures` entries in place; return warnings. Raises ValueError on bad input."""
    warnings = []
    roles = load_palette()["roles"]
    for index, entry in enumerate(entries):
        where = f"final_structures[{index}]"
        for field in ("name", "smiles", "tier"):
            if not entry.get(field):
                raise ValueError(f"{where}: missing required field {field!r}")
        if entry["tier"] not in TIERS:
            raise ValueError(f"{where}: tier must be one of {TIERS}, got {entry['tier']!r}")
        check_partial(entry, where)
        for key in DERIVED:
            entry.pop(key, None)
        mol = Chem.MolFromSmiles(entry["smiles"])
        if mol is None:
            raise ValueError(f"{where} ({entry['name']}): RDKit cannot parse SMILES {entry['smiles']!r}")
        entry["canonical_smiles"] = Chem.MolToSmiles(mol)
        drawn = CalcMolFormula(mol)
        counts = _formula_counts(drawn)
        for item in entry.get("unplaced", []):
            for el, n in UNPLACED_GROUPS[item["group"]].items():
                counts[el] += n * item.get("count", 1)
        entry["formula"] = _hill(counts) if entry.get("unplaced") else drawn
        if entry["formula"] != drawn:
            entry["formula_drawn"] = drawn
        entry["monoisotopic_mass"] = round(_mass(counts) if entry.get("unplaced") else Descriptors.ExactMolWt(mol), 5)
        if not entry.get("unplaced"):
            entry["inchikey"] = Chem.MolToInchiKey(mol)
        else:
            entry["inchikey"] = ""
        entry["_stereo_defined"] = all(label != "?" for _, label in Chem.FindMolChiralCenters(
            mol, includeUnassigned=True, useLegacyImplementation=False))
        if neutral_mass:
            ppm = (entry["monoisotopic_mass"] - neutral_mass) / neutral_mass * 1e6
            if abs(ppm) > MASS_TOLERANCE_PPM:
                entry["mass_check"] = (f"structure mass {entry['monoisotopic_mass']:.5f} differs from the measured "
                                       f"neutral mass {neutral_mass:.5f} by {ppm:+.1f} ppm")
                warnings.append(f"{where} ({entry['name']}): {entry['mass_check']}")
        mol, entry["orientation"] = orient(mol)
        if entry["orientation"] != "standard ABCD":
            warnings.append(f"{where} ({entry['name']}): {entry['orientation']}; drawn with the default layout")
        atom_colors, bond_colors, legend, key = mark_partial(entry, mol, roles, where)
        entry["drawing_key"] = key
        entry["representation"] = "partial" if key else "complete"
        entry["svg"] = draw_svg(mol, atom_colors, bond_colors, legend)
    if entries:
        standardize_names(entries, lookup, cache_path)
        warnings += [f"{e['name']}: {e['name_conflict']}" for e in entries if e.get("name_conflict")]
    return warnings


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--context", required=True, help="the filled report context (OUT/ctx.json)")
    parser.add_argument("--out", help="where to write the enriched context (default: in place)")
    parser.add_argument("--cache", help="OUT/context_<N>.json, to check each structure's mass against the precursor")
    parser.add_argument("--no-pubchem", action="store_true", help="clean names only, no network")
    parser.add_argument("--pubchem-cache", help="PubChem lookup cache (default: pubchem_cache.json next to --context)")
    args = parser.parse_args(argv)

    with open(args.context, encoding="utf-8") as handle:
        context = json.load(handle)
    entries = context.get("final_structures")
    if not isinstance(entries, list):
        print("error: final_structures is missing or not a list; Section 10 is part of every report "
              "(SKILL.md Step 11)", file=sys.stderr)
        return 1
    if not entries:
        print("final_structures: [] — Section 10 will show final_structures_reason")
        return 0
    cache_path = args.pubchem_cache or os.path.join(os.path.dirname(os.path.abspath(args.context)), "pubchem_cache.json")
    neutral = neutral_mass_from_cache(args.cache) if args.cache else None
    try:
        warnings = build(entries, lookup=not args.no_pubchem, cache_path=cache_path, neutral_mass=neutral)
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    with open(args.out or args.context, "w", encoding="utf-8") as handle:
        json.dump(context, handle, indent=1, ensure_ascii=False)
    for entry in entries:
        print(f"{entry['display_name']}  [{entry['tier']}]  {entry['formula']}  {entry['representation']}  "
              f"{entry['orientation']}  ({entry['naming_note']})")
    for warning in warnings:
        print(f"warning: {warning}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
