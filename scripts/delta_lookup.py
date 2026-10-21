#!/usr/bin/env python3
"""Name a mass difference (two network nodes, or a cargo mass) from every delta table the skill ships.

    python3 delta_lookup.py 79.957 -14.016                    # look up deltas (Da)
    python3 delta_lookup.py 107.004 --tol 0.003 --max 8
    python3 delta_lookup.py --hypothesis SO3 --prepass OUT/prepass.json
    python3 delta_lookup.py --hypothesis glucuronidation --prepass OUT/prepass.json

Mass lookup needs no graphml: Step 3 uses it on any report to name a cargo mass (precursor - core,
a ladder residual, a cargo-retaining fragment), and dust_region.classify_precursor calls `lookup()`
for its unlisted-cargo residuals. Hypothesis mode needs the graphml's analog table (SKILL.md, "Delta
mass reference"). Step 0 D (core_loss_screen.small_losses) reads [NashDunn2024] directly.

Sign: delta = query (unknown) minus the other node, the convention of [Bittremieux2023]
(suspect minus library-annotated compound). Positive = the query is heavier.

Four sources, searched in this order (`lookup()` returns them merged, in this order, then by
error):
  1. references/bile_acid_deltas.tsv          [skill] bile-acid conjugations, core and acyl
                                              shifts, ion-form differences (all additions)
  2. references/nash_dunn_2024_mass_differences.tsv   [NashDunn2024], `keep` = 1 annotated rows
                                              (unsigned MS1 feature differences)
  3. references/suspect_library_deltas/delta_masses.tsv          [Bittremieux2023] observed
                                              deltas (signed, count >= 10)
  4. references/suspect_library_deltas/curated_modifications.tsv [Bittremieux2023] curated list
Sources 1, 2 and 4 list additions; a negative delta is matched to them at the opposite sign and
marked `reverse` (the query has LOST that group), with the formula change flipped to match.

Hypothesis mode reads the analog table that annotate_spectrum.py wrote to prepass.json
(gnps2.network.analogs) and lists every analog whose total delta, or any single hop, equals the
named modification in either direction. It never computes a network delta itself: with no
analog table it says why and checks nothing.

Every result is hypothesis grade: it names and ranks candidates, never limits them, and a call
resting on it is capped at `tentative`.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
from functools import lru_cache
from typing import Optional

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

REFS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "references")
BILE_ACID_TSV = os.path.join(REFS, "bile_acid_deltas.tsv")
NASH_DUNN_TSV = os.path.join(REFS, "nash_dunn_2024_mass_differences.tsv")
OBSERVED_TSV = os.path.join(REFS, "suspect_library_deltas", "delta_masses.tsv")
CURATED_TSV = os.path.join(REFS, "suspect_library_deltas", "curated_modifications.tsv")

TOL_DA = 0.005
TIER_CAP = "tentative"
SKILL, NASH_DUNN, BITTREMIEUX = "[skill]", "[NashDunn2024]", "[Bittremieux2023]"
SOURCE_ORDER = {"bile_acid": 0, "nash_dunn": 1, "observed": 2, "curated": 3}

MASS = {
    "C": 12.0, "H": 1.00782503207, "N": 14.0030740048, "O": 15.99491461956,
    "S": 31.97207100, "P": 30.97376163, "Na": 22.9897692809, "K": 38.96370668,
    "Cl": 34.96885268,
}
_ELEMENT_RE = re.compile(r"(Na|Cl|[CHNOSPK])(\d*)")
_PLAIN_FORMULA_RE = re.compile(r"^(?:(?:Na|Cl|[CHNOSPK])\d*)+$")
_SIGNED_PART_RE = re.compile(r"([+-])\s*((?:(?:Na|Cl|[CHNOSPK])\d*)+)")


# ---------------------------------------------------------------------------- formulas

def formula_mass(formula: str) -> float:
    """Mass of a plain formula ("SO3") or a signed formula change ("+C4H10N2 -O")."""
    formula = formula.strip()
    if _PLAIN_FORMULA_RE.match(formula):
        formula = "+" + formula
    total = 0.0
    for sign, body in _SIGNED_PART_RE.findall(formula):
        mass = sum(MASS[el] * (int(n) if n else 1) for el, n in _ELEMENT_RE.findall(body))
        total += mass if sign == "+" else -mass
    return total


def flip_formula(change: str) -> str:
    """'+C2H3NO' -> '-C2H3NO'; '+O -S' -> '-O +S'. Anything that is not a signed change is kept."""
    parts = _SIGNED_PART_RE.findall(change or "")
    if not parts:
        return change
    return " ".join(("-" if sign == "+" else "+") + body for sign, body in parts)


# ---------------------------------------------------------------------------- tables

def _read(path: str) -> Optional[list]:
    if not os.path.exists(path):
        return None
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


@lru_cache(maxsize=1)
def load_tables() -> dict:
    """Every source as a list of rows, or None when its file is missing."""
    nash = _read(NASH_DUNN_TSV)
    if nash is not None:
        nash = [r for r in nash if r["keep"] == "1" and r["delta_theo"] and r["annotation"]]
    return {"bile_acid": _read(BILE_ACID_TSV), "nash_dunn": nash,
            "observed": _read(OBSERVED_TSV), "curated": _read(CURATED_TSV)}


def sources_available() -> dict:
    return {name: rows is not None for name, rows in load_tables().items()}


def _candidate(source: str, theo: float, query: float, ref_mz: Optional[float], **fields) -> dict:
    err = query - theo
    out = {"source": source, "delta_theo": round(theo, 5), "err_da": round(err, 5),
           "err_ppm": None if not ref_mz else round(1e6 * err / ref_mz, 2)}
    out.update(fields)
    return out


def lookup(delta: float, tol_da: float = TOL_DA, ref_mz: Optional[float] = None,
           mirror_observed: bool = False) -> list:
    """Every candidate within `tol_da` of `delta`, across the four sources.

    `ref_mz` (the larger m/z of the pair) only adds a ppm error. Additions-only sources are also
    matched at -delta and marked `reverse`; the formula shown is then the change the QUERY carries
    (e.g. a -79.957 delta matched to sulfation reads '-SO3', reverse: True)."""
    tables = load_tables()
    out = []

    def additions(rows, key, kind, build):
        for row in rows or []:
            theo = float(row[key])
            for reverse in (False, True):
                signed = -theo if reverse else theo
                if abs(delta - signed) <= tol_da:
                    out.append(build(row, signed, reverse))

    additions(tables["bile_acid"], "delta_theo", "bile_acid", lambda r, signed, rev: _candidate(
        SKILL, signed, delta, ref_mz, table="bile_acid", reverse=rev,
        formula=flip_formula(r["formula"]) if rev else r["formula"], rationale=r["name"],
        kind=r["kind"], cites=r["source"], note=r["note"], count=None, status=None))
    additions(tables["nash_dunn"], "delta_theo", "nash_dunn", lambda r, signed, rev: _candidate(
        NASH_DUNN, signed, delta, ref_mz, table="nash_dunn", reverse=rev,
        formula=(("-" if rev else "+") + r["formula"]) if r["formula"] else "",
        rationale=r["annotation"].replace("H20", "H2O"), kind=r["annotation_class"],
        cites=NASH_DUNN, note=f"MS1 feature difference ({r['bile_acid_use'] or 'unassigned'})",
        count=None, status=None))

    for row in tables["observed"] or []:
        theo = float(row["delta_mass"])
        for opposite in ((False, True) if mirror_observed else (False,)):
            signed = -theo if opposite else theo
            if abs(delta - signed) <= tol_da:
                cands = row["candidates"].split(" || ") if row["candidates"] else []
                out.append(_candidate(
                    BITTREMIEUX, signed, delta, ref_mz, table="observed", reverse=opposite,
                    formula="", rationale=" || ".join(cands) if cands else "(no rationale in the paper's table)",
                    kind="observed suspect delta", cites=BITTREMIEUX,
                    note="; ".join(x for x in (row["paper_note"], row["formula_note"],
                                               "matched at the opposite sign" if opposite else "") if x),
                    count=int(row["count"]), n_compounds=int(row["n_compounds"]), status=row["status"]))

    additions(tables["curated"], "mz_delta", "curated", lambda r, signed, rev: _candidate(
        BITTREMIEUX, signed, delta, ref_mz, table="curated", reverse=rev,
        formula=(flip_formula(r["formula"]) if rev else r["formula"]) + (
            f" ({r['formula_check']}, do not trust)" if r["formula_check"] in ("mismatch", "unparsed") else ""),
        rationale=r["rationale"] or "(formula only)", kind=r["collection"], cites=BITTREMIEUX,
        note=r["source"], count=None, status=None))

    out.sort(key=lambda c: (SOURCE_ORDER[c["table"]], abs(c["err_da"])))
    # The curated list repeats entries (one per collection); keep the first of each.
    seen, unique = set(), []
    for c in out:
        key = (c["table"], c["delta_theo"], c["formula"], c["rationale"])
        if key not in seen:
            seen.add(key)
            unique.append(c)
    return unique


def top_candidates(candidates: list, per_source: int = 2, limit: int = 5) -> list:
    """A short, source-balanced list for tables: the best `per_source` of each source, in order."""
    taken, out = {}, []
    for c in candidates:
        if taken.get(c["table"], 0) < per_source:
            taken[c["table"]] = taken.get(c["table"], 0) + 1
            out.append(c)
    return out[:limit]


def candidate_label(c: dict) -> str:
    """'+SO3 sulfation [skill]' / 'O-Sulfonation (count 625) [Bittremieux2023]'."""
    name = c["rationale"]
    if c["table"] == "observed":
        name = name.split(" || ")[0]
        # Residue swaps apply to peptides only; keep them out of a bile-acid label.
        head, _, terms = name.partition(": ")
        kept = [t for t in terms.split("; ") if t and not t.startswith("AA substitution")] if terms else []
        if terms:
            name = f"{head}: {'; '.join(kept)}" if kept else f"{head}: AA substitution only (peptides)"
        name = f"{name} (count {c['count']})"
    bare = c["formula"].split(" (")[0] if c["formula"] else ""
    formula = f"{c['formula']} " if bare and bare not in name and bare.lstrip("+-") != name.strip() else ""
    return f"{formula}{name}{' (reverse)' if c['reverse'] and c['table'] != 'observed' else ''} {c['source']}"


# ---------------------------------------------------------------------------- hypotheses

def resolve_hypothesis(text: str) -> dict:
    """A name or alias from the bile-acid layer, a formula, or a mass -> {label, mass, formula}."""
    text = text.strip()
    try:
        return {"label": text, "mass": abs(float(text)), "formula": None}
    except ValueError:
        pass
    wanted = text.lower()
    for row in load_tables()["bile_acid"] or []:
        names = [row["name"].lower()] + [a.strip().lower() for a in row["aliases"].split(";") if a.strip()]
        if wanted in names or wanted == row["formula"].lstrip("+").lower():
            return {"label": row["name"], "mass": float(row["delta_theo"]), "formula": row["formula"]}
    if _PLAIN_FORMULA_RE.match(text) or _SIGNED_PART_RE.match(text):
        mass = formula_mass(text)
        if mass:
            return {"label": text, "mass": abs(mass), "formula": text}
    raise ValueError(f"cannot read hypothesis {text!r}: give a mass, a formula (e.g. SO3) or a name "
                     f"from references/bile_acid_deltas.tsv (e.g. sulfation, taurine, glucuronidation)")


def check_hypothesis(hypothesis: str, prepass: dict, tol_da: float = TOL_DA) -> dict:
    """Which network analogs differ from the query by the hypothesised modification.

    Reads only `gnps2.network.analogs` from prepass.json; every delta in it came from the graphml.
    """
    hyp = resolve_hypothesis(hypothesis)
    network = (prepass.get("gnps2") or {}).get("network")
    if not (prepass.get("gnps2") or {}).get("supplied"):
        return {"hypothesis": hyp, "checked": False, "reason": "no graphml was supplied: nothing to check"}
    if not network or not network.get("available"):
        reason = (network or {}).get("reason") or "the query spectrum was not tied to a network node"
        return {"hypothesis": hyp, "checked": False, "reason": reason}
    analogs = network.get("analogs") or {}
    if not analogs.get("computed"):
        return {"hypothesis": hyp, "checked": False, "reason": analogs.get("reason", "no analog table")}

    matches = []
    for row in analogs["rows"]:
        if row["delta"] is not None:
            options = [row["delta"]] if row["delta_sign"] == "known" else [row["delta"], -row["delta"]]
            for value in options:
                for direction in (1, -1):
                    if abs(value - direction * hyp["mass"]) <= tol_da:
                        matches.append({"id": row["id"], "node_id": row["node_id"], "where": "total",
                                        "delta": value, "err_da": round(value - direction * hyp["mass"], 5),
                                        "reading": _reading(direction, hyp, row),
                                        "library_name": row["library_name"], "hops": row["hops"],
                                        "sign_known": row["delta_sign"] == "known"})
    # One edge sits on the paths to many nodes: report each matching hop once, with the rows whose
    # path runs through it. The query's own edges are already covered by the totals above.
    hop_matches: dict = {}
    for row in analogs["rows"]:
        for i, hop in enumerate(row["path_hops"]):
            if hop["delta"] is None or i == 0:
                continue
            key = (hop["from"], hop["to"])
            if key in hop_matches:
                hop_matches[key]["on_paths_to"].append(row["id"])
                continue
            for direction in (1, -1):
                if abs(hop["delta"] - direction * hyp["mass"]) <= tol_da:
                    hop_matches[key] = {
                        "id": row["id"], "node_id": row["node_id"], "where": f"hop {i + 1}",
                        "hop": f"{hop['from']} -> {hop['to']}", "delta": hop["delta"],
                        "err_da": round(hop["delta"] - direction * hyp["mass"], 5),
                        "reading": f"{hop['from']} = {hop['to']} {'+' if direction > 0 else '-'} {hyp['label']}",
                        "library_name": row["library_name"], "hops": row["hops"],
                        "sign_known": hop["sign"] == "known", "on_paths_to": [row["id"]]}
                    break
    matches += list(hop_matches.values())
    return {"hypothesis": hyp, "checked": True, "tolerance_da": tol_da, "matches": matches,
            "n_analogs_checked": len(analogs["rows"]), "tier_cap": TIER_CAP,
            "message": (f"{len(matches)} network difference(s) match {hyp['label']} ({hyp['mass']:.4f} Da)"
                        if matches else f"no network difference matches {hyp['label']} ({hyp['mass']:.4f} Da)")}


def _reading(direction: int, hyp: dict, row: dict) -> str:
    other = row["library_name"] or f"node {row['node_id']}"
    return f"query = {other} {'+' if direction > 0 else '-'} {hyp['label']}"


# ---------------------------------------------------------------------------- CLI

def _print_lookup(delta: float, args) -> None:
    cands = lookup(delta, args.tol, mirror_observed=args.mirror)
    print(f"delta {delta:+.4f} (query minus other node; tol {args.tol} Da)")
    if not cands:
        print("  no entry in any table within tolerance")
    for c in cands[: args.max]:
        extra = f"; {c['note']}" if c["note"] else ""
        print(f"  {c['delta_theo']:+.5f} (err {c['err_da']:+.5f}) {candidate_label(c)}{extra}")
    if len(cands) > args.max:
        print(f"  ... {len(cands) - args.max} more (raise --max or lower --tol)")


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("delta", type=float, nargs="*", help="delta mass(es) in Da, query minus other node")
    p.add_argument("--tol", type=float, default=TOL_DA, help=f"tolerance in Da (default {TOL_DA})")
    p.add_argument("--mirror", action="store_true",
                   help="also match the [Bittremieux2023] observed table at the opposite sign")
    p.add_argument("--max", type=int, default=15, help="max candidates printed per delta (default 15)")
    p.add_argument("--hypothesis", help="a modification to check against the network analogs: a name "
                                        "(sulfation, taurine, ...), a formula (SO3) or a mass")
    p.add_argument("--prepass", help="prepass.json written by annotate_spectrum.py with --graphml")
    p.add_argument("--json", action="store_true", help="print JSON")
    args = p.parse_args(argv)

    missing = [name for name, ok in sources_available().items() if not ok]
    if missing:
        print(f"note: delta table(s) not found and skipped: {', '.join(missing)}", file=sys.stderr)

    if args.hypothesis:
        if not args.prepass:
            p.error("--hypothesis needs --prepass OUT/prepass.json (the analog table comes from the graphml)")
        with open(args.prepass, encoding="utf-8") as handle:
            prepass = json.load(handle)
        try:
            result = check_hypothesis(args.hypothesis, prepass, args.tol)
        except ValueError as exc:
            print(str(exc), file=sys.stderr)
            return 2
        if args.json:
            print(json.dumps(result, indent=2))
        elif not result["checked"]:
            print(f"{result['hypothesis']['label']}: not checked -- {result['reason']}")
        else:
            print(result["message"] + f" (tol {result['tolerance_da']} Da, {result['n_analogs_checked']} analogs; "
                                       f"hypothesis grade, cap {TIER_CAP})")
            for m in result["matches"]:
                sign = "" if m["sign_known"] else " [sign unknown: no node m/z]"
                via = (f"; on the path to {', '.join(m['on_paths_to'])}" if len(m.get("on_paths_to", [])) > 1 else "")
                print(f"  {m['id']} node {m['node_id']} ({m['where']}{', ' + m['hop'] if 'hop' in m else ''}): "
                      f"delta {m['delta']:+.4f} (err {m['err_da']:+.5f}) -> {m['reading']}{sign}{via}")
        return 0

    if not args.delta:
        p.error("give one or more deltas, or --hypothesis with --prepass")
    if args.json:
        print(json.dumps({str(d): lookup(d, args.tol, mirror_observed=args.mirror) for d in args.delta}, indent=2))
        return 0
    for d in args.delta:
        _print_lookup(d, args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
