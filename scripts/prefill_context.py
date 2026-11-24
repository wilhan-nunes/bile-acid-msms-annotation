#!/usr/bin/env python3
"""Pre-fill the report context with every MECHANICAL field, and mark the rest TODO.

    python3 prefill_context.py --prepass out/prepass.json --formula out/formula_table.json \
        --context out/context_5499.json --out out/ctx_prefill.json

Reads the pre-pass JSON (annotate_spectrum.py), the formula table (formula_table.py) and the
extract_context cache, and writes a context in the shape of report_template/example_context.json:

  filled   precursor_rows, collision_energy_note (energy < 44), spectrum_image_src and
           spectrum_caption, confirmatory rows (core pair, dust count, ion form, each passed
           isomer query in the matched category, precursor exact-mass arithmetic), exclusionary
           rows (each failed query in the matched category's subtree, the absent core rows,
           contaminant classes with none of their ions), the ammonium row, validation_pass_text
           and parity_check_text, chromatography_rows, species_context_rows "Host prior" (from
           the file name), tree_stall_section (bin, intro, bullets) and footer_text.
  TODO     everything that needs judgment: the annotation statement, aspect_rows,
           cargo_evidence_groups, unresolved_aspects, skeleton_note, the expected producer and
           plausible route, follow-ups, interpretation text that needs judgment, the tree-stall
           conclusion, decision_tree and decision_tree_verdict. Each is a string starting
           "TODO:" -- render_report.py refuses to render while any remains.

Row ids are stable (C1.., X1.. in a fixed order) and `_next_ids` says which id to use next, so
rows can be added without renumbering. `_agent_notes` (ignored by the template) carries the
pre-pass facts the agent must still place: the pre-pass `unresolved` list, cargo-like ions, passed
queries outside the matched category, contaminant ions that WERE seen, borderline ratios.

Nothing here applies a rule the pre-pass did not already apply; it restates computed facts.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import adduct_context
import context_cache
import msql_eval
import network_check
import query_catalog
import specialist_quotes

TODO = "TODO:"
LOW_COLLISION_ENERGY = 44.0                 # annotate_spectrum.LOW_COLLISION_ENERGY
BORDERLINE_FRACTION = 0.10                  # a ratio within 10 % of a bound -> run --engine both
H2O = 18.010565
HERE = os.path.dirname(os.path.abspath(__file__))


def _skill_name(default: str = "bile-acid-msms-annotation") -> str:
    """The versioned name from SKILL.md's frontmatter (e.g. bile-acid-msms-annotation-v5.2), so the
    report footer names the release that produced it."""
    try:
        with open(os.path.join(os.path.dirname(HERE), "SKILL.md"), encoding="utf-8") as handle:
            match = re.search(r"^name:\s*(\S+)\s*$", handle.read().split("\n---", 1)[0], re.M)
    except OSError:
        return default
    return match.group(1) if match else default


SKILL_NAME = _skill_name()
QUERY_SOURCE = "scripts/rules/massql_queries.yaml — [Mohanty2026-AC]"
CORE_SOURCE = "carbon_count_massql_table.md — [TrackSheet], [Mohanty2026-AC]"

# Contaminant-class marker ions (nomenclature_glossary.md; exact masses as used in the worked example).
CONTAMINANT_CLASSES = (
    ("PC / lysoPC head group", (86.0964, 104.1070, 124.9998, 184.0733)),
    ("phthalate", (149.0233, 167.0339)),
    ("acylcarnitine", (85.0284,)),
)
PEG_UNIT = 44.026215
CONTAMINANT_TOL_DA = 0.005
CONTAMINANT_MIN_PCT = 1.0

HOSTS = (("mice", "mouse"), ("mouse", "mouse"), ("murine", "mouse"), ("rat", "rat"), ("human", "human"),
         ("pig", "pig"), ("porcine", "pig"), ("dog", "dog"), ("canine", "dog"), ("cat", "cat"),
         ("feline", "cat"), ("fish", "fish"), ("chicken", "chicken"), ("cow", "cow"), ("bovine", "cow"))
SAMPLES = (("stomachconts", "stomach contents"), ("stomach", "stomach"), ("feces", "feces"),
           ("fecal", "feces"), ("faeces", "feces"), ("liver", "liver"), ("bile", "bile"),
           ("serum", "serum"), ("plasma", "plasma"), ("cecum", "cecum"), ("caecum", "cecum"),
           ("colon", "colon"), ("ileum", "ileum"), ("jejunum", "jejunum"), ("duodenum", "duodenum"),
           ("urine", "urine"))


# --------------------------------------------------------------------------- small helpers

def f4(x) -> str:
    return f"{x:.4f}"


def pct(x) -> str:
    return f"{x:.2f}"


def ppm_s(x) -> str:
    return f"{x:+.1f}"


def _formula_row_for(formula: dict, mz: float):
    best, err = None, 1e9
    for row in formula["rows"]:
        e = abs(row["mz"] - mz)
        if e < err:
            best, err = row, e
    return best if err <= 0.002 else None


def _published_descriptions() -> dict:
    """Query text (normalized) -> the published table's description, so a bin is named the
    way [Mohanty2026-AC] names it. Empty if the table cannot be read."""
    path = os.path.join(HERE, "..", "assets", "ac5c05677_si_002.xlsx")
    try:
        import pandas as pd

        sheet = pd.read_excel(path, header=None)
    except Exception:  # noqa: BLE001 - optional nicety
        return {}
    out = {}
    for _, row in sheet.iterrows():
        values = [str(v) for v in row.values if str(v) != "nan"]
        query = next((v for v in values if v.strip().upper().startswith("QUERY")), None)
        if query and len(values) >= 3:
            out[" ".join(msql_eval.normalize_query(query).split())] = values[2]
    return out


def _subtree(tree: dict, category: str) -> list:
    names = []

    def walk(node):
        for name, child in (node or {}).items():
            names.append(name)
            walk(child)
    walk(tree.get(category, {}))
    return names


def _ratio_text(match: dict) -> tuple[str, bool]:
    req, tol = match["required_ratio"], match["tolerance_percent"]
    lo, hi = req * (1 - tol / 100), req * (1 + tol / 100)
    obs = match["observed_ratio_to_reference"]
    borderline = obs is not None and any(abs(obs - b) <= BORDERLINE_FRACTION * b for b in (lo, hi) if b > 0)
    return (f"obs {obs:.3f}× vs required {req:g}× ±{tol:g}% ({lo:.3g}–{hi:.3g})", borderline)


def _condition_ions(result: dict) -> list:
    """(target, observed, %base, ppm) for every peak condition that matched."""
    ions = []
    for c in result["conditions"]:
        if c["kind"] == "MS2PREC" or not c["matched_mz"]:
            continue
        ions.append((c["target_mz"], c["matched_mz"][0], c["matched_intensity_percent"], c["mass_error_ppm"]))
    return ions


# --------------------------------------------------------------------------- figure roles

def mechanical_roles(prepass: dict) -> dict:
    """m/z -> palette role for the ions the pre-pass itself uses: the core pair (core), the ions
    of passed isomer queries in the matched category (isomer_ratio) and the base peak
    (base_peak). plot_spectrum.py uses this when given the pre-pass JSON as --evidence."""
    roles = {}
    for name in prepass["core_class_screen"]["hits"]:
        for _, obs, _, _ in _condition_ions(prepass["core_class_screen"]["results"][name]):
            roles.setdefault(round(obs, 4), "core")
    tree = query_catalog.load_tree()
    in_category = set()
    for match in prepass["classification"]["matched"]:
        in_category |= set(_subtree(tree, match["category"]))
    for name in prepass["isomer_queries"]["hits"]:
        if name not in in_category:
            continue
        for _, obs, _, _ in _condition_ions(prepass["isomer_queries"]["results"][name]):
            roles.setdefault(round(obs, 4), "isomer_ratio")
    base = prepass["input"].get("base_peak_mz")
    if base is not None:
        roles.setdefault(round(base, 4), "base_peak")
    return roles


# --------------------------------------------------------------------------- sections

INPUT_LABELS = {"mzml": "mzML", "mgf": "MGF entry", "peaks": "peak list"}


def input_label(meta: dict) -> str:
    return INPUT_LABELS.get(meta.get("input", "mzml"), "input")


def precursor_rows(prepass, cache, formula) -> list:
    meta, info, ion = cache.meta, prepass["input"], prepass["ion_form"]
    kind, label = meta.get("input", "mzml"), input_label(meta)
    precursor_source = {"mzml": "mzML scan header", "mgf": "MGF PEPMASS"}.get(kind, "peak list")
    if meta.get("precursor_source") and meta["precursor_source"] != "labelled in the input":
        precursor_source = meta["precursor_source"]
    rows = [{"field": "Precursor m/z", "value": f"{info['precursor_mz']:.5f}", "source": precursor_source}]
    if ion["available"] and ion["best"]:
        partners = ", ".join(f"{c['adduct']} {c['observed_mz']:.5f}" for c in ion["best"]["corroborating_ions"])
        rows.append({"field": "Ion form",
                     "value": f"{ion['best']['adduct']}, z = {ion['inferred_charge']} (measured, not assumed)",
                     "source": f"MS1 scan {ion['ms1_scan']}; {ion['charge_source']}"
                               + (f"; corroborated by {partners} in the same MS1" if partners else "")})
        rows.append({"field": "Neutral monoisotopic mass", "value": f"{ion['best']['neutral_mass']:.5f}",
                     "source": "from the adduct assignment"})
    elif meta["xic_basis"]["source"].startswith("Step 0"):
        rows.append({"field": "Ion form",
                     "value": f"{meta['xic_basis']['adduct']} from the Step 0 ion-form screen (MS2 evidence; tentative)",
                     "source": "ion form unresolved from MS1: " + (ion.get("reason") or "no MS1")
                               + "; " + meta["xic_basis"]["source"]})
    else:
        rows.append({"field": "Ion form", "value": f"{meta['xic_basis']['adduct']} assumed (not measured)",
                     "source": "ion form unresolved from MS1: " + (ion.get("reason") or "no MS1")})
    cands = formula["precursor"]["candidates"]
    if cands:
        alt = "; ".join(f"{c['neutral_formula']} ({c['ppm']:+.2f} ppm)" for c in cands[1:4])
        rows.append({"field": "Neutral formula candidates (±5 ppm, C/H/N≤3/O/S≤2)",
                     "value": f"{cands[0]['neutral_formula']} ({cands[0]['ppm']:+.2f} ppm)"
                              + (f"; also within 5 ppm: {alt}" if alt else ""),
                     "source": "formula_table.py (mass alone does not choose among these)"})
    run = meta["run"]
    if info["rt_minutes"] is None:
        rt_value = f"not recorded in this {label}"
    elif run.get("length_min") is None:
        rt_value = f"{info['rt_minutes']:.3f} min (run length not available from this {label})"
    else:
        rt_value = f"{info['rt_minutes']:.3f} min ({run['length_min']:.1f} min total run)"
    rows.append({"field": "Retention time", "value": rt_value, "source": label})
    ce = info["collision_energy"]
    rows.append({"field": "Polarity / collision energy",
                 "value": f"{info['polarity'] or 'not stated'} ESI / "
                          + (f"HCD {ce:g}" if ce is not None else "collision energy not stated"),
                 "source": label + (f"; filter: {meta['filter_string']}" if meta.get("filter_string") else "")})
    if run.get("instrument_model"):
        rows.append({"field": "Instrument", "value": run["instrument_model"]
                     + (f" ({run['software']})" if run.get("software") else ""), "source": "mzML header"})
    iso = meta.get("isolation_window") or {}
    if iso:
        lo, hi = iso.get("lower_offset"), iso.get("upper_offset")
        centre = iso.get("target_mz", info["precursor_mz"])
        n_inside = "?"
        ms1 = cache.nearest_ms1
        if ms1 is not None and lo is not None and hi is not None:
            keep = (ms1.mz >= centre - lo) & (ms1.mz <= centre + hi) & (ms1.intensity >= 0.01 * ms1.intensity.max())
            n_inside = int(keep.sum())
        rows.append({"field": "Isolation window",
                     "value": f"{centre:.3f} −{lo:g}/+{hi:g} Da; {n_inside} MS1 ion(s) ≥1% inside it",
                     "source": f"mzML; MS1 scan {ms1.scan if ms1 is not None else '—'}"})
    rows.append({"field": "Peaks in MS2", "value": f"{info['n_peaks']}; base peak {info['base_peak_mz']:.4f}",
                 "source": label})
    same = meta.get("same_precursor_ms2", [])
    if kind == "peaks":
        rows.append({"field": "Other MS2 on this precursor", "value": "not available (a single peak list)",
                     "source": "extract_context.py"})
    else:
        rows.append({"field": "Other MS2 on this precursor (whole run)" if kind == "mzml"
                              else "Other MS2 on this precursor (whole file)",
                     "value": ("none" if not same else
                               ", ".join(f"scan {s['scan']}" + (f" @ {s['rt_min']} min" if s["rt_min"] is not None else "")
                                         for s in same[:6])
                               + (f" (+{len(same) - 6} more)" if len(same) > 6 else "")),
                     "source": "extract_context.py"})
    if "engine_comparison" in prepass:
        cmp_ = prepass["engine_comparison"]
        rows.append({"field": "Engine cross-check",
                     "value": "Pure evaluator and reference massql engine agree on every query" if cmp_["agree"]
                              else "ENGINES DISAGREE — calls unverified: " + json.dumps(cmp_["disagreements"]),
                     "source": "--engine both"})
    else:
        rows.append({"field": "Engine cross-check", "value": "not run (pure evaluator only; no borderline ratio)",
                     "source": "--engine pure (default)"})
    return rows


def confirmatory_rows(prepass, cache, formula, published, notes) -> list:
    rows = []
    # C1: core pair (one multi-ion row)
    for name in prepass["core_class_screen"]["hits"]:
        ions = _condition_ions(prepass["core_class_screen"]["results"][name])
        assigned = [_formula_row_for(formula, o) for _, o, _, _ in ions]
        rows.append({
            "role": "core", "mz": [f4(o) for _, o, _, _ in ions], "pct_base": [pct(p) for _, _, p, _ in ions],
            "assignment": [r["formula"] if r and "formula" in r else "—" for r in assigned],
            "calc": [f4(r["calc_mz"]) if r and "calc_mz" in r else "—" for r in assigned],
            "ppm": [ppm_s(r["ppm"]) if r and "ppm" in r else "—" for r in assigned],
            "interpretation": f"Core-class query <strong>{name}</strong> passed: dehydrated-core pair present "
                              f"(query targets {', '.join(f'{t:g}' for t, _, _, _ in ions)}, ±0.01 Da"
                              + (f", ≥{query_catalog.ADAPTED_PAIR_FLOOR_PCT:g}% each — floor adapted from the "
                                 f"published {query_catalog.PUBLISHED_PAIR_FLOOR_PCT:g}%"
                                 + ("; <em>passes only under the adapted floor (relaxed gate): core call and "
                                    "overall tier ≤ tentative; later steps graded on their own evidence</em>"
                                    if min(p for _, _, p, _ in ions) < query_catalog.PUBLISHED_PAIR_FLOOR_PCT else "")
                                 if name in query_catalog.PAIR_FLOOR_ADAPTED else "") + ")",
            "source": CORE_SOURCE + ("; floor 5 % → 1 % [Adaptation-2026-10-18]"
                                     if name in query_catalog.PAIR_FLOOR_ADAPTED else "")})
        rows[-1]["_quote_kind"] = "core_pair"
    # C2: dust count
    dust = prepass["dust_region"]
    if dust["applicable"]:
        ring = dust["ring_ions"]
        lo, hi = dust["window_mz"]
        rows.append({
            "role": "structure", "in_figure": False,
            "mz": f"{len(ring)} ring ions", "pct_base": f"≥{dust['min_relative_intensity'] * 100:g}",
            "assignment": "odd-mass C/H/O", "calc": "—",
            "ppm": f"max |{max((abs(i['ppm']) for i in ring), default=0):.1f}|",
            "interpretation": (f"Dust region m/z {lo:g}–{hi:g}: {len(ring)} ring-derived ions (need "
                               f"{dust['min_ions_required']}) → {'passes' if dust['passes'] else 'does not pass'}: "
                               + ", ".join(f"{i['mz']:.4f} ({i['formula']})" for i in ring)
                               + (f". Set aside as N/S-bearing (cargo-like): "
                                  + ", ".join(f"{i['mz']:.4f}" for i in dust["nitrogen_sulfur_ions"])
                                  if dust["nitrogen_sulfur_ions"] else "")),
            "source": "dust_region_rules.md — [Specialist heuristic — Revision-2026-09-21]"})
        rows[-1]["_quote_kind"] = "dust"
    # C3: ion form
    ion = prepass["ion_form"]
    if ion["available"] and ion["best"]:
        best = ion["best"]
        rows.append({
            "role": "structure", "in_figure": False,
            "mz": f4(prepass["input"]["precursor_mz"]), "pct_base": "MS1",
            "assignment": f"{best['adduct']}, z = {ion['inferred_charge']}", "calc": "—", "ppm": "—",
            "interpretation": (f"Ion form measured from MS1 scan {ion['ms1_scan']}: {ion['charge_source']}; "
                               + (", ".join(f"{c['adduct']} {c['observed_mz']:.4f} (expected {c['expected_mz']:.4f})"
                                            for c in best["corroborating_ions"]) or "no corroborating ion")
                               + f" in the same scan. Confidence: {ion['confidence']}."),
            "source": "ms1_context.assess_ion_form (SKILL.md Input handling, step 2)"})
    # C4..: passed isomer queries in the matched category
    tree = query_catalog.load_tree()
    matched_cats = [m["category"] for m in prepass["classification"]["matched"]]
    in_category = set()
    for cat in matched_cats:
        in_category |= set(_subtree(tree, cat))
    queries = query_catalog.load_isomer_queries()
    for name in prepass["isomer_queries"]["hits"]:
        result = prepass["isomer_queries"]["results"][name]
        if name not in in_category:
            notes.append(f"Isomer query '{name}' passed but lies outside the matched category "
                         f"({', '.join(matched_cats) or 'none'}); not used as evidence for this call.")
            continue
        ions = _condition_ions(result)
        core_row = rows[0] if rows and rows[0]["role"] == "core" else None
        if (name.endswith("_stage1") and core_row is not None
                and sorted(f4(o) for _, o, _, _ in ions) == sorted(core_row["mz"])):
            core_row["interpretation"] += f"; the tree's <strong>{name}</strong> query passes on the same two ions"
            core_row["source"] += "; " + QUERY_SOURCE
            continue
        ratios, borderline = [], False
        for c in result["conditions"]:
            if c["intensity_match"]:
                text, near = _ratio_text(c["intensity_match"])
                ratios.append(text)
                borderline |= near
        if borderline:
            notes.append(f"'{name}' passes near a bound (within 10%): run annotate_spectrum.py --engine both "
                         "and say how close the margin is.")
        assigned = [_formula_row_for(formula, o) for _, o, _, _ in ions]
        desc = published.get(" ".join(msql_eval.normalize_query(queries.get(name, "")).split()))
        rows.append({
            "role": "core" if name.endswith("_stage1") else "isomer_ratio",
            "mz": [f4(o) for _, o, _, _ in ions], "pct_base": [pct(p) for _, _, p, _ in ions],
            "assignment": [r["formula"] if r and "formula" in r else "—" for r in assigned],
            "calc": [f4(r["calc_mz"]) if r and "calc_mz" in r else "—" for r in assigned],
            "ppm": [ppm_s(r["ppm"]) if r and "ppm" in r else "—" for r in assigned],
            "interpretation": (f"{name} query PASSED" + (f" ({desc})" if desc else "")
                               + (": " + "; ".join(ratios) if ratios else ": presence")
                               + (" — <em>near a bound</em>" if borderline else "")),
            "source": QUERY_SOURCE})
    # last: precursor exact-mass arithmetic
    cands = formula["precursor"]["candidates"]
    if cands:
        top = cands[0]
        rows.append({
            "role": "structure", "in_figure": False,
            "mz": f"{formula['precursor']['neutral_mass']:.5f} (neutral)", "pct_base": "—",
            "assignment": top["neutral_formula"], "calc": f"{top['neutral_calc']:.5f}", "ppm": ppm_s(top["ppm"]),
            "interpretation": (f"Exact-mass fit of the neutral from {formula['precursor']['adduct']} "
                               f"({formula['precursor']['adduct_source']}). "
                               + (f"{len(cands) - 1} other formula(s) within 5 ppm "
                                  f"({', '.join(c['neutral_formula'] for c in cands[1:4])}…); mass alone does not "
                                  "choose — the fragment evidence must. " if len(cands) > 1 else "")
                               + TODO + " say which candidate the fragments support and why."),
            "source": "precursor arithmetic (formula_table.py)"})
        rows[-1]["_quote_kind"] = "precursor_arithmetic"
    for i, row in enumerate(rows, start=1):
        specialist_quotes.attach(row, "confirmatory", kind=row.pop("_quote_kind", None))
        row["id"] = f"C{i}"
        rows[i - 1] = {"id": row.pop("id"), **row}
    return rows


def exclusionary_rows(prepass, cache, formula, published, ammonium_row, notes) -> list:
    rows = []
    tree = query_catalog.load_tree()
    queries = query_catalog.load_isomer_queries()
    for match in prepass["classification"]["matched"]:
        for name in _subtree(tree, match["category"]):
            if name in prepass["isomer_queries"]["hits"] or name not in prepass["isomer_queries"]["results"]:
                continue
            result = prepass["isomer_queries"]["results"][name]
            failed = [c for c in result["conditions"] if not c["passed"]]
            parts = []
            for c in failed:
                if c["intensity_match"] and c["intensity_match"].get("observed_ratio_to_reference") is not None:
                    parts.append(f"{c['target_mz']:g}: " + _ratio_text(c["intensity_match"])[0])
                else:
                    parts.append(c["reason"] or f"{c['target_mz']} not satisfied")
            desc = published.get(" ".join(msql_eval.normalize_query(queries.get(name, "")).split()))
            reached = name in match["path"] or name in match.get("unresolved_children", [])
            rows.append({
                "role": "isomer_ratio",
                "not_observed": f"{name} failed: " + "; ".join(parts),
                "rules_out": (f"The {name} bin" + (f" ({desc})" if desc else "")
                              + ("" if reached else " — below the node where the tree stopped, so this is "
                                                    "the query's own result, not a tree step")),
                "source": QUERY_SOURCE})
    absent = [n for n, r in prepass["core_class_screen"]["results"].items() if not r["passed"]]
    if absent:
        pairs = []
        for n in absent:
            targets = [c["target_mz"] for c in prepass["core_class_screen"]["results"][n]["conditions"]
                       if c["target_mz"] is not None]
            pairs.append(f"{n} ({'/'.join(f'{t:g}' for t in targets)})")
        rows.append({"role": "core", "not_observed": "Core-class rows absent: " + "; ".join(pairs),
                     "rules_out": "The hydroxylation counts and core classes those rows define",
                     "source": CORE_SOURCE})
    spec = cache.target
    rel = 100 * spec.intensity / spec.intensity.max()
    absent_classes, seen = [], []
    for label, ions in CONTAMINANT_CLASSES:
        hits = [m for m in ions if np.any((np.abs(spec.mz - m) <= CONTAMINANT_TOL_DA) & (rel >= CONTAMINANT_MIN_PCT))]
        (seen if hits else absent_classes).append((label, ions, hits))
    peg_run = _peg_series(spec.mz, rel)
    for label, ions, hits in seen:
        notes.append(f"Contaminant marker(s) for {label} present: {', '.join(f'{h:.4f}' for h in hits)} "
                     "— check before excluding that class (nomenclature_glossary.md).")
    if peg_run >= 4:
        notes.append(f"A {peg_run}-peak 44.0262 Da series is present — check for PEG.")
    if absent_classes or peg_run < 4:
        text = "; ".join(f"no {'/'.join(f'{m:.4f}' for m in ions)} ({label})" for label, ions, _ in absent_classes)
        if peg_run < 4:
            text += ("; " if text else "") + "no 44.0262 Da repeat series (PEG)"
        rows.append({"role": "excluded", "not_observed": text + f" (±{CONTAMINANT_TOL_DA} Da, ≥{CONTAMINANT_MIN_PCT:g}% base)",
                     "rules_out": "Those non-bile-acid contaminant classes", "source": "nomenclature_glossary.md"})
    if ammonium_row["table"] == "exclusionary":
        rows.append(dict(ammonium_row["row"]))
        if not ammonium_row["row"]["rules_out"].startswith("Nothing"):
            specialist_quotes.attach(rows[-1], "exclusionary", kind="ammonium_absent")
    for i, row in enumerate(rows, start=1):
        if "quote_ids" not in row:
            specialist_quotes.attach(row, "exclusionary")
        rows[i - 1] = {"id": f"X{i}", **row}
    return rows


def _peg_series(mz: np.ndarray, rel: np.ndarray) -> int:
    """Longest run of peaks (>=1 % base) spaced by one CH2CH2O unit."""
    peaks = mz[rel >= CONTAMINANT_MIN_PCT]
    best = 0
    for start in peaks:
        n, cur = 1, start
        while np.any(np.abs(peaks - (cur + PEG_UNIT)) <= CONTAMINANT_TOL_DA):
            cur += PEG_UNIT
            n += 1
        best = max(best, n)
    return best


def validation_texts(formula, confirmatory) -> tuple[str, str]:
    s = formula["summary"]
    used = []
    for row in confirmatory:
        for p in (row["ppm"] if isinstance(row["ppm"], list) else []):
            try:
                used.append(abs(float(p)))
            except ValueError:
                pass
    ambiguous = [r for r in formula["rows"] if r.get("second_formula")]
    near = [n for n in formula["sulfur_near_miss"] if n.get("triggered")]
    s34 = formula["s34_check"]
    metals = [m for m, (_, hi) in formula["element_limits"].items() if m in ("Na", "K") and hi]
    text = (f"Every peak was re-checked against an elemental formula (C, H, N ≤3, O, S ≤2"
            + "".join(f", {m} ≤1" for m in metals)
            + f"; even-electron ion, electron mass applied): {s['n_assigned']} of {s['n_peaks']} fit within ±{formula['tolerance_ppm']:g} ppm "
            f"(largest |error| {s['max_abs_ppm_assigned']:.1f} ppm"
            + (f"; ions used as evidence above: ≤{max(used):.1f} ppm" if used else "") + "). "
            + (f"{s['n_isotope_peaks']} peak(s) are ¹³C isotope peaks of a stronger ion and are not fragments. "
               if s["n_isotope_peaks"] else "")
            + (f"No plausible formula: {', '.join(f'{m:.4f}' for m in s['no_formula'])} — not used as evidence. "
               if s["no_formula"] else "")
            + (f"{len(ambiguous)} ion(s) have a second formula within 5 ppm (see formula_table.tsv) and are named "
               "by both where cited. " if ambiguous else "")
            + ("Sulfur near-miss check (§2a): " + ("; ".join(
                f"{n['ion']} {n['mz']:.4f}: CHNO {n['chno_formula']} off {n['chno_error_da']:+.4f} Da "
                f"({n['chno_error_ppm']:+.1f} ppm)" + (f" → {n['best']['formula']} fits" if n.get("best") else "")
                for n in near) if near else "not triggered on the precursor or the main S-bearing ions") + ". ")
            + f"Shared CHNO offset: {formula['systematic_offset']['location']}. "
            + f"³⁴S A+2 on the precursor: {s34['state']}"
            + (f" (observed {s34['observed_ratio']}, expected {s34['expected_ratio']})" if s34.get("observed_ratio") is not None
               else (f" — {s34['reason']}" if s34.get("reason") else "")) + ".")
    even = s["even_mass_ions"]
    viol = s["nitrogen_rule_violations"]
    assigned = [r for r in formula["rows"] if "formula" in r and "13C_isotope" not in r["flags"]]
    even_n = [r for r in assigned if r["nominal_parity"] == "even"]
    odd_n = [r for r in assigned if r["nominal_parity"] == "odd" and r["has_N"]]
    parity = (f"Odd/even parity check (conjugate_fragments.md): {len(even)} even-mass fragment(s) "
              f"({', '.join(f'{m:.4f}' for m in even) or 'none'}) — "
              + ("each carries an odd number of N in its best formula" if all(r["formula"] and r["has_N"] for r in even_n)
                 else "not all carry N in their best formula; check them")
              + f". {len(odd_n)} odd-mass ion(s) carry an even number of N (e.g. two nitrogens). "
              + ("The nitrogen rule holds for every assigned ion." if not viol
                 else f"Nitrogen-rule violations: {', '.join(f'{m:.4f}' for m in viol)}."))
    return text, parity


def tree_stall(prepass, formula, cache) -> dict | None:
    matched = [m for m in prepass["classification"]["matched"] if not m["is_leaf"]]
    if not matched:
        return None
    m = matched[0]
    spec = cache.target
    rel = 100 * spec.intensity / spec.intensity.max()
    bullets = []
    for child in m["unresolved_children"]:
        result = prepass["isomer_queries"]["results"].get(child)
        if not result:
            continue
        for c in result["conditions"]:
            if c["passed"] or c["target_mz"] is None:
                continue
            target = c["target_mz"]
            line = f"<strong>{child}</strong>: {c['clause'].split(':')[0]} resolves to <strong>{target:.4f}</strong> — {c['reason']}."
            if "X" in c["clause"].split(":")[0] and c["kind"] not in ("MS2PREC", "X"):
                line += f" (X = precursor {prepass['input']['precursor_mz']:.4f} as acquired, {prepass['ion_form'].get('best', {}) and prepass['ion_form']['best']['adduct'] or 'adduct assumed'}.)"
            dehyd = target - H2O
            idx = np.nonzero(np.abs(spec.mz - dehyd) <= 0.01)[0]
            if idx.size:
                j = idx[int(np.argmax(spec.intensity[idx]))]
                fr = _formula_row_for(formula, float(spec.mz[j]))
                line += (f" Target − H2O ({dehyd:.4f}) <strong>is present</strong>: {spec.mz[j]:.4f} at "
                         f"{rel[j]:.2f}% of base"
                         + (f" ({fr['formula']}, {fr['ppm']:+.1f} ppm" if fr and "formula" in fr else "")
                         + (f"; or {fr['second_formula']}, {fr['second_ppm']:+.1f} ppm" if fr and fr.get("second_formula") else "")
                         + (")" if fr and "formula" in fr else "")
                         + " — a dehydrated cargo ion would sit exactly here.")
            else:
                line += f" Target − H2O ({dehyd:.4f}) is also absent."
            bullets.append(line)
    return {"terminal_bin": m["terminal"],
            "intro": (f"The pre-pass reached <strong>{m['terminal']}</strong> (not a leaf): "
                      + ", ".join(m["unresolved_children"]) + " did not match. The unmet conditions:"),
            "bullets": bullets,
            "conclusion": TODO + " say whether the stall is mechanical (e.g. a modified cargo shifting the "
                                 "MS2PREC-relative target) or real, what tier the position call can keep, and "
                                 "what acquisition would let the tree run end to end."}


def host_prior(filename: str) -> dict:
    low = filename.lower()
    tokens = re.split(r"[_\-. ]+", low)
    host = next(((k, v) for k, v in HOSTS if any(k in t for t in tokens)), None)
    sample = next(((k, v) for k, v in SAMPLES if any(k in t for t in tokens)), None)
    if host is None and sample is None:
        return {"part": "Host prior", "finding": "None available — no host or sample type recognisable in the file "
                                                 "name, and none is recorded in the mzML. No prior was applied.",
                "source": "file name"}
    finding = (f"{host[1].capitalize()} (file name contains ‘{host[0]}’)" if host else "Host not named")
    if sample:
        finding += f"; sample: {sample[1]} (‘{sample[0]}’)"
    finding += ". Taken from the file name only — not recorded in the mzML. A prior, not evidence."
    return {"part": "Host prior", "finding": finding, "source": "file name"}


# --------------------------------------------------------------------------- assemble

def build(prepass: dict, formula: dict, cache, image_src: str, caption: str, skill_name: str = SKILL_NAME,
          mobile_phase_ammonium: str = "unknown") -> dict:
    notes = list(f"pre-pass unresolved: {u}" for u in prepass["unresolved"])
    published = _published_descriptions()
    summary = adduct_context.summarize_cache(cache, mobile_phase_ammonium)
    amm_row = summary["ammonium_row"]
    if amm_row["table"] == "unresolved":
        notes.append(f"Ammonium: {amm_row['row']['title']} {amm_row['row']['text']} → Section 6.")
    confirm = confirmatory_rows(prepass, cache, formula, published, notes)
    if amm_row["table"] == "confirmatory":
        confirm.append({"id": f"C{len(confirm) + 1}", **amm_row["row"]})
    exclude = exclusionary_rows(prepass, cache, formula, published, amm_row, notes)
    validation, parity = validation_texts(formula, confirm)
    dust = prepass["dust_region"]
    if dust.get("nitrogen_sulfur_ions"):
        notes.append("Cargo-like ions to identify in Step 3 (with formula_table.tsv): "
                     + ", ".join(f"{i['mz']:.4f} ({i['formula']})" for i in dust["nitrogen_sulfur_ions"]))
    cargo_outliers = [a for a in dust.get("outlier_actions") or [] if a["action"] == "candidate_cargo_ion"]
    if cargo_outliers:
        notes.append("Candidate cargo ions (mass-defect outliers kept because the precursor reads as a conjugate), "
                     "to test in Step 3: " + ", ".join(f"{a['mz']:.4f}" for a in cargo_outliers))
    pclass = dust.get("precursor_class") or {}
    residuals = pclass.get("residual_candidates") or []
    if residuals:
        notes.append(
            f"Precursor class {pclass['status']}: precursor − core leaves a residual in no row of "
            "references/bile_acid_deltas.tsv — "
            + "; ".join(f"{c['core']} + {c['residual_da']} Da ({', '.join(f['formula'] for f in c['formulas'][:2])})"
                        for c in residuals[:4])
            + ". Reason beyond the table in Step 3 (other amino acids/peptides, amines, sugars, acyl/ester, "
              "multi-unit cargos, adducts/in-source losses; delta_lookup.py <mass>); name an identity only "
              "with ≥ 2 independent ions, else report the formula, tentative.")
    if pclass.get("isobaric_with_free_acid"):
        notes.append("A C/H/O cargo reading (acyl, hexose, glucuronide) fits the precursor: the same composition "
                     "is a free acid (free_acid_reading in prepass.json). Settle it with the core pair / Step 0 "
                     "ladder and cargo ions, not by default"
                     + (f"; the core hint favours the {pclass['preferred']} reading." if pclass.get("preferred")
                        else "."))
    info = prepass["input"]
    ce = info["collision_energy"]
    stall = tree_stall(prepass, formula, cache)
    meta = cache.meta
    engine = "engine cross-checked" if "engine_comparison" in prepass else "pure evaluator"
    ctx = {
        "source_file": meta["source_file"], "scan_number": meta["scan"], "skill_name": skill_name,
        "annotation_started_at": meta.get("started_at"),
        "precursor_rows": precursor_rows(prepass, cache, formula),
        "spectrum_image_src": image_src, "spectrum_caption": caption,
        "annotation_statement_prefix": TODO + " shorthand, e.g. C24oic(OH)3-<cargo>",
        "annotation_statement_desc": TODO + " one-line description",
        "annotation_statement_name": TODO + " name, or the most specific defensible class",
        "annotation_statement_suffix": TODO + " qualifier (isomers / epimers still possible)",
        "aspect_rows": TODO + " one {aspect, call, tier} per aspect; the bile-acid (core) row and the overall "
                              f"tier may not exceed max_tier '{prepass['bile_acid_verdict']['max_tier']}' (verdict "
                              f"{prepass['bile_acid_verdict']['label']})"
                              + ("; relaxed-gate pass: that cap is the core call's only — the hydroxyl-count, "
                                 "cargo, carbon-number and position rows are still filled, each graded on its "
                                 "own evidence, and the analysis continues through Section 10"
                                 if prepass["bile_acid_verdict"].get("cap_scope") == "core_call" else ""),
        "skeleton_note": TODO + " skeleton family from core_structure_reference.md, or delete this key",
        "confirmatory_evidence_rows": confirm,
        "exclusionary_evidence_rows": exclude,
        "cargo_evidence_groups": TODO + " Step 3 groups (A1…); a free bile acid gets [] ",
        "validation_pass_text": validation, "parity_check_text": parity,
        "unresolved_aspects": TODO + " every item in _agent_notes marked 'pre-pass unresolved', plus your own",
        "species_context_text": TODO + " one or two sentences: prior, not evidence",
        "species_context_rows": [host_prior(meta["source_file"]),
                                 {"part": "Expected producer", "finding": TODO + " (source_and_diet_context.md §3)", "source": ""},
                                 {"part": "Plausible route", "finding": TODO + " diet-derived plausible / diet checked, no match / diet not provided", "source": "source_and_diet_context.md §3"}],
        "species_context_followups": TODO + " list of follow-ups that would test the route, or []",
        **chromatography_section(meta, summary),
        "decision_tree": TODO + " root → branches (core identity & conjugate / hydroxylation position / "
                                "alternatives ruled out) → leaves citing C/X/A ids",
        "decision_tree_verdict": TODO + " {label, tier, detail}; tier = the Section 3 overall tier"
                                        + (" (≤ tentative: the relaxed-gate pass caps the core call and overall "
                                           "tier; the branches below it are graded on their own evidence)"
                                           if prepass["bile_acid_verdict"].get("cap_scope") == "core_call" else ""),
        "final_structures": TODO + " Section 10 (SKILL.md Step 11), required: one {name, smiles, tier, differs_by} "
                                   "per structure still in play, or one partial structure (unplaced, tentative_parts, "
                                   "not_resolved, assumed) when no compound can be named; [] only when there is no "
                                   "bile-acid structure to draw, with final_structures_reason saying why",
        "footer_text": (f"Generated by the {skill_name} skill (deterministic MassQL pre-pass, {engine}) plus "
                        f"literature-grounded reasoning in the referenced skill files. Source: {meta['source_file']}, "
                        f"scan {meta['scan']}."),
        "_next_ids": {"C": len(confirm) + 1, "X": len(exclude) + 1, "A": 1},
        "_agent_notes": notes,
    }
    if ce is not None and ce < LOW_COLLISION_ENERGY:
        ctx["collision_energy_note"] = (
            f"Collision energy {ce:g} is below the NCE ~44–45 at which the dust-region rules were characterised. "
            "The dust region was still evaluated; expect fewer and weaker dust ions and some ratio shift. Lower "
            "energy alone does not lower a tier (stereochemistry_and_caveats.md §4).")
    if stall:
        ctx["tree_stall_section"] = stall
    network = network_check.context_block(prepass, TODO)
    if network:
        ctx.update(network)
        block = network["network_analogs"]
        if block["computed"]:
            notes.append(
                f"Network analogs N1–N{block['n_total']} (Section 11) come from {block['graphml']}; the numbers are "
                "locked. Every statement about a neighbour, edge or Δ cites an N id; before proposing a "
                "modification that implies a mass shift, run delta_lookup.py --hypothesis <name|formula|mass> "
                "--prepass prepass.json and cite the result; a miss goes to Section 6. Fill network_analogs.reading. "
                "Tree nodes may cite N ids only with verdict 'neutral'.")
        else:
            notes.append(f"Network: {block['reason']} → Section 6; make no network statement.")
    return ctx


def chromatography_section(meta: dict, summary: dict) -> dict:
    """Section 8. An input without MS1 (MGF entry, peak list) gets one row saying so -- never an
    empty table and never invented traces."""
    note = "Supporting orientation only: retention time alone identifies nothing (stereochemistry_and_caveats.md). "
    xic = meta["xic"]
    if xic.get("available", True) and xic["traces"]:
        return {
            "chromatography_intro": f"Extracted-ion chromatograms (±{xic['tolerance_ppm']:g} ppm) over the whole "
                                    f"{meta['run']['length_min']:.1f}-min run, for M = {meta['xic_basis']['neutral_mass']:.5f} "
                                    f"({meta['xic_basis']['adduct']}, {meta['xic_basis']['source']}):",
            "chromatography_rows": summary["chromatography_rows"],
            "chromatography_note": note + (
                f"{len(meta['same_precursor_ms2'])} other MS2 scan(s) were acquired on this precursor in the run."
                if meta["same_precursor_ms2"] else "No other MS2 was acquired on this precursor in the run."),
        }
    label = input_label(meta)
    rt = meta["target"].get("rt_seconds")
    same = meta.get("same_precursor_ms2", [])
    return {
        "chromatography_intro": (f"No chromatographic data: {xic.get('reason') or 'no MS1 scans in this input'}. "
                                 "Supply the mzML and scan number for Section 8."),
        "chromatography_rows": [{"trace": "—", "peaks": f"not available for {'an' if label[0] in 'aeiouAEIOUM' else 'a'} {label}"
                                 + (f" (the spectrum's retention time is {rt / 60.0:.2f} min)" if rt is not None else "")}],
        "chromatography_note": note + (
            "" if meta.get("input") == "peaks" else
            f"{len(same)} other MS2 entr{'y' if len(same) == 1 else 'ies'} in this file share the precursor."
            if same else "No other MS2 entry in this file shares the precursor."),
    }


def find_todos(obj, path="") -> list:
    """Paths of every string still containing 'TODO:' (keys starting '_' are skipped)."""
    out = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            if not str(k).startswith("_"):
                out += find_todos(v, f"{path}.{k}" if path else str(k))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            out += find_todos(v, f"{path}[{i}]")
    elif isinstance(obj, str) and TODO in obj:
        out.append(path)
    return out


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--prepass", required=True, help="JSON from annotate_spectrum.py --json-out")
    parser.add_argument("--formula", required=True, help="formula_table.json")
    parser.add_argument("--context", required=True, help="context_<scan>.json from extract_context.py")
    parser.add_argument("--spectrum", help="the Section 2 PNG (default: spectrum_<scan>.png next to --out)")
    parser.add_argument("--out", required=True, help="ctx_prefill.json")
    parser.add_argument("--skill-name", default=SKILL_NAME)
    parser.add_argument("--mobile-phase-ammonium", choices=["yes", "no", "unknown"], default="unknown")
    args = parser.parse_args(argv)

    with open(args.prepass, encoding="utf-8") as h:
        prepass = json.load(h)
    with open(args.formula, encoding="utf-8") as h:
        formula = json.load(h)
    cache = context_cache.ContextCache(args.context)
    out_dir = os.path.dirname(os.path.abspath(args.out))
    png = args.spectrum or os.path.join(out_dir, f"spectrum_{cache.meta['scan']}.png")
    sidecar = os.path.splitext(png)[0] + ".json"
    if os.path.exists(sidecar):
        with open(sidecar, encoding="utf-8") as h:
            caption = json.load(h)["caption"]
    else:
        import plot_spectrum

        roles = mechanical_roles(prepass)
        spec = cache.target
        pair = plot_spectrum.load_core_pair(args.prepass)
        caption = plot_spectrum.caption_text(
            cache.meta, plot_spectrum.default_zoom(spec.mz, plot_spectrum.assign_roles(spec.mz, roles), pair))
    image_src = os.path.relpath(png, out_dir)
    ctx = build(prepass, formula, cache, image_src, caption, args.skill_name, args.mobile_phase_ammonium)
    with open(args.out, "w", encoding="utf-8") as h:
        json.dump(ctx, h, indent=1, ensure_ascii=False)
    todos = find_todos(ctx)
    print(f"wrote {args.out}: {len(ctx['confirmatory_evidence_rows'])} confirmatory (C1–C{len(ctx['confirmatory_evidence_rows'])}), "
          f"{len(ctx['exclusionary_evidence_rows'])} exclusionary rows; next ids {ctx['_next_ids']}; "
          f"{len(todos)} TODO field(s) left for you: {', '.join(todos)}")
    print(f"{len(ctx['_agent_notes'])} note(s) in _agent_notes to place in the report.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
