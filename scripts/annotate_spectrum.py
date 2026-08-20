#!/usr/bin/env python3
"""Deterministic bile-acid annotation for a single MS2 spectrum.

Runs the core-class screening queries and the isomer catalog against one
spectrum, walks the classification tree, and -- when the input is an mzML --
assigns the ion form from the MS1 scan at the same retention time.

    python annotate_spectrum.py --mzml run.mzML --scan 1234
    python annotate_spectrum.py --mgf specs.mgf --scan 12
    python annotate_spectrum.py --peaks spectrum.tsv --precursor 391.2843
    python annotate_spectrum.py --mzml run.mzML --scan 1234 --engine both

This covers only the deterministic part of annotation: hydroxylation count,
core class, and the isomer bin the published rules reach. Conjugate/cargo
identification, stereochemistry, and the final structural description remain
literature reasoning in SKILL.md.
"""

from __future__ import annotations

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import ms1_context
import msql_eval
import query_catalog
import spectrum_io
import tree_classifier


def annotate(spectrum, ms1_spectra=None, ms2_spectra=None,
             rt_window_seconds: float = 10.0) -> dict:
    """Run the full deterministic pipeline on one spectrum."""
    core_queries = query_catalog.load_core_screen_queries()
    isomer_queries = query_catalog.load_isomer_queries()
    tree = query_catalog.load_tree()

    core_results = msql_eval.evaluate_catalog(core_queries, spectrum)
    isomer_results = msql_eval.evaluate_catalog(isomer_queries, spectrum)

    core_hits = msql_eval.passed_query_names(core_results)
    isomer_hits = msql_eval.passed_query_names(isomer_results)

    classification = tree_classifier.check_classification_paths(isomer_hits, tree)

    if ms1_spectra:
        ion_form = ms1_context.assess_ion_form(spectrum, ms1_spectra)
    else:
        ion_form = ms1_context.IonFormAssessment(
            available=False,
            reason=(
                "no MS1 data in this input -- supply an mzML with --scan to have the "
                "ion form determined rather than assumed"
            ),
            precursor_mz=spectrum.precursor_mz,
        )

    coelution = (
        ms1_context.coeluting_ms2(ms2_spectra, spectrum, rt_window_seconds)
        if ms2_spectra else
        {"available": False, "reason": "no other MS2 scans in this input",
         "same_precursor": [], "other_precursors": []}
    )

    report = {
        "input": spectrum.summary(),
        "ion_form": ion_form.to_dict(),
        "coeluting_ms2": coelution,
        "core_class_screen": {
            "hits": core_hits,
            "results": {name: r.to_dict() for name, r in core_results.items()},
        },
        "isomer_queries": {
            "hits": isomer_hits,
            "results": {name: r.to_dict() for name, r in isomer_results.items()},
        },
        "classification": classification.to_dict(),
        "unresolved": _unresolved(spectrum, core_hits, classification, ion_form),
    }
    return report


def _unresolved(spectrum, core_hits, classification, ion_form) -> list[str]:
    """Everything this deterministic pass could NOT establish, stated plainly."""
    notes: list[str] = []

    if not core_hits:
        notes.append(
            "No core-class screening query matched -- this spectrum shows no "
            "recognized bile-acid core ion pair. Do not annotate it as a bile acid "
            "on the strength of the isomer queries alone."
        )
    elif len(core_hits) > 1:
        notes.append(
            "More than one core class matched (" + ", ".join(core_hits) +
            "); the core carbon count / hydroxylation count is ambiguous."
        )

    if not classification.matched:
        notes.append("No classification-tree path was satisfied; no isomer bin can be assigned.")
    else:
        for match in classification.matched:
            if not match.is_leaf:
                notes.append(
                    f"{match.category}: narrowed only to '{match.terminal}'. "
                    "Further discrimination would need "
                    + ", ".join(match.unresolved_children) + ", none of which matched."
                )
            if "|" in match.terminal:
                notes.append(
                    f"'{match.terminal}' is an ambiguity bin covering "
                    + " and ".join(match.terminal.split("|"))
                    + " -- these are not distinguished by the rules that matched."
                )

    if classification.chimeric:
        notes.append(
            "Paths in more than one hydroxylation category were satisfied ("
            + ", ".join(m.category for m in classification.matched)
            + "), which usually indicates a chimeric or co-isolated spectrum."
        )

    if not ion_form.available:
        notes.append("Ion form (adduct/charge): " + (ion_form.reason or "not determined") + ".")
    elif ion_form.best is None:
        notes.append("Ion form (adduct/charge): " + (ion_form.reason or "not resolvable from MS1") + ".")
    elif ion_form.inferred_charge is None:
        notes.append("Charge could not be read from the isotope envelope.")

    if spectrum.precursor_mz is None:
        notes.append(
            "No precursor m/z: every stage2 query (which needs MS2PREC) automatically fails, "
            "so the classification cannot progress past stage1."
        )

    if spectrum.collision_energy is None:
        notes.append(
            "Collision energy unknown -- the dust-region intensity ratios are "
            "collision-energy dependent, so ratio-based isomer calls carry extra uncertainty."
        )

    return notes


# --------------------------------------------------------------------------
# Rendering
# --------------------------------------------------------------------------

def _esc(text: str) -> str:
    """Escape pipes — many query names are pipe-joined ambiguity bins, which
    would otherwise split a Markdown table cell."""
    return str(text).replace("|", "\\|")


def render_markdown(report: dict) -> str:
    lines: list[str] = []
    info = report["input"]

    lines.append("# Deterministic bile-acid MassQL pre-pass\n")
    lines.append("## Input\n")
    lines.append(f"- Source: `{info['source']}`")
    lines.append(f"- Scan: {info['scan']}  |  MS level: {info['ms_level']}  |  peaks: {info['n_peaks']}")
    lines.append(f"- Precursor m/z: {info['precursor_mz']}")
    rt = info["rt_minutes"]
    lines.append(f"- Retention time: {rt} min" if rt is not None else "- Retention time: not available")
    lines.append(f"- Polarity: {info['polarity'] or 'not stated'}  |  "
                 f"collision energy: {info['collision_energy'] if info['collision_energy'] is not None else 'not stated'}")

    ion = report["ion_form"]
    lines.append("\n## Ion form\n")
    if not ion["available"]:
        lines.append(f"Not determined — {ion['reason']}")
    else:
        lines.append(f"- MS1 scan used: {ion['ms1_scan']} (Δt {ion['rt_delta_seconds']} s)")
        lines.append(f"- Charge: {ion['inferred_charge'] or 'undetermined'} ({ion['charge_source']})")
        lines.append(f"- Confidence: **{ion['confidence']}**")
        if ion["best"]:
            best = ion["best"]
            lines.append(f"- Assignment: **{best['adduct']}** → neutral monoisotopic mass "
                         f"**{best['neutral_mass']}**")
            if best["corroborating_ions"]:
                lines.append("- Corroborating ions in the same MS1 scan:")
                for hit in best["corroborating_ions"]:
                    lines.append(f"  - {hit['adduct']} expected {hit['expected_mz']}, "
                                 f"observed {hit['observed_mz']}")
        else:
            lines.append(f"- Assignment: none — {ion.get('reason', 'not resolvable')}")
            if ion["candidates"]:
                lines.append("- Candidates considered:")
                for cand in ion["candidates"][:6]:
                    lines.append(f"  - {cand['adduct']} → M = {cand['neutral_mass']} "
                                 f"({int(cand['score'])} corroborating ion(s))")

    co = report["coeluting_ms2"]
    lines.append("\n## Co-eluting MS2\n")
    if not co["available"]:
        lines.append(co.get("reason", "not available"))
    else:
        lines.append(f"Within ±{co['rt_window_seconds']} s: "
                     f"{len(co['same_precursor'])} scan(s) on the same precursor, "
                     f"{len(co['other_precursors'])} on other precursors.")
        for entry in co["same_precursor"][:10]:
            lines.append(f"- scan {entry['scan']} @ {entry['rt_seconds']} s, "
                         f"CE {entry['collision_energy']}")

    lines.append("\n## Core-class screen\n")
    core_hits = report["core_class_screen"]["hits"]
    lines.append(", ".join(core_hits) if core_hits else "No core-class query matched.")

    lines.append("\n## Classification\n")
    classification = report["classification"]
    if not classification["matched"]:
        lines.append("No tree path satisfied — no isomer bin assigned.")
    else:
        for match in classification["matched"]:
            lines.append(f"- **{match['category']}** → `{' → '.join(match['path'][1:])}`")
            lines.append(f"  - terminal bin: **{match['terminal']}** "
                         f"({'leaf' if match['is_leaf'] else 'not a leaf'})")
    if classification["call"]:
        lines.append(f"\n**Putative isomer bin: {classification['call']}**")

    lines.append("\n## Evidence — queries that passed\n")
    lines.append("| Query | Ion (target → observed) | Δppm | Intensity (% base) | Ratio test |")
    lines.append("|---|---|---|---|---|")
    for name in report["isomer_queries"]["hits"]:
        result = report["isomer_queries"]["results"][name]
        for condition in result["conditions"]:
            if condition["target_mz"] is None:
                continue
            observed = ", ".join(f"{m:.4f}" for m in condition["matched_mz"]) or "—"
            ppm = f"{condition['mass_error_ppm']:.1f}" if condition["mass_error_ppm"] is not None else "—"
            pct = (f"{condition['matched_intensity_percent']:.2f}"
                   if condition["matched_intensity_percent"] is not None else "—")
            match_info = condition["intensity_match"]
            if match_info:
                ratio = match_info["observed_ratio_to_reference"]
                ratio_text = (f"obs {ratio:.3f}× vs required {match_info['required_ratio']:g}× "
                              f"±{match_info['tolerance_percent']:g}%") if ratio is not None else "—"
            elif condition["kind"] == "MS2PREC":
                ratio_text = "precursor bound"
            elif (condition["reason"] or "").startswith("reference ion"):
                ratio_text = f"reference ion ({condition['reason'].split('; ', 1)[-1]})"
            else:
                ratio_text = "presence only"
            lines.append(f"| {_esc(name)} | {condition['target_mz']:.4f} → {observed} | "
                         f"{ppm} | {pct} | {ratio_text} |")

    lines.append("\n## Unresolved\n")
    for note in report["unresolved"]:
        lines.append(f"- {note}")
    if not report["unresolved"]:
        lines.append("- (nothing flagged)")

    if "engine_comparison" in report:
        comparison = report["engine_comparison"]
        lines.append("\n## Engine cross-check\n")
        if comparison["agree"]:
            lines.append("Pure-Python evaluator and the `massql` engine agree on every query.")
        else:
            lines.append("**Disagreement between engines — treat these calls as unverified:**")
            for item in comparison["disagreements"]:
                lines.append(f"- scan {item['scan']}: pure-only {item['pure_only']}, "
                             f"massql-only {item['massql_only']}")

    return "\n".join(lines) + "\n"


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Deterministic bile-acid MassQL annotation for a single spectrum.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--mzml", help="mzML file (requires --scan; enables MS1 ion-form assignment)")
    source.add_argument("--mgf", help="MGF file (requires --scan)")
    source.add_argument("--peaks", help="TSV/CSV/whitespace peak list, or a literal peak list string")

    parser.add_argument("--scan", type=int, help="scan number within --mzml/--mgf")
    parser.add_argument("--precursor", type=float, help="precursor m/z (peak-list input only)")
    parser.add_argument("--polarity", choices=["positive", "negative"],
                        help="ion mode (peak-list input only)")
    parser.add_argument("--engine", choices=["pure", "massql", "both"], default="pure",
                        help="pure: transparent evaluator (default). "
                             "both: also run massql and report disagreements.")
    parser.add_argument("--rt-window", type=float, default=10.0,
                        help="retention-time window in seconds for co-eluting MS2 (default: 10)")
    parser.add_argument("--json", dest="json_out", help="write the full JSON report here")
    parser.add_argument("--markdown", action="store_true",
                        help="print the Markdown report instead of JSON")
    return parser


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)

    ms1_spectra = None
    ms2_spectra = None

    if args.mzml:
        if args.scan is None:
            print("--scan is required with --mzml", file=sys.stderr)
            return 2
        all_spectra = list(spectrum_io.iter_mzml(args.mzml))
        ms1_spectra = [s for s in all_spectra if s.ms_level == 1]
        ms2_spectra = [s for s in all_spectra if s.ms_level == 2]
        matches = [s for s in all_spectra if s.scan == args.scan]
        if not matches:
            print(f"scan {args.scan} not found in {args.mzml}", file=sys.stderr)
            return 1
        spectrum = matches[0]
        if spectrum.ms_level != 2:
            print(f"scan {args.scan} is an MS{spectrum.ms_level} scan; an MS2 scan is required",
                  file=sys.stderr)
            return 1

    elif args.mgf:
        if args.scan is None:
            print("--scan is required with --mgf", file=sys.stderr)
            return 2
        ms2_spectra = list(spectrum_io.iter_mgf(args.mgf))
        spectrum = spectrum_io.load_mgf_scan(args.mgf, args.scan)

    else:
        spectrum = spectrum_io.load_peaklist(
            args.peaks, precursor_mz=args.precursor, polarity=args.polarity
        )

    report = annotate(spectrum, ms1_spectra, ms2_spectra, rt_window_seconds=args.rt_window)

    exit_code = 0
    if args.engine in ("massql", "both"):
        import msql_backend

        queries = {
            **query_catalog.load_core_screen_queries(),
            **query_catalog.load_isomer_queries(),
        }
        scan_key = spectrum.scan if spectrum.scan is not None else 1
        pure = {scan_key: set(report["core_class_screen"]["hits"]) | set(report["isomer_queries"]["hits"])}
        comparison = msql_backend.compare_engines(queries, [spectrum], pure)
        report["engine_comparison"] = comparison
        if not comparison["agree"]:
            exit_code = 3

    if args.json_out:
        with open(args.json_out, "w", encoding="utf-8") as handle:
            json.dump(report, handle, indent=2)

    if args.markdown:
        print(render_markdown(report))
    elif not args.json_out:
        print(json.dumps(report, indent=2))

    return exit_code


if __name__ == "__main__":
    raise SystemExit(main())
