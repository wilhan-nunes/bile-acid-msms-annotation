#!/usr/bin/env python3
"""Screen a whole mzML for bile-acid MS2 spectra and annotate the hits.

Two passes, deliberately:

1. **Screen** every MS2 with the core-class queries from
   `BA track sheet - PostMN MassQL table.tsv`, run through the **real massql
   engine**. This is the broad "is this a bile acid at all" filter and the
   engine's batch path is the right tool for it.
2. **Annotate** only the surviving scans with the full isomer catalog, the
   classification tree, and MS1 ion-form assignment.

    python batch_screen.py --mzml run.mzML --out results.tsv
    python batch_screen.py --mzml run.mzML --rt-min 300 --rt-max 900
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import annotate_spectrum
import ms1_context
import msql_backend
import msql_eval
import query_catalog
import spectrum_io
import tree_classifier

COLUMNS = [
    "scan",
    "rt_seconds",
    "rt_minutes",
    "precursor_mz",
    "charge",
    "adduct",
    "neutral_mass",
    "ion_form_confidence",
    "core_class_hits",
    "passed_queries",
    "tree_path",
    "putative_isomer",
    "chimeric",
    "n_coeluting_same_precursor",
    "flags",
]


def screen(mzml_path: str, rt_min: float | None = None, rt_max: float | None = None,
           engine: str = "massql", keep_mgf: str | None = None,
           rt_window: float = 10.0) -> list[dict]:
    """Screen then annotate. Returns one row dict per surviving scan."""
    all_spectra = list(spectrum_io.iter_mzml(mzml_path))
    ms1_spectra = [s for s in all_spectra if s.ms_level == 1]
    ms2_spectra = [s for s in all_spectra if s.ms_level == 2]

    def in_window(spectrum) -> bool:
        if spectrum.rt_seconds is None:
            return True
        if rt_min is not None and spectrum.rt_seconds < rt_min:
            return False
        if rt_max is not None and spectrum.rt_seconds > rt_max:
            return False
        return True

    candidates = [s for s in ms2_spectra if in_window(s)]
    if not candidates:
        return []

    core_queries = query_catalog.load_core_screen_queries()

    # --- Pass 1: core-class screen -------------------------------------
    if engine == "massql":
        engine_results = msql_backend.run_massql_on_spectra(
            core_queries, candidates, keep_mgf=keep_mgf
        )
        hits_by_scan: dict[int, list[str]] = {}
        for name, scans in engine_results.items():
            for scan in scans:
                hits_by_scan.setdefault(scan, []).append(name)
    else:
        hits_by_scan = {}
        for spectrum in candidates:
            hits = msql_eval.passed_query_names(
                msql_eval.evaluate_catalog(core_queries, spectrum)
            )
            if hits:
                hits_by_scan[spectrum.scan] = hits

    survivors = [s for s in candidates if s.scan in hits_by_scan]

    # --- Pass 2: full annotation on survivors ---------------------------
    isomer_queries = query_catalog.load_isomer_queries()
    tree = query_catalog.load_tree()

    rows = []
    for spectrum in survivors:
        isomer_results = msql_eval.evaluate_catalog(isomer_queries, spectrum)
        passed = msql_eval.passed_query_names(isomer_results)
        classification = tree_classifier.check_classification_paths(passed, tree)
        ion_form = ms1_context.assess_ion_form(spectrum, ms1_spectra)
        coelution = ms1_context.coeluting_ms2(ms2_spectra, spectrum, rt_window)

        core_hits = sorted(hits_by_scan[spectrum.scan])
        flags = []
        if classification.chimeric:
            flags.append("chimeric")
        if len(core_hits) > 1:
            flags.append("multiple_core_classes")
        if ion_form.best is None:
            flags.append("ion_form_unresolved")
        if not classification.matched:
            flags.append("no_tree_path")
        elif classification.matched and "|" in classification.matched[0].terminal:
            flags.append("ambiguity_bin")

        best_path = classification.matched[0].path if classification.matched else []

        rows.append({
            "scan": spectrum.scan,
            "rt_seconds": None if spectrum.rt_seconds is None else round(spectrum.rt_seconds, 3),
            "rt_minutes": None if spectrum.rt_seconds is None else round(spectrum.rt_seconds / 60, 4),
            "precursor_mz": spectrum.precursor_mz,
            "charge": ion_form.inferred_charge,
            "adduct": ion_form.best.adduct if ion_form.best else "",
            "neutral_mass": round(ion_form.best.neutral_mass, 5) if ion_form.best else "",
            "ion_form_confidence": ion_form.confidence,
            "core_class_hits": ";".join(core_hits),
            "passed_queries": ";".join(passed),
            "tree_path": " > ".join(best_path),
            "putative_isomer": classification.call or "",
            "chimeric": classification.chimeric,
            "n_coeluting_same_precursor": len(coelution.get("same_precursor", [])),
            "flags": ";".join(flags),
        })

    rows.sort(key=lambda r: (r["scan"] is None, r["scan"]))
    return rows


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Screen an mzML for bile-acid MS2 spectra and annotate the hits.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("--mzml", required=True)
    parser.add_argument("--rt-min", type=float, help="lower retention-time bound, seconds")
    parser.add_argument("--rt-max", type=float, help="upper retention-time bound, seconds")
    parser.add_argument("--engine", choices=["massql", "pure"], default="massql",
                        help="engine for the core-class screen (default: massql, the reference)")
    parser.add_argument("--rt-window", type=float, default=10.0,
                        help="co-elution window in seconds (default: 10)")
    parser.add_argument("--keep-mgf", help="keep the intermediate MGF at this path")
    parser.add_argument("--out", help="write results TSV here (default: stdout)")
    parser.add_argument("--json-dir", help="also write a full per-scan JSON report into this directory")
    return parser


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)

    rows = screen(
        args.mzml,
        rt_min=args.rt_min,
        rt_max=args.rt_max,
        engine=args.engine,
        keep_mgf=args.keep_mgf,
        rt_window=args.rt_window,
    )

    handle = open(args.out, "w", encoding="utf-8", newline="") if args.out else sys.stdout
    try:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    finally:
        if args.out:
            handle.close()

    if args.json_dir and rows:
        os.makedirs(args.json_dir, exist_ok=True)
        all_spectra = list(spectrum_io.iter_mzml(args.mzml))
        ms1_spectra = [s for s in all_spectra if s.ms_level == 1]
        ms2_spectra = [s for s in all_spectra if s.ms_level == 2]
        wanted = {row["scan"] for row in rows}
        for spectrum in ms2_spectra:
            if spectrum.scan not in wanted:
                continue
            report = annotate_spectrum.annotate(spectrum, ms1_spectra, ms2_spectra, args.rt_window)
            with open(os.path.join(args.json_dir, f"scan_{spectrum.scan}.json"),
                      "w", encoding="utf-8") as out:
                json.dump(report, out, indent=2)

    print(f"# {len(rows)} scan(s) passed the core-class screen", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
