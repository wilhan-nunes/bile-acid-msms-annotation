#!/usr/bin/env python3
"""Tests for references/nash_dunn_2024_mass_differences.tsv ([NashDunn2024]).

Checks the bundled TSV, so the SI workbook is not needed. Rebuild the TSV with
scripts/build_mass_diff_table.py after any change to the filter. Run with pytest or directly:
`python3 tests/test_mass_diff_table.py`.
"""

from __future__ import annotations

import csv
import os
import sys

SCRIPTS = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, SCRIPTS)

import build_mass_diff_table as b

TSV = os.path.join(os.path.dirname(SCRIPTS), "references", "nash_dunn_2024_mass_differences.tsv")
ROWS = list(csv.DictReader(open(TSV), delimiter="\t"))
KEPT = [r for r in ROWS if r["keep"] == "1"]


def _near(mass: float, tol: float = 0.0005) -> list[dict]:
    return [r for r in KEPT if r["delta_theo"] and abs(float(r["delta_theo"]) - mass) <= tol]


def test_every_si3_row_is_written_and_the_filter_count_is_stable():
    assert len(ROWS) == 271
    assert len(KEPT) == 150
    assert sum(r["annotation_class"] == "Not annotated" for r in ROWS) == 62


def test_kept_rows_are_annotated_singly_charged_and_not_13c_offsets():
    for r in KEPT:
        assert r["annotation_class"] != "Not annotated"
        assert r["charge"] == "1"
        assert not b.OFFSET_RE.search(r["annotation"])


def test_formula_rows_match_their_recomputed_mass():
    for r in ROWS:
        if r["theo_source"] == "formula":
            calc = b._formula_mass(r["formula"]) / int(r["charge"])
            assert abs(calc - float(r["delta_theo"])) < 1e-4, r["rank"]


def test_formula_rows_sit_close_to_the_experimental_difference():
    for r in ROWS:
        if r["theo_source"] == "formula":
            assert abs(float(r["delta_theo"]) - float(r["delta_exp"])) <= 0.001, r["rank"]


def test_si_typos_are_recomputed():
    by_exp = {r["delta_exp"]: r for r in ROWS}
    assert by_exp["72.0575"]["delta_theo"] == "72.0575"     # C4H8O, SI prints 72.0211
    assert by_exp["39.0109"]["delta_theo"] == "39.0109"     # C2HN, SI prints 30.0109


def test_isotope_labelled_formulas_keep_the_paper_value():
    nacl = next(r for r in ROWS if r["annotation"].startswith("Na35Cl (sodium chloride)"))
    assert nacl["theo_source"] == "paper" and nacl["delta_theo"] == "57.9586"


def test_common_bile_acid_relationships_are_present():
    for mass, use in ((18.0106, "ms2_loss"), (21.9819, "ms1_adduct"), (37.9559, "ms1_adduct"),
                      (17.0265, "ms1_adduct"), (15.9949, "network_delta"), (43.9898, "ms2_loss")):
        assert any(use in r["bile_acid_use"].split(";") for r in _near(mass)), mass


if __name__ == "__main__":
    tests = [(n, f) for n, f in sorted(globals().items()) if n.startswith("test_") and callable(f)]
    failed = 0
    for name, fn in tests:
        try:
            fn(); print(f"PASS  {name}")
        except Exception as exc:  # noqa: BLE001
            failed += 1; print(f"FAIL  {name}: {exc}")
    print(f"\n{len(tests) - failed}/{len(tests)} passed")
    raise SystemExit(1 if failed else 0)
