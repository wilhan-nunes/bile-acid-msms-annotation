#!/usr/bin/env python3
"""Tests for the sulfur near-miss check (stereochemistry_and_caveats.md §2a).

Expert interview, Oct 5 2026: a plausible CHNO formula that misses by ~0.018-0.020 Da
is the sulfur signature. Run with pytest or directly: `python3 tests/test_sulfur.py`.
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import dust_region as d

M = d._formula_mass


def test_signature_deltas_are_the_computed_values():
    deltas = {row["swap"]: row["delta_da"] for row in d.swap_deltas()}
    assert abs(deltas["S + CH4 <-> O3"] - 0.018627) < 1e-5
    assert abs(deltas["S <-> O2"] + 0.017758) < 1e-5
    assert abs(deltas["S + H2O <-> C3N"] + 0.020438) < 1e-5


def test_chno_candidate_off_by_the_s_o2_delta_triggers_and_finds_sulfur():
    result = d.sulfur_near_miss(M({"C": 5, "H": 6, "S": 1}), {"C": 5, "H": 6, "O": 2})
    assert result["triggered"]
    assert result["best"]["formula"] == "C5H6S" and abs(result["best"]["error_da"]) < 1e-4


def test_s_ch4_o3_swap_is_found():
    truth = {"C": 3, "H": 9, "N": 1, "O": 1, "S": 1}      # plausible S-bearing cargo
    chno = {"C": 2, "H": 5, "N": 1, "O": 4}                # same nominal mass, CHNO only
    assert round(M(truth)) == round(M(chno))
    result = d.sulfur_near_miss(M(truth), chno)
    assert result["triggered"] and result["best"]["swap"] == "S + CH4 <-> O3"


def test_errors_are_reported_in_da_and_ppm_and_ppm_shrinks_with_mass():
    small = d.sulfur_near_miss(M({"C": 5, "H": 6, "S": 1}), {"C": 5, "H": 6, "O": 2})
    big = d.sulfur_near_miss(M({"C": 30, "H": 50, "S": 1, "O": 4}), {"C": 30, "H": 50, "O": 6})
    assert abs(small["chno_error_da"] - big["chno_error_da"]) < 1e-4
    assert abs(small["chno_error_ppm"]) > 3 * abs(big["chno_error_ppm"])


def test_a_good_chno_fit_does_not_trigger():
    formula = {"C": 24, "H": 40, "O": 5}
    result = d.sulfur_near_miss(M(formula) + 0.0008, formula)
    assert not result["triggered"] and result["best"] is None


def test_ion_masses_subtract_the_electron():
    ion = {"C": 2, "H": 8, "N": 1, "O": 3, "S": 1}         # taurine [M+H]+ 126.0219
    result = d.sulfur_near_miss(126.0219, ion, charge_electrons=1)
    assert abs(result["chno_error_da"]) < 0.0005


def test_systematic_offset_puts_the_sulfur_in_the_cargo():
    ions = [
        {"mz": 500.3000, "calc": 500.3000 - 0.0186, "retains_cargo": True},   # precursor
        {"mz": 482.2894, "calc": 482.2894 - 0.0185, "retains_cargo": True},   # -H2O, cargo kept
        {"mz": 337.2526, "calc": 337.2526, "retains_cargo": False},           # core pair
        {"mz": 209.1325, "calc": 209.1324, "retains_cargo": False},           # dust
    ]
    assert d.systematic_offset(ions)["location"] == "cargo"


def test_systematic_offset_in_all_ions_is_not_called_cargo():
    ions = [{"mz": 500.30, "calc": 500.30 - 0.0186, "retains_cargo": True},
            {"mz": 337.25, "calc": 337.25 - 0.0186, "retains_cargo": False}]
    assert d.systematic_offset(ions)["location"].startswith("whole molecule")


def test_s34_peak_found_and_kept_apart_from_13c2():
    mono = 500.3000
    peaks = [(mono, 1e6), (mono + d.S34_SHIFT, 4.6e4), (mono + 2 * d.C13_SHIFT, 6.0e4)]
    result = d.s34_check(mono, peaks)
    assert result["state"] == "present" and result["consistent"]
    assert result["c13x2_peak"] is not None


def test_s34_absent_and_not_assessable():
    mono = 500.3000
    assert d.s34_check(mono, [(mono, 1e6), (mono + 2 * d.C13_SHIFT, 6e4)])["state"] == "absent"
    assert d.s34_check(mono, [(400.0, 1e6)])["state"] == "not_assessable"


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
