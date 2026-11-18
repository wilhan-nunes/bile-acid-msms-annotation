#!/usr/bin/env python3
"""Tests for Step 0 (core_loss_screen.py) and the Na/K/dimer ion forms it relies on.

Covers the ion-form tables (dimers, sodiated negative dimers), MS1 scoring of dimers,
Na/K-bearing fragment formulas in formula_table, the core-loss ladder, the verdict rows that
Step 0 adds, and the pre-pass end to end. Synthetic spectra validate the plumbing, not the
biology. Run with pytest or directly: `python3 tests/test_step0.py`.
"""

from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import annotate_spectrum
import core_loss_screen as cls
import dust_region
import formula_table as ft
import ms1_context
import verdict as verdict_mod
from spectrum_io import Spectrum

M = ft._mass
E = dust_region.ELECTRON
H2O = M({"H": 2, "O": 1})
CA = M({"C": 24, "H": 40, "O": 5})                  # cholic acid
TYR = M({"C": 9, "H": 11, "N": 1, "O": 3})
GLY = M({"C": 2, "H": 5, "N": 1, "O": 2})
TAU = M({"C": 2, "H": 7, "N": 1, "O": 3, "S": 1})
NA_ION = M({"Na": 1}) - E
PROTON = M({"H": 1}) - E


def _spectrum(precursor, peaks, polarity="positive"):
    mz, inten = zip(*sorted(peaks))
    return Spectrum(mz=np.array(mz, float), intensity=np.array(inten, float), precursor_mz=precursor,
                    polarity=polarity, ms_level=2, scan=1, source="synthetic")


def _tyr_ca_na():
    """Tyrosine-cholic acid amidate, [M+Na]+: no diagnostic pair, residual [Tyr+Na]+ at 204.063."""
    neutral = CA + TYR - H2O
    prec = neutral + NA_ION
    return _spectrum(prec, [(prec, 100), (prec - H2O, 20), (TYR + NA_ION, 35), (NA_ION, 5)]), neutral


def test_ion_form_tables_handle_dimers():
    forms = ms1_context.all_ion_forms()
    m = 400.0
    for name in ("[2M+H]+", "[2M+Na]+", "[2M-H]-", "[2M-2H+Na]-", "[M+H-2H2O]+", "[M+K]+"):
        mz = ms1_context.ion_mz(m, forms[name])
        assert abs(ms1_context.neutral_mass(mz, forms[name]) - m) < 1e-9, name
    assert abs(ms1_context.ion_mz(m, forms["[2M+Na]+"]) - (2 * m + NA_ION)) < 1e-5
    na_dimer_anion = 2 * m - 2 * M({"H": 1}) + M({"Na": 1}) + E
    assert abs(ms1_context.ion_mz(m, forms["[2M-2H+Na]-"]) - na_dimer_anion) < 1e-5


def test_dimer_without_its_monomer_is_not_corroborated_in_ms1():
    m = CA
    h, na = m + PROTON, m + NA_ION
    ms1 = Spectrum(mz=np.array([h, na]), intensity=np.array([100.0, 40.0]), ms_level=1, polarity="positive")
    cands = {c.adduct: c for c in ms1_context.candidate_adducts(ms1, h, 1, "positive")}
    assert cands["[M+H]+"].score >= 1
    # read as [2M'+H]+, the [M+Na]+ peak is its [2M'+Na]+ partner -- but no monomer at ~half mass
    assert cands["[2M+H]+"].score == 0


def test_fragment_formula_keeps_the_sodium_only_when_the_precursor_has_it():
    mz = TYR + NA_ION
    with_na = ft.enumerate_formulas(mz, mz * 10e-6, 1, {"C": 30, "H": 70, "N": 3, "O": 10, "S": 2, "Na": 1})
    assert ft._label(with_na[0]["f"]) == "C9H11NO3Na+" and abs(with_na[0]["ppm"]) < 1
    without = ft.enumerate_formulas(mz, mz * 10e-6, 1, {"C": 30, "H": 70, "N": 3, "O": 10, "S": 2})
    assert all("Na" not in h["f"] for h in without)


def test_fragment_bounds_follow_the_adduct():
    cand = [{"f": {"C": 24, "H": 40, "N": 0, "O": 5, "S": 0}}]
    assert ft.fragment_bounds(cand, "[M+Na]+")["Na"] == 1
    assert ft.fragment_bounds(cand, "[M+H]+")["Na"] == 0
    assert ft.fragment_bounds(cand, "[M+K]+")["K"] == 1
    assert ft.fragment_bounds(cand, "[2M+H]+")["C"] == 48


def test_negative_ion_formulas_add_the_electron():
    mz = TAU - PROTON                                   # taurine anion C2H6NO3S-
    hits = ft.enumerate_formulas(mz, mz * 10e-6, -1, {"C": 10, "H": 30, "N": 2, "O": 6, "S": 1})
    assert ft._label(hits[0]["f"], "-") == "C2H6NO3S-" and abs(hits[0]["ppm"]) < 1


def test_core_ladder_c24_values():
    ladder = {(c, n): loss for c, n, loss in cls.core_ladder()}
    for n, expected in ((1, 358.2872), (2, 374.2821), (3, 390.2770), (4, 406.2719)):
        assert abs(ladder[(24, n)] - expected) < 1e-4, n


def test_sodiated_amidate_gets_its_form_and_cargo_formula():
    spec, _ = _tyr_ca_na()
    result = cls.screen(spec)
    forms = result["ion_forms"]
    assert forms["chosen"] == "[M+Na]+" and not forms["basis_is_fallback"]
    na_row = next(r for r in forms["forms"] if r["form"] == "[M+Na]+")
    assert any(c["ion"] == "Na+" for c in na_row["companions"])
    best = result["core_loss"]["best"]
    assert (best["carbons"], best["hydroxyls"]) == (24, 3)
    top = best["residual_formulas"][0]
    assert top["formula"] == "C9H11NO3Na+"
    assert top["readings"] == [{"carrier": "[X+Na]+", "X": "C9H11NO3"}]
    assert result["tier_cap"] == "tentative"


def test_protonated_glycine_amidate_reads_the_cargo_as_x_plus_h():
    prec = CA + GLY - H2O + PROTON
    spec = _spectrum(prec, [(prec, 30), (prec - H2O, 20), (GLY + PROTON, 100)])
    best = cls.core_loss_ladder(spec)["best"]
    readings = best["residual_formulas"][0]["readings"]
    assert {"carrier": "[X+H]+", "X": "C2H5NO2"} in readings


def test_negative_taurine_conjugate_hits_the_ladder_and_the_anion():
    prec = CA + TAU - H2O - PROTON
    spec = _spectrum(prec, [(prec, 100), (TAU - PROTON, 60)], polarity="negative")
    result = cls.screen(spec)
    assert result["core_loss"]["hit"] and result["cargo_anions"]["hit"]
    assert result["ion_forms"]["basis"] == "[M-H]-"


def test_no_rung_below_the_two_percent_floor():
    spec, _ = _tyr_ca_na()
    spec.intensity[np.argmin(np.abs(spec.mz - (TYR + NA_ION)))] = 1.0      # 1 % of base
    assert not cls.core_loss_ladder(spec)["hit"]


def test_verdict_rows_added_by_step0():
    v = verdict_mod.decide_verdict(pair_present=False, dust_passes=False, step0_hit=True)
    assert v.label == verdict_mod.BILE_ACID_LIKE_STEP0 and v.max_tier == "tentative"
    v = verdict_mod.decide_verdict(pair_present=False, dust_passes=False, step0_hit=False)
    assert v.label == verdict_mod.NOT_CONSISTENT
    v = verdict_mod.negative_mode_verdict(step0_hit=True)
    assert v.label == verdict_mod.BILE_ACID_LIKE_STEP0
    v = verdict_mod.negative_mode_verdict(step0_hit=False)
    assert v.label == verdict_mod.UNRESOLVED and any("positive-mode data" in c for c in v.required_checks)


def test_precursor_class_accepts_potassium_and_dimer_forms():
    k = dust_region.classify_precursor(CA + ms1_context.POSITIVE_ADDUCTS["[M+K]+"]["shift"], "[M+K]+")
    assert k.status == "unconjugated" and k.matches[0]["core"].startswith("C24oic(OH)3")
    dimer_mz = ms1_context.ion_mz(CA, ms1_context.POSITIVE_ADDUCTS["[2M+H]+"])
    d = dust_region.classify_precursor(dimer_mz, "[2M+H]+")
    assert d.status == "unconjugated"


def test_prepass_reports_step0_and_does_not_call_a_sodiated_amidate_not_consistent():
    spec, _ = _tyr_ca_na()
    report = annotate_spectrum.annotate(spec)
    assert "core_loss_screen" in report
    verdict = report["bile_acid_verdict"]
    assert verdict["label"] != verdict_mod.NOT_CONSISTENT
    if report["dust_region"]["applicable"]:
        assert verdict["label"] in (verdict_mod.BILE_ACID_LIKE_STEP0, verdict_mod.BILE_ACID_LIKE_DUST_ONLY)
        assert verdict["max_tier"] == "tentative"
    assert "Step 0" in annotate_spectrum.render_markdown(report)


if __name__ == "__main__":
    tests = [(n, f) for n, f in sorted(globals().items()) if n.startswith("test_") and callable(f)]
    failed = 0
    for name, fn in tests:
        try:
            fn(); print(f"PASS  {name}")
        except Exception as exc:  # noqa: BLE001
            failed += 1; print(f"FAIL  {name}: {exc!r}")
    print(f"\n{len(tests) - failed}/{len(tests)} passed")
    raise SystemExit(1 if failed else 0)
