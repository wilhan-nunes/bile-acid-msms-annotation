#!/usr/bin/env python3
"""Tests for the [Adaptation-2026-10-18] core-pair floor (C24 pair queries: 5 % -> 1 %).

The rule file keeps the published 5 %; query_catalog applies 1 % at load time. A pair between 1 %
and 5 % passes but is a relaxed-gate pass: the core call and overall tier are capped at `tentative`
(cap_scope "core_call") and every later step still runs. Synthetic spectra validate the
plumbing, not the biology. Run with pytest or directly: `python3 tests/test_pair_floor.py`.
"""

from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import annotate_spectrum
import query_catalog as qc
import verdict as verdict_mod
from spectrum_io import Spectrum

PRECURSOR = 516.2993          # taurocholic acid [M+H]+
RING = [105.0699, 107.0855, 119.0855, 121.1012, 133.1012, 135.1168, 145.1012, 147.1168,
        159.1168, 161.1325, 173.1325, 175.1481, 199.1481, 209.1325, 213.1638]
BASE = 1.0e5


def _spectrum(pair_pct: float) -> Spectrum:
    peaks = {mz: 6e3 + 300 * i for i, mz in enumerate(RING)}
    peaks.update({337.2526: BASE * pair_pct / 100, 319.2420: BASE * pair_pct / 100,
                  126.0219: 4.0e4, 462.2673: BASE})
    mz = np.array(sorted(peaks))
    return Spectrum(mz=mz, intensity=np.array([peaks[m] for m in mz]), scan=1, ms_level=2,
                    precursor_mz=PRECURSOR, precursor_charge=1, polarity="positive", collision_energy=45.0)


def test_rule_file_keeps_the_published_floor():
    published = qc.load_core_screen_queries(published=True)
    for name in qc.PAIR_FLOOR_ADAPTED:
        assert "INTENSITYPERCENT=5" in published[name] and "INTENSITYPERCENT=1" not in published[name], name


def test_only_the_c24_pair_queries_are_adapted():
    adapted, published = qc.load_core_screen_queries(), qc.load_core_screen_queries(published=True)
    changed = {name for name in adapted if adapted[name] != published[name]}
    assert changed == set(qc.PAIR_FLOOR_ADAPTED) | set(qc.C28_QUERIES)
    for name in set(qc.PAIR_FLOOR_ADAPTED):
        assert adapted[name].count("INTENSITYPERCENT=1") == 2 and "INTENSITYPERCENT=5" not in adapted[name]


def test_pair_above_five_percent_is_a_published_gate_pass():
    report = annotate_spectrum.annotate(_spectrum(10.0))
    v = report["bile_acid_verdict"]
    assert v["pair_gate"] == "published" and v["label"] == verdict_mod.BILE_ACID
    assert v["max_tier"] in ("confirmed", "probable")


def test_pair_between_one_and_five_percent_passes_but_is_capped():
    report = annotate_spectrum.annotate(_spectrum(3.0))
    v = report["bile_acid_verdict"]
    assert "C24 - Trihydroxy" in v["core_class_hits"]
    assert v["pair_gate"] == "relaxed" and v["label"] == verdict_mod.BILE_ACID and v["max_tier"] == "tentative"
    assert v["cap_scope"] == "core_call"
    assert "core (bile-acid) call and the overall / verdict-box tier" in v["reason"]
    assert "Steps 2-10" in v["reason"] and "graded on its own evidence" in v["reason"]
    assert any("core call and overall tier only" in c for c in v["required_checks"])
    note = next(n for n in report["unresolved"] if "adapted 1 % floor" in n)
    assert "does not stop the analysis" in note and "each graded on its own evidence" in note


def test_published_gate_pass_has_no_cap_scope():
    assert annotate_spectrum.annotate(_spectrum(10.0))["bile_acid_verdict"]["cap_scope"] is None


def test_relaxed_gate_pass_does_not_stop_later_steps():
    report = annotate_spectrum.annotate(_spectrum(3.0))
    assert report["classification"]["matched"], "the position tree still runs on a relaxed-gate pass"
    assert report["classification"]["call"] == "Trihydroxy_stage2"
    assert "core_loss" in report["core_loss_screen"] and "ion_forms" in report["core_loss_screen"]
    assert report["dust_region"]["applicable"] and report["dust_region"]["ring_ion_count"] >= 7
    md = annotate_spectrum.render_markdown(report)
    assert "core-call confidence ceiling" in md and "Steps 2-10 continue" in md
    assert "Pair gate: **relaxed**" in md


def test_relaxed_pair_below_the_tree_floors_points_to_the_fallback():
    report = annotate_spectrum.annotate(_spectrum(1.5))   # passes the 1 % core floor, not the 2 % stage1
    assert report["bile_acid_verdict"]["pair_gate"] == "relaxed" and not report["classification"]["matched"]
    note = next(n for n in report["unresolved"] if "No classification-tree path" in n)
    assert "fingerprint / dust-ratio fallback" in note and "SKILL.md Step 5" in note
    assert "no isomer bin can be assigned" not in note


def test_pair_below_one_percent_does_not_pass():
    report = annotate_spectrum.annotate(_spectrum(0.5))
    assert "C24 - Trihydroxy" not in report["bile_acid_verdict"]["core_class_hits"]


def test_relaxed_cap_never_raises_a_tier():
    v = verdict_mod.decide_verdict(pair_present=True, dust_passes=False, pair_relaxed=True)
    assert v.max_tier == "tentative"
    v = verdict_mod.decide_verdict(pair_present=False, dust_passes=False, pair_relaxed=True)
    assert v.label == verdict_mod.NOT_CONSISTENT and v.max_tier == "unresolved"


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


# ---- C28 bile-alcohol precursor bound ------------------------------------------------------------

def _c28_spectrum(precursor, ions=(121.10, 139.11)):
    peaks = {mz: 1.0e4 for mz in ions}
    peaks[200.0] = 1.0e5
    mz = np.array(sorted(peaks))
    return Spectrum(mz=mz, intensity=np.array([peaks[m] for m in mz]), scan=1, ms_level=2,
                    precursor_mz=precursor, precursor_charge=1, polarity="positive", collision_energy=45.0)


def test_c28_queries_gain_a_precursor_window_and_the_rule_file_is_untouched():
    adapted, published = qc.load_core_screen_queries(), qc.load_core_screen_queries(published=True)
    for name in qc.C28_QUERIES:
        assert "MS2PREC" not in published[name]
        assert "MS2PREC=X AND X=range(min=350,max=2000)" in adapted[name]


def test_low_precursor_no_longer_passes_the_c28_3oh_query():
    import msql_eval
    query = qc.load_core_screen_queries()["C28 alcohol - 3OH"]
    assert not msql_eval.evaluate(query, _c28_spectrum(139.11)).passed       # the reported false positive
    assert not msql_eval.evaluate(query, _c28_spectrum(299.9)).passed
    assert msql_eval.evaluate(query, _c28_spectrum(434.4)).passed
    assert msql_eval.evaluate(qc.load_core_screen_queries(published=True)["C28 alcohol - 3OH"],
                              _c28_spectrum(139.11)).passed                    # why the bound is needed


def test_c28_window_fails_loudly_without_a_precursor():
    import msql_eval
    result = msql_eval.evaluate(qc.load_core_screen_queries()["C28 alcohol - 3OH"], _c28_spectrum(None))
    assert not result.passed and any("precursor" in (c.reason or "") for c in result.conditions)
