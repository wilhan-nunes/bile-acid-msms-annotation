#!/usr/bin/env python3
"""Tests for the [Adaptation-2026-10-18] core-pair floor (C24 pair queries: 5 % -> 1 %).

The rule file keeps the published 5 %; query_catalog applies 1 % at load time. A pair between 1 %
and 5 % passes but is a relaxed-gate pass, capped at `tentative`. Synthetic spectra validate the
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
    assert changed == set(qc.PAIR_FLOOR_ADAPTED)
    for name in changed:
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
    assert any("adapted 1 % floor" in n for n in report["unresolved"])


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
