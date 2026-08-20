#!/usr/bin/env python3
"""Test suite for the bile-acid MassQL scripts.

Run with `pytest`, or directly: `python3 tests/test_all.py`.

The load-bearing test is `test_engine_agreement`: `massql` is the authority on
query semantics, so if the pure-Python evaluator ever disagrees with it, the
evaluator is wrong.
"""

from __future__ import annotations

import os
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

import ms1_context
import msql_eval
import query_catalog
import spectrum_io
import synthetic
import tree_classifier
from spectrum_io import Spectrum


def _spectrum(peaks: dict[float, float], precursor: float | None = 409.2949, **kwargs) -> Spectrum:
    mz = np.array(sorted(peaks))
    intensity = np.array([peaks[m] for m in mz])
    return Spectrum(mz=mz, intensity=intensity, precursor_mz=precursor, scan=1, **kwargs)


# --------------------------------------------------------------------------
# Catalog integrity
# --------------------------------------------------------------------------

def test_catalogs_load_and_parse():
    isomer = query_catalog.load_isomer_queries()
    core = query_catalog.load_core_screen_queries()
    assert isomer and core
    for query in list(isomer.values()) + list(core.values()):
        parsed = msql_eval.parse_query(query)
        assert parsed.conditions


def test_every_tree_node_has_a_query():
    """A tree node with no query would be a branch that can never be reached."""
    assert query_catalog.validate_tree_against_catalog() == []


def test_normalize_query_fixes_track_sheet_whitespace():
    messy = "QUERY scaninfo(MS2DATA) WHERE MS2MZ = 309.26:TOLERANCEPPM=20: INTENSITYPERCENT=2\r\n"
    assert msql_eval.normalize_query(messy) == (
        "QUERY scaninfo(MS2DATA) WHERE MS2MZ=309.26:TOLERANCEPPM=20:INTENSITYPERCENT=2"
    )


def test_unsupported_directives_raise_rather_than_being_ignored():
    for query in [
        "QUERY scaninfo(MS2DATA) WHERE MS1MZ=100.0",
        "QUERY scaninfo(MS2DATA) WHERE MS2PROD=100.0:TOLERANCEMZ=0.01:CARDINALITY=2",
        "QUERY scandata(MS2DATA) WHERE MS2PROD=100.0",
    ]:
        try:
            msql_eval.parse_query(query)
        except msql_eval.UnsupportedQueryError:
            continue
        raise AssertionError(f"should have raised for {query!r}")


# --------------------------------------------------------------------------
# Evaluator boundaries — one pass/fail pair per directive
# --------------------------------------------------------------------------

def test_tolerance_mz_boundary():
    query = "QUERY scaninfo(MS2DATA) WHERE MS2PROD=341.28:TOLERANCEMZ=0.01"
    assert msql_eval.evaluate(query, _spectrum({341.285: 100.0})).passed
    # 0.011 Da away, and the window is exclusive.
    assert not msql_eval.evaluate(query, _spectrum({341.291: 100.0})).passed


def test_tolerance_ppm_boundary():
    query = "QUERY scaninfo(MS2DATA) WHERE MS2PROD=211.147:TOLERANCEPPM=20"
    inside = 211.147 * (1 + 15e-6)
    outside = 211.147 * (1 + 25e-6)
    assert msql_eval.evaluate(query, _spectrum({inside: 100.0})).passed
    assert not msql_eval.evaluate(query, _spectrum({outside: 100.0})).passed


def test_intensity_percent_boundary():
    query = "QUERY scaninfo(MS2DATA) WHERE MS2PROD=161.132:TOLERANCEMZ=0.01:INTENSITYPERCENT=10"
    assert msql_eval.evaluate(query, _spectrum({161.132: 11.0, 500.0: 100.0})).passed
    assert not msql_eval.evaluate(query, _spectrum({161.132: 9.0, 500.0: 100.0})).passed


def test_intensity_match_ratio_boundary():
    query = (
        "QUERY scaninfo(MS2DATA) WHERE "
        "MS2MZ=211.147:TOLERANCEPPM=20:INTENSITYMATCH=Y:INTENSITYMATCHREFERENCE AND "
        "MS2MZ=201.163:TOLERANCEPPM=20:INTENSITYMATCH=Y*4.2:INTENSITYMATCHPERCENT=40"
    )
    reference = 1000.0
    expected = reference * 4.2                      # 4200; window is 2520 - 5880
    assert msql_eval.evaluate(query, _spectrum({211.147: reference, 201.163: expected})).passed
    assert msql_eval.evaluate(query, _spectrum({211.147: reference, 201.163: 3000.0})).passed
    assert not msql_eval.evaluate(query, _spectrum({211.147: reference, 201.163: 2000.0})).passed
    assert not msql_eval.evaluate(query, _spectrum({211.147: reference, 201.163: 7000.0})).passed


def test_missing_reference_ion_fails_the_dependent_condition():
    query = (
        "QUERY scaninfo(MS2DATA) WHERE "
        "MS2MZ=211.147:TOLERANCEPPM=20:INTENSITYMATCH=Y:INTENSITYMATCHREFERENCE AND "
        "MS2MZ=201.163:TOLERANCEPPM=20:INTENSITYMATCH=Y*4.2:INTENSITYMATCHPERCENT=40"
    )
    result = msql_eval.evaluate(query, _spectrum({201.163: 4200.0}))
    assert not result.passed
    assert any("never set" in (c.reason or "") for c in result.conditions)


def test_ms2prec_neutral_loss():
    query = (
        "QUERY scaninfo(MS2DATA) WHERE MS2PREC=X AND "
        "MS2PROD=X-374.2894:TOLERANCEMZ=0.01:INTENSITYPERCENT=5"
    )
    precursor = 409.2949
    assert msql_eval.evaluate(query, _spectrum({precursor - 374.2894: 100.0}, precursor)).passed
    assert not msql_eval.evaluate(query, _spectrum({100.0: 100.0}, precursor)).passed


def test_no_precursor_fails_stage2_with_a_stated_reason():
    """A missing precursor must fail loudly, never be silently substituted."""
    query = "QUERY scaninfo(MS2DATA) WHERE MS2PREC=X AND MS2PROD=X-374.2894:TOLERANCEMZ=0.01"
    result = msql_eval.evaluate(query, _spectrum({35.0055: 100.0}, precursor=None))
    assert not result.passed
    assert any("precursor" in (c.reason or "") for c in result.conditions)


def test_multiple_peaks_in_window_are_summed():
    """massql groups by scan and sums, so two half-height peaks clear the floor."""
    query = "QUERY scaninfo(MS2DATA) WHERE MS2MZ=201.163:TOLERANCEPPM=20:" \
            "INTENSITYMATCH=Y:INTENSITYMATCHREFERENCE AND " \
            "MS2MZ=211.147:TOLERANCEPPM=20:INTENSITYMATCH=Y*2:INTENSITYMATCHPERCENT=5"
    spectrum = _spectrum({
        201.163: 1000.0,
        211.1465: 1000.0,
        211.1475: 1000.0,   # both inside the 20 ppm window -> sum = 2000 = Y*2
    })
    assert msql_eval.evaluate(query, spectrum).passed


# --------------------------------------------------------------------------
# The authority check
# --------------------------------------------------------------------------

def test_engine_agreement():
    """The pure evaluator must match `massql` on every query, every spectrum."""
    import msql_backend

    spectra = synthetic.random_spectra(40) + synthetic.designed_spectra()
    queries = {
        **query_catalog.load_isomer_queries(),
        **query_catalog.load_core_screen_queries(),
    }

    pure = {
        s.scan: set(msql_eval.passed_query_names(msql_eval.evaluate_catalog(queries, s)))
        for s in spectra
    }

    # The comparison is only meaningful if the queries actually fire.
    hit_queries = {name for names in pure.values() for name in names}
    assert hit_queries == set(queries), (
        "synthetic data does not exercise every query: "
        f"{sorted(set(queries) - hit_queries)}"
    )

    report = msql_backend.compare_engines(queries, spectra, pure)
    assert report["agree"], report["disagreements"]


# --------------------------------------------------------------------------
# Classification tree
# --------------------------------------------------------------------------

def test_tree_longest_path_wins():
    tree = query_catalog.load_tree()
    passed = ["Dihydroxy_stage1", "Dihydroxy_stage2",
              "Di-3,12a-OH|Di-7,12a-OH", "Di-3,12a-OH"]
    result = tree_classifier.check_classification_paths(passed, tree)
    assert result.call == "Di-3,12a-OH"
    assert result.matched[0].is_leaf
    assert not result.chimeric


def test_tree_reports_partial_path():
    tree = query_catalog.load_tree()
    result = tree_classifier.check_classification_paths(
        ["Trihydroxy_stage1", "Trihydroxy_stage2"], tree
    )
    assert result.call == "Trihydroxy_stage2"
    assert not result.matched[0].is_leaf
    assert "Tri-3,6,7_NEW" in result.matched[0].unresolved_children


def test_tree_requires_the_whole_path():
    """An isomer rule without its stage1/stage2 parents must not be reported."""
    tree = query_catalog.load_tree()
    result = tree_classifier.check_classification_paths(["Di-3,12a-OH"], tree)
    assert result.matched == []


def test_tree_flags_chimeric():
    tree = query_catalog.load_tree()
    result = tree_classifier.check_classification_paths(
        ["Dihydroxy_stage1", "Trihydroxy_stage1"], tree
    )
    assert result.chimeric
    assert result.call is None


# --------------------------------------------------------------------------
# I/O
# --------------------------------------------------------------------------

def test_peaklist_parsing_with_metadata_and_header():
    text = "PEPMASS=409.2949\nm/z\tintensity\n161.132\t100\n201.163\t420\n"
    spectrum = spectrum_io.load_peaklist(text)
    assert spectrum.precursor_mz == 409.2949
    assert list(spectrum.mz) == [161.132, 201.163]


def test_mzml_roundtrip_preserves_scan_rt_and_precursor():
    source = _spectrum({161.132: 100.0, 201.163: 420.0})
    source.scan = 4242
    source.rt_seconds = 610.0
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "t.mzML")
        synthetic.write_synthetic_mzml(path, [source])
        loaded = spectrum_io.load_mzml_scan(path, 4242)
    assert loaded.ms_level == 2
    assert abs(loaded.precursor_mz - 409.2949) < 1e-6
    assert abs(loaded.rt_seconds - 610.0) < 1e-3
    assert loaded.polarity == "positive"
    assert np.allclose(loaded.mz, source.mz)


def test_missing_scan_raises():
    source = _spectrum({161.132: 100.0})
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "t.mzML")
        synthetic.write_synthetic_mzml(path, [source])
        try:
            spectrum_io.load_mzml_scan(path, 999999)
        except KeyError:
            return
    raise AssertionError("a missing scan must raise, never return a neighbour")


# --------------------------------------------------------------------------
# MS1 ion form
# --------------------------------------------------------------------------

def test_ion_form_infers_charge_and_adduct_from_ms1():
    source = _spectrum({161.132: 100.0})
    source.rt_seconds = 600.0
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "t.mzML")
        synthetic.write_synthetic_mzml(path, [source])
        all_spectra = list(spectrum_io.iter_mzml(path))

    ms1 = [s for s in all_spectra if s.ms_level == 1]
    ms2 = [s for s in all_spectra if s.ms_level == 2][0]

    assessment = ms1_context.assess_ion_form(ms2, ms1)
    assert assessment.available
    assert assessment.inferred_charge == 1
    # The synthetic MS1 carries an [M+Na]+ partner, which should pick out [M+H]+.
    assert assessment.best is not None
    assert assessment.best.adduct == "[M+H]+"
    assert abs(assessment.best.neutral_mass - (409.2949 - ms1_context.PROTON)) < 1e-4


def test_ion_form_unavailable_without_ms1():
    assessment = ms1_context.assess_ion_form(_spectrum({161.132: 100.0}), [])
    assert not assessment.available
    assert assessment.confidence == "unresolved"
    assert assessment.reason


def test_charge_not_guessed_when_envelope_is_sparse():
    ms1 = Spectrum(mz=np.array([409.2949]), intensity=np.array([1e6]),
                   scan=1, ms_level=1, rt_seconds=599.0)
    ms2 = _spectrum({161.132: 100.0})
    ms2.rt_seconds = 600.0
    ms2.precursor_charge = None
    assessment = ms1_context.assess_ion_form(ms2, [ms1])
    assert assessment.inferred_charge is None
    assert "sparse" in assessment.charge_source or "no isotope peak" in assessment.charge_source


def test_coeluting_ms2_splits_by_precursor():
    target = _spectrum({161.132: 100.0})
    target.scan, target.rt_seconds = 10, 600.0

    same = _spectrum({161.132: 100.0})
    same.scan, same.rt_seconds = 11, 603.0

    other = _spectrum({161.132: 100.0}, precursor=500.0)
    other.scan, other.rt_seconds = 12, 604.0

    far = _spectrum({161.132: 100.0})
    far.scan, far.rt_seconds = 13, 900.0

    result = ms1_context.coeluting_ms2([target, same, other, far], target, rt_window_seconds=10.0)
    assert [e["scan"] for e in result["same_precursor"]] == [11]
    assert [e["scan"] for e in result["other_precursors"]] == [12]


# --------------------------------------------------------------------------
# End to end
# --------------------------------------------------------------------------

def test_end_to_end_dihydroxy_call():
    import annotate_spectrum

    precursor = 409.2949
    spectrum = _spectrum({
        339.27: 5e4,
        321.26: 5e4,
        precursor - 374.2894: 4e4,
        211.147: 6e4,
        201.163: 6e4 * 4.2,
        999.99: 1e5,
    }, precursor)
    spectrum.scan, spectrum.rt_seconds = 777, 600.0
    spectrum.collision_energy = 35.0

    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "t.mzML")
        synthetic.write_synthetic_mzml(path, [spectrum])
        all_spectra = list(spectrum_io.iter_mzml(path))

    ms1 = [s for s in all_spectra if s.ms_level == 1]
    ms2 = [s for s in all_spectra if s.ms_level == 2]
    report = annotate_spectrum.annotate(ms2[0], ms1, ms2)

    assert "C24 - Dihydroxy" in report["core_class_screen"]["hits"]
    assert report["classification"]["call"] == "Di-3,7-OH|Di-3,6-OH|Di-3,12b-OH|Di-7,12b-OH"
    assert report["ion_form"]["best"]["adduct"] == "[M+H]+"
    # An ambiguity bin must be flagged, never presented as a single compound.
    assert any("ambiguity bin" in note for note in report["unresolved"])
    assert annotate_spectrum.render_markdown(report)


def test_end_to_end_non_bile_acid_is_not_annotated():
    import annotate_spectrum

    spectrum = _spectrum({100.0: 1e5, 250.0: 5e4, 700.0: 2e4}, precursor=800.0)
    report = annotate_spectrum.annotate(spectrum, None, None)
    assert report["core_class_screen"]["hits"] == []
    assert report["classification"]["call"] is None
    assert any("no recognized bile-acid core" in note.lower() or
               "No core-class screening query matched" in note
               for note in report["unresolved"])


# --------------------------------------------------------------------------

def _main() -> int:
    tests = [(name, obj) for name, obj in sorted(globals().items())
             if name.startswith("test_") and callable(obj)]
    failures = []
    for name, test in tests:
        try:
            test()
            print(f"PASS  {name}")
        except Exception as exc:  # noqa: BLE001
            failures.append((name, exc))
            print(f"FAIL  {name}: {exc}")

    print(f"\n{len(tests) - len(failures)}/{len(tests)} passed")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(_main())
