#!/usr/bin/env python3
"""Tests for the dust-region rules, the ammonium-adduct check, the GNPS2 inputs and the
library-reconciliation policy.

Run with `pytest`, or directly: `python3 tests/test_dust_gnps2.py`.

What this does and does not show (same caveat as tests/test_all.py): fixtures are small,
hand-built files in the *real* GNPS2/MZmine column layouts (checked against a real GNPS2
job's headers). They validate parsing, plumbing and the stated logic. They do NOT validate
that the specialist's rules make the right biological call -- see scripts/README.md.

The four `test_verdict_matrix_*` tests are the acceptance spec for
`verdict.decide_verdict`, which is deliberately left for the skill owner to implement
(see the marker in scripts/verdict.py). They FAIL until it is implemented; everything else is
independent of it.
"""

from __future__ import annotations

import json
import os
import random
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

import adduct_context
import annotate_spectrum
import dust_region
import gnps2_context
import gnps2_io
import verdict as verdict_mod
from spectrum_io import Spectrum

# Real ring-ion m/z values (formula-derived, cf. references/hydroxylation_position_rules.md)
RING_MZ = [105.0699, 107.0855, 119.0855, 121.1012, 133.1012, 135.1168, 145.1012,
           147.1168, 159.1168, 161.1325, 173.1325, 175.1481, 187.1481, 201.1638, 213.1638]
TAURINE_FRAGMENT = 126.0219            # C2H8NO3S+
NH3_SHIFT = adduct_context.NH3_SHIFT
CHOLIC_MH, CHOLIC_NH4 = 409.2949, 426.3215
TAUROCHOLIC_MH = 516.2990


def _spectrum(peaks, precursor=CHOLIC_MH, polarity="positive", scan=1, rt_seconds=270.0, ms_level=2):
    mzs = sorted(peaks)
    return Spectrum(mz=np.array(mzs), intensity=np.array([peaks[m] for m in mzs]),
                    precursor_mz=precursor, polarity=polarity, scan=scan, rt_seconds=rt_seconds,
                    ms_level=ms_level)


def _ring_peaks(n, intensity=1e3):
    return {mz: intensity for mz in RING_MZ[:n]}


def _raises(exc_type, fn, *args, **kwargs) -> str:
    try:
        fn(*args, **kwargs)
    except exc_type as exc:
        return str(exc)
    raise AssertionError(f"expected {exc_type.__name__}")


# --------------------------------------------------------------------------
# Fixture files in the real GNPS2 / MZmine layouts
# --------------------------------------------------------------------------

QUANT_HEADER = ("row ID,row m/z,row retention time,row ion mobility,row ion mobility unit,row CCS,"
                "correlation group ID,annotation network number,best ion,auto MS2 verify,identified by n=,"
                "partners,neutral M mass,S1.mzML Peak area,S2.mzML Peak area,S3.mzML Peak area")


def _write(directory, name, text):
    path = os.path.join(directory, name)
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(text)
    return path


def _quant_file(directory, rows=None):
    rows = rows if rows is not None else [
        # id, mz, rt, group, best ion, areas
        (1, CHOLIC_MH, 4.50, 5, "[M+H]+", (1000, 2000, 0)),
        (2, CHOLIC_NH4, 4.50, 5, "[M+NH4]+", (500, 1000, 200)),
        (3, 300.1000, 2.00, "", "", (10, 10, 10)),
    ]
    lines = [QUANT_HEADER]
    for row_id, mz, rt, group, ion, areas in rows:
        lines.append(f"{row_id},{mz},{rt},,,,{group},,{ion},,,,,{areas[0]},{areas[1]},{areas[2]}")
    return _write(directory, "quant.csv", "\n".join(lines) + "\n")


def _library_file(directory, name="libraryhits.tsv", legacy=False):
    if legacy:
        header = "#Scan#\tCompound_Name\tMQScore\tSharedPeaks\tMassDiff\tAdduct\tSmiles\tINCHI\tIonMode\tSpectrumID"
        rows = ["1\tCholic Acid\t0.95\t15\t0.001\t[M+H]1+\tN/A\tN/A\tPositive\tCCMSLIB1",
                "1\tPC(16:0/18:1)\t0.60\t8\t0.002\t[M+H]+\tN/A\tN/A\tPositive\tCCMSLIB2"]
    else:
        header = ("query_idx\tquery_scan\tquery_file\tquery_precursor_mz\tlibrary_idx\tlibrary_scan\tcosine\t"
                  "matched_peaks\tdelta_mz\tADDUCT\tNAME\tSMILES\tINCHI\tIONMODE\tLIBRARYQUALITY\tUSI\t"
                  "library_precursor_mz")
        rows = [f"0\t1\tf.mgf\t{CHOLIC_MH}\t9\t9\t0.91\t14\t-0.001\t[M+H]+\tSpectral Match to Cholic acid from NIST14"
                "\tN/A\tN/A\tPositive\t1\tmzspec:X:1\t409.2951",
                f"1\t1\tf.mgf\t{CHOLIC_MH}\t8\t8\t0.97\t20\t-0.002\t[M+H]+\tCandidate PEG (N:10)"
                "\tN/A\tN/A\tPositive\t4\tmzspec:X:2\t409.2960",
                f"2\t2\tf.mgf\t{CHOLIC_NH4}\t7\t7\t0.88\t11\t0.000\t[M+NH3+H]+\tCholic Acid [M+NH3+H]+"
                "\tN/A\tN/A\tPositive\t1\tmzspec:X:3\t426.3220"]
    return _write(directory, name, header + "\n" + "\n".join(rows) + "\n")


def _graphml_file(directory):
    keys = [("d0", "node", "cluster index", "long"), ("d3", "node", "mz", "double"),
            ("d4", "node", "RTMean", "double"), ("d5", "node", "rt", "double"),
            ("d9", "node", "Best Ion", "string"), ("d15", "node", "Compound_Name", "string"),
            ("d21", "node", "Adduct", "string"), ("d22", "node", "MQScore", "string"),
            ("d23", "node", "SharedPeaks", "string"), ("d24", "node", "MassDiff", "string"),
            ("d25", "node", "SpectrumID", "string"), ("d27", "node", "IonMode", "string"),
            ("d29", "node", "component", "long"),
            ("d33", "edge", "cosine_score", "double"), ("d34", "edge", "mass_difference", "double")]
    nodes = {
        "1": (CHOLIC_MH, 270.0, 4.5, "[M+H]1+", "Cholic Acid", "[M+H]1+", "0.95", "15", "0.001", "L1", "Positive", 7),
        "2": (CHOLIC_NH4, 270.0, 4.5, "[M+NH3+H]1+", "N/A", "N/A", "N/A", "N/A", "N/A", "N/A", "Positive", 7),
        "3": (300.1, 120.0, 2.0, "[M+H]1+", "Other", "[M+H]1+", "0.5", "5", "0.0", "L3", "Positive", 8),
        "4": (391.2843, 280.0, 4.66, "[M+H]1+", "N/A", "N/A", "N/A", "N/A", "N/A", "N/A", "Positive", 7),
    }
    out = ['<?xml version="1.0" encoding="UTF-8"?>',
           '<graphml xmlns="http://graphml.graphdrawing.org/xmlns">']
    out += [f'  <key id="{i}" for="{f}" attr.name="{n}" attr.type="{t}" />' for i, f, n, t in keys]
    out.append('  <graph id="G" edgedefault="undirected">')
    for nid, (mz, rts, rtm, best, name, add, mq, sp, md, sid, mode, comp) in nodes.items():
        out.append(f'    <node id="{nid}">')
        for key, val in (("d0", nid), ("d3", mz), ("d4", rts), ("d5", rtm), ("d9", best), ("d15", name),
                         ("d21", add), ("d22", mq), ("d23", sp), ("d24", md), ("d25", sid),
                         ("d27", mode), ("d29", comp)):
            out.append(f'      <data key="{key}">{val}</data>')
        out.append("    </node>")
    for src, tgt, cos, dm in (("1", "2", 0.93, 17.0265), ("1", "4", 0.91, -18.0106), ("3", "4", 0.5, 91.0)):
        out.append(f'    <edge source="{src}" target="{tgt}">'
                   f'<data key="d33">{cos}</data><data key="d34">{dm}</data></edge>')
    out += ["  </graph>", "</graphml>"]
    return _write(directory, "network.graphml", "\n".join(out) + "\n")


# ==========================================================================
# Dust region
# ==========================================================================

def test_ring_ions_are_assigned_odd_c_h_o_formulas():
    fit = dust_region.fit_formulas(161.1325)[0]
    assert fit.label == "C12H17+" and fit.nominal_mass == 161 and abs(fit.ppm) < 1.0
    for mz in RING_MZ:
        best = dust_region.fit_formulas(mz)[0]
        assert best.n == 0 and best.nominal_mass % 2 == 1, (mz, best.label)


def test_even_mass_nitrogen_ion_is_set_aside_and_not_counted():
    peaks = {**_ring_peaks(6), TAURINE_FRAGMENT: 5e3, 158.0812: 5e3}
    assessment = dust_region.analyze_dust(_spectrum(peaks))
    assert {i["mz"] for i in assessment.nitrogen_sulfur_ions} == {TAURINE_FRAGMENT, 158.0812}
    assert assessment.ring_count == 6
    assert all(i["parity"] == "even" for i in assessment.nitrogen_sulfur_ions)


def test_isotope_peak_is_not_a_fragment_and_not_an_outlier():
    """Found on real data: 214.1665 is the 13C peak of 213.1636, not a mass-defect outlier."""
    peaks = {213.1636: 1e4, 214.1665: 1.7e3, 245.1537: 1e4, 246.1558: 1.7e3}
    assessment = dust_region.analyze_dust(_spectrum(peaks))
    assert {i["mz"] for i in assessment.isotope_peaks} == {214.1665, 246.1558}
    assert assessment.outliers == []
    assert assessment.ring_count == 2          # 213.16 and 245.15 only


def test_a_peak_as_strong_as_its_lower_neighbour_is_not_called_an_isotope():
    peaks = {213.1636: 1e4, 214.1665: 9e3}
    assessment = dust_region.analyze_dust(_spectrum(peaks))
    assert assessment.isotope_peaks == []


def test_dust_passes_at_seven_ring_ions_and_fails_at_six():
    assert dust_region.analyze_dust(_spectrum(_ring_peaks(7))).passes is True
    assert dust_region.analyze_dust(_spectrum(_ring_peaks(6))).passes is False


def test_min_ions_is_configurable():
    params = dust_region.DustParams(min_ions=4)
    assert dust_region.analyze_dust(_spectrum(_ring_peaks(4)), params).passes is True


def test_two_peaks_on_one_formula_count_once():
    peaks = {**_ring_peaks(10), 161.13252: 1e3}                    # 161.1325 is in the first 10; same formula
    assessment = dust_region.analyze_dust(_spectrum(peaks))
    assert len(assessment.ring_ions) == 11 and assessment.ring_count == 10


def test_intensity_floor_excludes_faint_dust_ions():
    peaks = {mz: 50.0 for mz in RING_MZ[:10]}
    peaks[999.0] = 1e5                                    # base peak: floor is 1% = 1000
    assessment = dust_region.analyze_dust(_spectrum(peaks))
    assert assessment.ring_count == 0 and assessment.n_below_floor == 10
    low_floor = dust_region.analyze_dust(_spectrum(peaks), dust_region.DustParams(min_relative_intensity=0.0001))
    assert low_floor.ring_count == 10


def test_window_edges_are_respected():
    peaks = {99.9: 1e3, 250.1: 1e3, **_ring_peaks(3)}
    assessment = dust_region.analyze_dust(_spectrum(peaks))
    assert assessment.n_peaks_in_window == 3


def test_random_peaks_rarely_pass_as_ring_ions():
    """Measured, not assumed: uniform random m/z in 100-250 land on a ring formula ~1% of the time."""
    rng = random.Random(20260921)
    n = 1500
    rate = sum(1 for _ in range(n)
               if any(f.n == 0 and f.s == 0 and f.o <= 2 for f in dust_region.fit_formulas(rng.uniform(100, 250)))) / n
    print(f"      random-peak ring-fit rate: {rate:.2%}")
    assert rate < 0.05


def test_mass_defect_outlier_has_no_formula():
    assert dust_region.fit_formulas(155.6) == []
    assessment = dust_region.analyze_dust(_spectrum({**_ring_peaks(7), 155.6: 5e3}))
    assert [o["mz"] for o in assessment.outliers] == [155.6]
    assert assessment.ring_count == 7             # the outlier does not count


def test_negative_mode_dust_is_not_applied():
    assessment = dust_region.analyze_dust(_spectrum(_ring_peaks(10), polarity="negative"))
    assert assessment.applicable is False and assessment.passes is False
    assert "negative" in assessment.reason


def test_empty_spectrum_is_not_applicable():
    empty = Spectrum(mz=np.array([]), intensity=np.array([]), precursor_mz=400.0, polarity="positive")
    assert dust_region.analyze_dust(empty).applicable is False


# ==========================================================================
# Precursor class and outlier policy
# ==========================================================================

def test_free_cholic_acid_is_unconjugated():
    result = dust_region.classify_precursor(CHOLIC_MH)
    assert result.status == "unconjugated" and result.assumed_adduct is True


def test_taurocholic_acid_is_conjugated_with_taurine():
    result = dust_region.classify_precursor(TAUROCHOLIC_MH, "[M+H]+")
    assert result.status == "conjugated"
    assert {m["cargo"] for m in result.matches} == {"taurine"}
    assert result.assumed_adduct is False


def test_isobaric_glycine_and_alanine_conjugates_are_both_listed():
    """C24 + glycine and C23 + alanine have the same mass; neither may be silently chosen.
    The TSV cargo list adds the same composition as C23(OH)2 + serine and C22(OH)2 + threonine."""
    result = dust_region.classify_precursor(466.3150, "[M+H]+")
    assert result.status == "conjugated"
    assert {m["cargo"] for m in result.matches} == {"glycine", "alanine", "serine", "threonine"}


def test_measured_adduct_is_used_not_guessed():
    result = dust_region.classify_precursor(CHOLIC_NH4, "[M+NH4]+")
    assert result.status == "unconjugated" and result.matches[0]["adduct"] == "[M+NH4]+"


def test_unknown_precursor_mass_is_unknown_not_forced():
    assert dust_region.classify_precursor(300.0).status == "unknown"
    assert dust_region.classify_precursor(None).status == "unknown"


def test_free_versus_conjugated_disagreement_across_adducts_is_ambiguous():
    """Without a measured adduct, a mass that is a free acid as [M+NH4]+ but a conjugate as [M+H]+ is ambiguous."""
    result = dust_region.classify_precursor(390.3003)
    assert result.status == "ambiguous"
    assert {("conjugated" if m["cargo"] else "unconjugated") for m in result.matches} == {"conjugated", "unconjugated"}
    # a measured adduct removes the [M+H]+ glycine reading; what is left is a free C24 acid and the
    # same composition read as a C/H/O (acetyl) cargo, which stays ambiguous and is flagged as such
    measured = dust_region.classify_precursor(390.3003, "[M+NH4]+")
    assert {m["adduct"] for m in measured.matches} == {"[M+NH4]+"}
    assert measured.status == "ambiguous" and measured.isobaric_with_free_acid
    assert all(m.get("isobaric_with_free_acid") for m in measured.matches if m["cargo"])


TRIHYDROXY_C24 = {"carbons": 24, "hydroxyls": 3, "source": "core pair C24 - Trihydroxy"}
UNLISTED_RESIDUAL = 185.1164    # C8H15N3O2: in no row of bile_acid_deltas.tsv


def test_cargo_list_comes_from_the_delta_table():
    assert len(dust_region.CARGO_DELTAS) >= 39
    for name in ("taurine", "glycine", "sulfate", "glucuronide", "ornithine (low confidence)", "tyrosine",
                 "hexosylation", "acetylation", "phosphorylation"):
        assert name in dust_region.CARGO_DELTAS, name
    assert dust_region.CARGO_TABLE["ornithine (low confidence)"]["low_confidence"]
    assert abs(dust_region.CARGO_DELTAS["taurine"] - 107.00410) < 1e-4


def test_tyrosine_conjugate_is_now_conjugated():
    result = dust_region.classify_precursor(CHOLIC_MH + 163.0633, "[M+H]+")
    assert result.status == "conjugated"
    assert ("C24oic(OH)3", "tyrosine") in {(m["core"], m["cargo"]) for m in result.matches}
    # the isobaric tetrahydroxy + phenylalanine reading is listed too (SKILL.md Step 2)
    assert ("C24oic(OH)4", "phenylalanine") in {(m["core"], m["cargo"]) for m in result.matches}


def test_unlisted_cargo_with_a_core_hint_is_conjugated_unlisted():
    mz = CHOLIC_MH + UNLISTED_RESIDUAL
    result = dust_region.classify_precursor(mz, "[M+H]+", core_hint=TRIHYDROXY_C24)
    assert result.status == "conjugated_unlisted" and not result.matches
    top = result.residual_candidates[0]
    assert top["core"] == "C24oic(OH)3" and abs(top["residual_da"] - UNLISTED_RESIDUAL) < 0.002
    assert "C8H15N3O2" in [f["formula"] for f in top["formulas"]]
    assert all(abs(f["err_mda"]) <= 3 for c in result.residual_candidates for f in c["formulas"])
    assert top["nearest_listed"] and "listed_pairs" in top
    serialized = json.loads(json.dumps(result.to_dict()))
    assert serialized["residual_candidates"] and serialized["core_hint"] == TRIHYDROXY_C24
    assessment = dust_region.analyze_dust(_spectrum({**_ring_peaks(7), 155.6: 5e3}, precursor=mz))
    actions = dust_region.apply_outlier_policy(assessment, result)
    assert [a["action"] for a in actions] == ["candidate_cargo_ion"]
    assert "not in references/bile_acid_deltas.tsv" in actions[0]["why"]


def test_unlisted_cargo_without_a_hint_lists_residuals_but_stays_unknown():
    mz = CHOLIC_MH + UNLISTED_RESIDUAL
    result = dust_region.classify_precursor(mz, "[M+H]+")
    assert result.status == "unknown"
    assert any(c["core"] == "C24oic(OH)3" for c in result.residual_candidates)
    assert {int(c["core"][1:3]) for c in result.residual_candidates} <= set(dust_region.NO_HINT_CORES)
    assessment = dust_region.analyze_dust(_spectrum({**_ring_peaks(7), 155.6: 5e3}, precursor=mz))
    assert [a["action"] for a in dust_region.apply_outlier_policy(assessment, result)] == ["unresolved"]


def test_prepass_passes_the_core_pair_as_hint_and_shows_the_residuals():
    mz = CHOLIC_MH + UNLISTED_RESIDUAL
    spectrum = _spectrum({**_ring_peaks(8), 337.2526: 5e3, 319.2420: 3e3, 155.6: 2e3}, precursor=mz)
    report = annotate_spectrum.annotate(spectrum, None, None)
    pclass = report["dust_region"]["precursor_class"]
    assert any(h["carbons"] == 24 and h["hydroxyls"] == 3 for h in pclass["core_hint"] or []), pclass["core_hint"]
    assert pclass["residual_candidates"]
    md = annotate_spectrum.render_markdown(report)
    assert "not in** `references/bile_acid_deltas.tsv`" in md and "Core hint" in md


def test_cho_cargo_matches_are_flagged_isobaric_and_never_silently_free():
    hexose = dust_region.classify_precursor(CHOLIC_MH + 162.0528, "[M+H]+")
    hex_match = [m for m in hexose.matches if m["cargo"] == "hexosylation"]
    assert hex_match and hex_match[0]["isobaric_with_free_acid"] and hex_match[0]["free_acid_reading"]
    assert hexose.isobaric_with_free_acid and hexose.status != "unconjugated"

    acetyl = dust_region.classify_precursor(CHOLIC_MH + 42.0106, "[M+H]+")
    assert acetyl.status == "ambiguous" and acetyl.isobaric_with_free_acid
    assert ("C24oic(OH)3", "acetylation") in {(m["core"], m["cargo"]) for m in acetyl.matches}
    assert any(m["cargo"] is None for m in acetyl.matches)
    assert acetyl.preferred is None
    # a trihydroxy C24 core pair favours the acetyl-cholic reading, recorded but not decided
    hinted = dust_region.classify_precursor(CHOLIC_MH + 42.0106, "[M+H]+", core_hint=TRIHYDROXY_C24)
    assert hinted.status == "ambiguous" and hinted.preferred == "conjugated"
    assert any(m["cargo"] is None for m in hinted.matches)


def test_outlier_excluded_as_leak_for_an_unconjugated_precursor():
    assessment = dust_region.analyze_dust(_spectrum({**_ring_peaks(7), 155.6: 5e3}))
    actions = dust_region.apply_outlier_policy(assessment, dust_region.classify_precursor(CHOLIC_MH, "[M+H]+"))
    assert [a["action"] for a in actions] == ["exclude_as_coeluting_leak"]


def test_outlier_kept_as_cargo_candidate_for_a_conjugated_precursor():
    assessment = dust_region.analyze_dust(_spectrum({**_ring_peaks(7), 155.6: 5e3}, precursor=TAUROCHOLIC_MH))
    actions = dust_region.apply_outlier_policy(assessment, dust_region.classify_precursor(TAUROCHOLIC_MH, "[M+H]+"))
    assert [a["action"] for a in actions] == ["candidate_cargo_ion"]
    assert "taurine" in actions[0]["why"]


def test_outlier_is_unresolved_when_the_precursor_class_is_unknown_or_ambiguous():
    assessment = dust_region.analyze_dust(_spectrum({**_ring_peaks(7), 155.6: 5e3}, precursor=300.0))
    for precursor_mz in (300.0, 390.3003):
        actions = dust_region.apply_outlier_policy(assessment, dust_region.classify_precursor(precursor_mz))
        assert [a["action"] for a in actions] == ["unresolved"]


def test_leak_cites_coeluting_features_when_given():
    assessment = dust_region.analyze_dust(_spectrum({**_ring_peaks(7), 155.6: 5e3}))
    features = [{"row_id": 9, "mz": 312.1, "rt_min": 4.5, "is_isf": True}]
    actions = dust_region.apply_outlier_policy(assessment, dust_region.classify_precursor(CHOLIC_MH, "[M+H]+"), features)
    assert actions[0]["possible_sources"] == features


# ==========================================================================
# Ammonium adduct
# ==========================================================================

def _ms1(peaks, scan=10):
    return _spectrum(peaks, precursor=None, scan=scan, rt_seconds=269.0, ms_level=1)


def test_ammonium_present_when_ion_form_says_precursor_is_the_adduct():
    result = adduct_context.assess_ammonium(CHOLIC_NH4, "positive", ion_form_adduct="[M+NH4]+")
    assert result.state == "present" and result.confidence == "tentative"


def test_ammonium_present_via_ms1_partner():
    ms1 = _ms1({CHOLIC_MH: 1e6, CHOLIC_MH + NH3_SHIFT: 2e5})
    result = adduct_context.assess_ammonium(CHOLIC_MH, "positive", ms1=ms1)
    assert result.state == "present"
    assert any(e["source"] == "MS1" for e in result.evidence)


def test_ammonium_absent_only_when_the_data_could_have_shown_it():
    searchable = adduct_context.assess_ammonium(CHOLIC_MH, "positive", ms1=_ms1({CHOLIC_MH: 1e6}))
    assert searchable.state == "absent" and searchable.informative is True
    assert "blocked" in searchable.inference and searchable.confidence == "tentative"
    assert any("mobile-phase ammonium not stated" in c for c in searchable.caveats)


def test_ammonium_not_assessable_without_ms1_or_feature_table():
    result = adduct_context.assess_ammonium(CHOLIC_MH, "positive")
    assert result.state == "not_assessable" and result.informative is None
    assert "infer" in result.inference.lower() or "nothing" in result.inference.lower()


def test_ammonium_not_assessable_when_ms1_lacks_the_precursor():
    """An MS1 that never shows the precursor cannot show its adducts either."""
    result = adduct_context.assess_ammonium(CHOLIC_MH, "positive", ms1=_ms1({500.0: 1e6}))
    assert result.state == "not_assessable"


def test_ammonium_absence_is_not_informative_when_mobile_phase_has_no_ammonium():
    result = adduct_context.assess_ammonium(CHOLIC_MH, "positive", ms1=_ms1({CHOLIC_MH: 1e6}),
                                            mobile_phase_ammonium="no")
    assert result.state == "absent" and result.informative is False
    assert result.confidence is None and "NOT informative" in result.inference


def test_ammonium_confirmed_mobile_phase_removes_the_caveat():
    result = adduct_context.assess_ammonium(CHOLIC_MH, "positive", ms1=_ms1({CHOLIC_MH: 1e6}),
                                            mobile_phase_ammonium="yes")
    assert result.state == "absent" and not any("mobile-phase" in c for c in result.caveats)


def test_ammonium_lower_partner_only_is_ambiguous_not_present():
    ms1 = _ms1({CHOLIC_NH4: 1e6, CHOLIC_NH4 - NH3_SHIFT: 3e5})
    result = adduct_context.assess_ammonium(CHOLIC_NH4, "positive", ms1=ms1)
    assert result.state == "ambiguous"


def test_ammonium_is_positive_mode_only():
    result = adduct_context.assess_ammonium(CHOLIC_MH, "negative", ms1=_ms1({CHOLIC_MH: 1e6}))
    assert result.state == "not_applicable"


def test_ammonium_from_feature_table_partner_and_area_ratio():
    with tempfile.TemporaryDirectory() as tmp:
        quant = gnps2_io.load_quant_table(_quant_file(tmp))
    result = adduct_context.assess_ammonium(CHOLIC_MH, "positive", quant=quant, feature_id=1, rt_seconds=270.0)
    assert result.state == "present"
    assert result.area_ratio["samples_with_both"] == 2            # S3 has no precursor area
    assert abs(result.area_ratio["ratio"] - (1700 / 3000)) < 1e-3


def test_ammonium_uses_the_feature_tables_ion_identity_label():
    with tempfile.TemporaryDirectory() as tmp:
        quant = gnps2_io.load_quant_table(_quant_file(tmp))
    result = adduct_context.assess_ammonium(CHOLIC_NH4, "positive", quant=quant, feature_id=2, rt_seconds=270.0)
    assert result.state == "present"
    assert any("labelled [M+NH4]+" in e["detail"] for e in result.evidence)


def test_ammonium_absent_from_feature_table_when_no_partner():
    with tempfile.TemporaryDirectory() as tmp:
        quant = gnps2_io.load_quant_table(_quant_file(tmp, rows=[(1, CHOLIC_MH, 4.5, 5, "[M+H]+", (1, 1, 1)),
                                                                 (3, 300.1, 2.0, "", "", (1, 1, 1))]))
    result = adduct_context.assess_ammonium(CHOLIC_MH, "positive", quant=quant, feature_id=1)
    assert result.state == "absent"
    assert "feature table" in result.searched["quant"] or "searchable" in result.searched["quant"]


def test_ammonium_not_assessable_when_the_precursors_own_feature_is_missing():
    with tempfile.TemporaryDirectory() as tmp:
        quant = gnps2_io.load_quant_table(_quant_file(tmp))
    result = adduct_context.assess_ammonium(555.5555, "positive", quant=quant, rt_seconds=270.0)
    assert result.state == "not_assessable"


# ==========================================================================
# GNPS2 input parsing
# ==========================================================================

def test_adduct_labels_are_normalized_to_one_spelling():
    n = gnps2_io.normalize_adduct
    assert n("[M+NH3+H]1+") == "[M+NH4]+" == n("[M+NH4]+") == n("[M+H+NH3]+")
    assert n("[M+H]1+") == "[M+H]+" and n("[M+2H]2+") == "[M+2H]2+" and n("[M-H]1-") == "[M-H]-"
    assert n("N/A") is None and n("") is None and n(None) is None
    assert gnps2_io.is_ammonium_adduct("[M+NH3+H]1+") and not gnps2_io.is_ammonium_adduct("[M+H]+")


def test_quant_table_loads_mzmine_columns_and_areas():
    with tempfile.TemporaryDirectory() as tmp:
        quant = gnps2_io.load_quant_table(_quant_file(tmp))
    assert len(quant) == 3 and quant.sample_names == ["S1.mzML", "S2.mzML", "S3.mzML"]
    row = quant.by_id(2)
    assert row.best_ion == "[M+NH4]+" and row.correlation_group == "5" and abs(row.rt_min - 4.5) < 1e-9
    assert list(quant.areas_for(2)) == [500, 1000, 200] and row.total_area == 1700


def test_quant_table_find_and_coelution():
    with tempfile.TemporaryDirectory() as tmp:
        quant = gnps2_io.load_quant_table(_quant_file(tmp))
    assert [r.row_id for r in quant.find(CHOLIC_MH, 4.5)] == [1]
    assert quant.find(CHOLIC_MH, 9.0) == []                               # wrong RT
    assert [r.row_id for r in quant.coeluting_with(quant.by_id(1))] == [2]


def test_quant_table_reads_the_aligned_features_layout_too():
    header = "row ID,row m/z,row retention time,adduct,parent_mass,is_isf,isf_parent_id,S1.mzML Peak area"
    text = header + "\n1,476.3058,2.468,[M+NH3+H]1+,458.2719,false,,10\n2,300.1,2.5,[M+H]1+,299.1,true,1,5\n"
    with tempfile.TemporaryDirectory() as tmp:
        quant = gnps2_io.load_quant_table(_write(tmp, "aligned.csv", text))
    assert quant.by_id(1).best_ion == "[M+NH4]+" and quant.by_id(1).neutral_mass == 458.2719
    assert quant.by_id(2).is_isf is True and quant.by_id(2).isf_parent_id == 1


def test_quant_table_missing_columns_raises_a_useful_error():
    with tempfile.TemporaryDirectory() as tmp:
        message = _raises(gnps2_io.InputFormatError, gnps2_io.load_quant_table,
                          _write(tmp, "bad.csv", "id,foo,bar\n1,2,3\n"))
    assert "row m/z" in message and "row retention time" in message


def test_quant_table_non_numeric_row_names_the_line():
    with tempfile.TemporaryDirectory() as tmp:
        message = _raises(gnps2_io.InputFormatError, gnps2_io.load_quant_table,
                          _write(tmp, "bad.csv", "row ID,row m/z,row retention time\n1,abc,2.0\n"))
    assert "line 2" in message


def test_library_hits_parse_gnps2_layout_and_sort_by_cosine():
    with tempfile.TemporaryDirectory() as tmp:
        hits = gnps2_io.load_library_hits(_library_file(tmp))
    assert set(hits) == {1, 2}
    assert [h.name for h in hits[1]] == ["Candidate PEG (N:10)", "Spectral Match to Cholic acid from NIST14"]
    assert hits[2][0].adduct == "[M+NH4]+"                                 # [M+NH3+H]+ normalized
    assert hits[1][0].cosine == 0.97 and hits[1][0].matched_peaks == 20 and hits[1][0].spectrum_id == "mzspec:X:2"


def test_library_hits_parse_the_legacy_gnps_layout():
    with tempfile.TemporaryDirectory() as tmp:
        hits = gnps2_io.load_library_hits(_library_file(tmp, legacy=True))
    assert hits[1][0].name == "Cholic Acid" and hits[1][0].cosine == 0.95
    assert hits[1][0].adduct == "[M+H]+" and hits[1][0].smiles is None      # N/A -> None


def test_library_hits_without_a_name_or_query_column_raise():
    with tempfile.TemporaryDirectory() as tmp:
        message = _raises(gnps2_io.InputFormatError, gnps2_io.load_library_hits,
                          _write(tmp, "bad.tsv", "a\tb\n1\t2\n"))
    assert "library-match table" in message


def test_graphml_nodes_edges_and_library_columns():
    with tempfile.TemporaryDirectory() as tmp:
        network = gnps2_io.load_graphml(_graphml_file(tmp))
    assert len(network.nodes) == 4 and len(network.edges) == 3
    node = network.node(2)
    assert node.best_ion == "[M+NH4]+" and node.component == 7 and abs(node.rt_min - 4.5) < 1e-9
    assert network.component_size(1) == 3
    assert [(n.node_id, e.cosine) for n, e in network.neighbors(1)] == [("2", 0.93), ("4", 0.91)]
    hit = network.library_hit(1)
    assert hit.name == "Cholic Acid" and hit.cosine == 0.95 and hit.source == "graphml"
    assert network.library_hit(2) is None                                    # N/A -> no library match


def test_graphml_focus_keeps_only_the_focus_component_edges():
    # node 3 is alone in component 8; its one edge (to node 4, component 7) is kept, component 7's are not
    with tempfile.TemporaryDirectory() as tmp:
        network = gnps2_io.load_graphml(_graphml_file(tmp), focus_ids=[3])
    assert len(network.nodes) == 4 and len(network.edges) == 1 and network.edges_filtered is True
    assert network.focus_scope == "component"


def test_graphml_that_is_not_xml_raises():
    with tempfile.TemporaryDirectory() as tmp:
        message = _raises(gnps2_io.InputFormatError, gnps2_io.load_graphml,
                          _write(tmp, "bad.graphml", "this is not xml"))
    assert "not valid GraphML" in message


# ==========================================================================
# Joining the spectrum to the GNPS2 inputs
# ==========================================================================

def test_resolve_feature_by_precursor_and_rt():
    with tempfile.TemporaryDirectory() as tmp:
        quant = gnps2_io.load_quant_table(_quant_file(tmp))
    result = gnps2_io.resolve_feature(CHOLIC_MH, 270.0, quant=quant)
    assert result.status == "matched" and result.feature_id == 1 and "m/z + RT" in result.method


def test_resolve_feature_ambiguity_is_reported_not_resolved():
    rows = [(1, CHOLIC_MH, 4.50, 5, "", (1, 1, 1)), (7, CHOLIC_MH + 0.004, 4.52, 6, "", (1, 1, 1))]
    with tempfile.TemporaryDirectory() as tmp:
        quant = gnps2_io.load_quant_table(_quant_file(tmp, rows))
    result = gnps2_io.resolve_feature(CHOLIC_MH, 270.0, quant=quant)
    assert result.status == "ambiguous" and result.feature_id is None
    assert {c["row_id"] for c in result.candidates} == {1, 7}


def test_resolve_feature_not_found_and_explicit_and_no_inputs():
    with tempfile.TemporaryDirectory() as tmp:
        quant = gnps2_io.load_quant_table(_quant_file(tmp))
    assert gnps2_io.resolve_feature(777.7, 100.0, quant=quant).status == "not_found"
    assert gnps2_io.resolve_feature(None, None, quant=quant).status == "not_found"
    explicit = gnps2_io.resolve_feature(1.0, None, quant=quant, feature_id=2)
    assert explicit.status == "matched" and explicit.feature_id == 2
    assert gnps2_io.resolve_feature(CHOLIC_MH, 270.0).status == "no_inputs"


def test_resolve_feature_uses_the_network_when_there_is_no_quant_table():
    with tempfile.TemporaryDirectory() as tmp:
        network = gnps2_io.load_graphml(_graphml_file(tmp))
    result = gnps2_io.resolve_feature(CHOLIC_NH4, 270.0, network=network)
    assert result.status == "matched" and result.feature_id == 2 and "network" in result.method


def test_mgf_scan_is_trusted_as_a_feature_id_only_when_the_mz_agrees():
    with tempfile.TemporaryDirectory() as tmp:
        quant = gnps2_io.load_quant_table(_quant_file(tmp))
    good = gnps2_io.resolve_feature(CHOLIC_MH, None, quant=quant, mgf_scan=1)
    assert good.status == "matched" and good.method == "MGF scan = feature id"
    # scan 2 is a different m/z: the scan number must NOT be trusted; falls back to m/z (+RT unknown)
    bad = gnps2_io.resolve_feature(CHOLIC_MH, None, quant=quant, mgf_scan=2)
    assert bad.method != "MGF scan = feature id" and bad.feature_id == 1


def test_library_hits_only_needs_an_explicit_feature_id():
    result = gnps2_io.resolve_feature(CHOLIC_MH, 270.0, library_hits={1: []})
    assert result.status == "not_found" and "--feature-id" in result.detail


# ==========================================================================
# Library reconciliation -- a library match is a hypothesis
# ==========================================================================

def test_reconciliation_table():
    r = gnps2_context._reconcile
    assert r(verdict_mod.BILE_ACID, True)[0] == "class_consistent"
    assert r(verdict_mod.BILE_ACID_LIKE_DUST_ONLY, True)[0] == "class_consistent"
    assert r(verdict_mod.BILE_ACID, False)[0] == "conflict_library_not_bile_acid"
    assert r(verdict_mod.NOT_CONSISTENT, True)[0] == "conflict_library_claims_bile_acid"
    assert r(verdict_mod.NOT_CONSISTENT, False)[0] == "agree_not_bile_acid"
    assert r(verdict_mod.UNRESOLVED, True)[0] == "cannot_reconcile"
    assert r(verdict_mod.BILE_ACID, None)[0] == "no_library_name"


def test_library_name_heuristic_does_not_flag_phospholipids_or_cholesterol():
    f = gnps2_context.name_suggests_bile_acid
    assert f("Spectral Match to Cholic acid from NIST14") and f("Glycochenodeoxycholic acid")
    assert f("Candidate Trihydroxylated bile acid (delta mass -18.01)") and f("TCDCA")
    assert not f("PC(16:0/18:1) phosphocholine") and not f("Cholesterol") and not f("Candidate PEG (N:10)")
    assert not f("Choline") and f(None) is None


def test_a_high_library_cosine_never_changes_the_verdict_or_tier():
    """The policy that matters: a 0.99 'Cholic acid' hit cannot rescue a not-consistent spectrum."""
    fake = verdict_mod.Verdict(label=verdict_mod.NOT_CONSISTENT, max_tier="unresolved", reason="test")
    spectrum = _spectrum({100.0: 1e5, 700.0: 1e4}, precursor=800.0)
    with tempfile.TemporaryDirectory() as tmp:
        text = _library_file(tmp)
        lines = open(text).read().splitlines()
        lines[1] = lines[1].replace("0.91", "0.99")
        open(text, "w").write("\n".join(lines) + "\n")
        inputs = gnps2_context.GNPS2Inputs(library_hits=gnps2_io.load_library_hits(text), feature_id=1)
    context = gnps2_context.build_gnps2_context(inputs, spectrum, fake)
    top = context["library"]["hits"][0]
    assert top["reconciliation"] == "conflict_library_claims_bile_acid" or top["name"].startswith("Candidate PEG")
    claims = [h for h in context["library"]["hits"] if h["name_suggests_bile_acid"]]
    assert claims and claims[0]["reconciliation"] == "conflict_library_claims_bile_acid"
    assert context["library"]["skill_verdict"] == verdict_mod.NOT_CONSISTENT
    assert fake.label == verdict_mod.NOT_CONSISTENT and fake.max_tier == "unresolved"
    assert "never raises a confidence tier" in context["library"]["policy"]


def test_library_conflict_is_recorded_for_a_high_scoring_peg():
    fake = verdict_mod.Verdict(label=verdict_mod.BILE_ACID, max_tier="probable", reason="test")
    spectrum = _spectrum(_ring_peaks(8))
    with tempfile.TemporaryDirectory() as tmp:
        inputs = gnps2_context.GNPS2Inputs(library_hits=gnps2_io.load_library_hits(_library_file(tmp)), feature_id=1)
    context = gnps2_context.build_gnps2_context(inputs, spectrum, fake)
    peg = next(h for h in context["library"]["hits"] if "PEG" in h["name"])
    assert peg["cosine"] == 0.97 and peg["reconciliation"] == "conflict_library_not_bile_acid"


def test_build_context_reports_what_was_not_supplied_and_not_resolved():
    fake = verdict_mod.Verdict(label=verdict_mod.UNRESOLVED, max_tier="unresolved", reason="x")
    assert gnps2_context.build_gnps2_context(gnps2_context.GNPS2Inputs(), _spectrum({}), fake) == {"supplied": False}
    with tempfile.TemporaryDirectory() as tmp:
        quant = gnps2_io.load_quant_table(_quant_file(tmp))
    context = gnps2_context.build_gnps2_context(
        gnps2_context.GNPS2Inputs(quant=quant), _spectrum({}, precursor=777.7), fake)
    assert context["feature_resolution"]["status"] == "not_found" and "quant" not in context


# ==========================================================================
# End to end
# ==========================================================================

def _pair_spectrum(polarity="positive"):
    peaks = {339.2682: 5e4, 321.2577: 5e4, 999.0: 1e5, **_ring_peaks(15)}
    return _spectrum(peaks, precursor=CHOLIC_MH, polarity=polarity)


def test_annotate_with_all_three_gnps2_inputs():
    with tempfile.TemporaryDirectory() as tmp:
        inputs = gnps2_context.GNPS2Inputs(
            quant=gnps2_io.load_quant_table(_quant_file(tmp)),
            library_hits=gnps2_io.load_library_hits(_library_file(tmp)),
            network=gnps2_io.load_graphml(_graphml_file(tmp)))
    report = annotate_spectrum.annotate(_pair_spectrum(), gnps2=inputs)
    ctx = report["gnps2"]
    assert ctx["supplied"] and ctx["feature_resolution"]["feature_id"] == 1
    assert ctx["quant"]["samples_detected"] == 2 and ctx["quant"]["n_coeluting_features"] == 1
    assert ctx["network"]["component_size"] == 3 and ctx["network"]["neighbours"][0]["node_id"] == "2"
    assert {h["name"] for h in ctx["library"]["hits"]} >= {"Candidate PEG (N:10)"}
    assert report["ammonium_adduct"]["state"] == "present"
    assert report["dust_region"]["ring_ion_count"] == 15 and report["dust_region"]["passes"] is True
    assert report["dust_region"]["precursor_class"]["adduct_source"] == "feature-table ion-identity annotation"
    text = annotate_spectrum.render_markdown(report)
    for heading in ("## Bile-acid consistency", "## Dust region", "## Ammonium adduct", "## GNPS2 context"):
        assert heading in text


def test_annotate_without_gnps2_inputs_is_unchanged_in_shape():
    report = annotate_spectrum.annotate(_pair_spectrum())
    assert report["gnps2"] == {"supplied": False}
    assert report["ammonium_adduct"]["state"] == "not_assessable"
    assert "## GNPS2 context" not in annotate_spectrum.render_markdown(report)


def test_negative_mode_is_gated_end_to_end():
    report = annotate_spectrum.annotate(_pair_spectrum(polarity="negative"))
    verdict = report["bile_acid_verdict"]
    assert verdict["label"] == verdict_mod.UNRESOLVED and verdict["max_tier"] == "tentative"
    assert "No positive-mode-derived rule applies" in verdict["message"]
    assert report["dust_region"]["applicable"] is False
    assert report["ammonium_adduct"]["state"] == "not_applicable"
    assert any("negative-mode" in n or "negative" in n for n in report["unresolved"])


def test_cap_tier_never_exceeds_the_verdict_ceiling():
    v = verdict_mod.Verdict(label=verdict_mod.BILE_ACID_LIKE_DUST_ONLY, max_tier="tentative", reason="")
    assert verdict_mod.cap_tier("confirmed", v) == "tentative"
    assert verdict_mod.cap_tier("unresolved", v) == "unresolved"
    assert verdict_mod.cap_tier("tentative", v) == "tentative"


def test_cli_accepts_the_gnps2_flags_and_reports_bad_files_cleanly():
    with tempfile.TemporaryDirectory() as tmp:
        peaks = os.path.join(tmp, "peaks.tsv")
        spectrum = _pair_spectrum()
        with open(peaks, "w") as handle:
            handle.write("mz\tintensity\n" + "\n".join(f"{m}\t{i}" for m, i in zip(spectrum.mz, spectrum.intensity)) + "\n")
        out = os.path.join(tmp, "report.json")
        code = annotate_spectrum.main(["--peaks", peaks, "--precursor", str(CHOLIC_MH), "--polarity", "positive",
                                       "--quant", _quant_file(tmp), "--library-hits", _library_file(tmp),
                                       "--graphml", _graphml_file(tmp), "--feature-id", "1",
                                       "--mobile-phase-ammonium", "yes", "--json", out])
        assert code == 0
        report = json.load(open(out))
        assert report["gnps2"]["feature_resolution"]["method"] == "explicit feature id"
        assert report["gnps2"]["network"]["edges_filtered_to_focus"] is True
        bad = annotate_spectrum.main(["--peaks", peaks, "--precursor", str(CHOLIC_MH),
                                      "--quant", _write(tmp, "bad.csv", "x,y\n1,2\n")])
        assert bad == 2


# ==========================================================================
# Acceptance spec for the verdict matrix (fails until decide_verdict is implemented)
# ==========================================================================

def _dust(passes):
    return passes


def test_verdict_matrix_pair_present_and_dust_passes():
    v = verdict_mod.decide_verdict(pair_present=True, dust_passes=True)
    assert v.label == verdict_mod.BILE_ACID
    assert v.max_tier in ("probable", "confirmed")


def test_verdict_matrix_pair_present_dust_absent_is_still_a_bile_acid():
    v = verdict_mod.decide_verdict(pair_present=True, dust_passes=False)
    assert v.label == verdict_mod.BILE_ACID
    assert v.max_tier != "unresolved"
    assert "dust" in v.reason.lower()


def test_verdict_matrix_dust_only_is_tentative_and_requires_the_confound_checks():
    v = verdict_mod.decide_verdict(pair_present=False, dust_passes=True)
    assert v.label == verdict_mod.BILE_ACID_LIKE_DUST_ONLY
    assert v.max_tier == "tentative"
    assert any("alcohol" in check.lower() for check in v.required_checks)


def test_verdict_matrix_neither_uses_the_exact_wording_and_proposes_nothing():
    v = verdict_mod.decide_verdict(pair_present=False, dust_passes=False)
    assert v.label == verdict_mod.NOT_CONSISTENT
    assert v.message == "The data are not consistent with anything we know about bile acids at the moment."
    assert v.max_tier == "unresolved"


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
            print(f"FAIL  {name}: {type(exc).__name__}: {exc}")

    print(f"\n{len(tests) - len(failures)}/{len(tests)} passed")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(_main())


# --- §5a candidate ranking [Specialist heuristic -- Revision-2026-10-12] -------------

def test_free_acid_candidates_disfavoured_when_absent_and_mobile_phase_unknown():
    result = adduct_context.assess_ammonium(CHOLIC_MH, "positive", ms1=_ms1({CHOLIC_MH: 1e6}))
    assert result.free_acid_candidates == "disfavoured"
    assert "free carboxylic acid" in result.inference


def test_free_acid_candidates_ruled_out_when_absent_and_ammonium_in_mobile_phase():
    result = adduct_context.assess_ammonium(CHOLIC_MH, "positive", ms1=_ms1({CHOLIC_MH: 1e6}),
                                            mobile_phase_ammonium="yes")
    assert result.free_acid_candidates == "ruled_out"


def test_free_acid_candidates_favoured_when_adduct_present():
    ms1 = _ms1({CHOLIC_MH: 1e6, CHOLIC_MH + NH3_SHIFT: 2e5})
    result = adduct_context.assess_ammonium(CHOLIC_MH, "positive", ms1=ms1)
    assert result.free_acid_candidates == "favoured"


def test_free_acid_candidates_untouched_when_absence_uninformative_or_unassessable():
    no_nh4 = adduct_context.assess_ammonium(CHOLIC_MH, "positive", ms1=_ms1({CHOLIC_MH: 1e6}),
                                            mobile_phase_ammonium="no")
    blind = adduct_context.assess_ammonium(CHOLIC_MH, "positive")
    assert no_nh4.free_acid_candidates == "not_affected"
    assert blind.free_acid_candidates == "not_affected"


# --- report reviewers, Oct 12 2026 ------------------------------------------------------

def test_unstated_mobile_phase_is_assumed_to_contain_ammonium():
    result = adduct_context.assess_ammonium(CHOLIC_MH, "positive", ms1=_ms1({CHOLIC_MH: 1e6}))
    assert result.informative is True and result.free_acid_candidates == "disfavoured"
    assert any("assumed present" in c for c in result.caveats)


def _absent():
    return adduct_context.assess_ammonium(CHOLIC_MH, "positive", ms1=_ms1({CHOLIC_MH: 1e6}))


def _present():
    return adduct_context.assess_ammonium(CHOLIC_MH, "positive",
                                          ms1=_ms1({CHOLIC_MH: 1e6, CHOLIC_MH + NH3_SHIFT: 2e5}))


def test_consistency_flags_absent_adduct_with_free_acid_sulfate_or_phosphate():
    for group in ("free_carboxylate", "sulfate", "phosphate"):
        assert adduct_context.ammonium_consistency(_absent(), [group])["status"] == "flag"


def test_consistency_only_notes_a_taurine_conjugate_without_adduct():
    result = adduct_context.ammonium_consistency(_absent(), ["taurine"])
    assert result["status"] == "note" and "Notebook p.24" in result["message"]


def test_consistency_flags_present_adduct_when_everything_is_blocked():
    assert adduct_context.ammonium_consistency(_present(), [])["status"] == "flag"
    assert adduct_context.ammonium_consistency(_present(), ["taurine"])["status"] == "consistent"
    assert adduct_context.ammonium_consistency(_absent(), [])["status"] == "consistent"


def test_consistency_is_silent_when_the_ammonium_result_is_not_informative():
    no_nh4 = adduct_context.assess_ammonium(CHOLIC_MH, "positive", ms1=_ms1({CHOLIC_MH: 1e6}),
                                            mobile_phase_ammonium="no")
    blind = adduct_context.assess_ammonium(CHOLIC_MH, "positive")
    assert adduct_context.ammonium_consistency(no_nh4, ["free_carboxylate"])["status"] == "not_applicable"
    assert adduct_context.ammonium_consistency(blind, ["free_carboxylate"])["status"] == "not_applicable"


def test_low_collision_energy_still_evaluates_the_dust_and_adds_a_caveat():
    spectrum = _spectrum({**_ring_peaks(8), 337.2526: 5e3, 319.2420: 3e3})
    spectrum.collision_energy = 35.0
    assessment = dust_region.analyze_dust(spectrum)
    assert assessment.applicable and assessment.ring_count >= 7
    report = annotate_spectrum.annotate(spectrum, None, None)
    assert report["dust_region"]["applicable"]
    assert any("below the NCE ~44-45" in n and "still evaluated" in n for n in report["unresolved"])
