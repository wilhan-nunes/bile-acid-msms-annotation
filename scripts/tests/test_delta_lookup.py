#!/usr/bin/env python3
"""Tests for scripts/delta_lookup.py and the delta tables it reads (network path only).

Checks references/bile_acid_deltas.tsv (formula vs mass), the merge of the four sources, the
reverse/mirror handling, and hypothesis mode against a hand-built analog table. Run with pytest
or directly: `python3 tests/test_delta_lookup.py`.
"""

from __future__ import annotations

import csv
import io
import os
import sys
from contextlib import redirect_stdout

SCRIPTS = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, SCRIPTS)

import delta_lookup as dl


def _tables(c: list) -> list:
    return [x["table"] for x in c]


def test_every_bile_acid_row_mass_matches_its_formula():
    rows = list(csv.DictReader(open(dl.BILE_ACID_TSV, encoding="utf-8"), delimiter="\t"))
    assert len(rows) >= 40
    for r in rows:
        assert abs(dl.formula_mass(r["formula"]) - float(r["delta_theo"])) < 1e-5, r["name"]
        assert r["source"] and r["kind"], r["name"]


def test_all_four_sources_are_present():
    assert all(dl.sources_available().values()), dl.sources_available()


def test_sulfation_is_named_by_the_skill_layer_and_the_suspect_table():
    c = dl.lookup(79.9568)
    assert _tables(c)[0] == "bile_acid" and c[0]["formula"] == "+SO3" and not c[0]["reverse"]
    observed = [x for x in c if x["table"] == "observed"]
    assert observed and observed[0]["count"] == 625 and "Sulfonation" in observed[0]["rationale"]
    assert all(x["source"] == dl.BITTREMIEUX for x in observed)
    # phosphorylation is 0.0095 Da away: outside a 0.005 Da window
    assert not any("phosphorylation" == x["rationale"] for x in c)


def test_a_loss_reads_as_the_reverse_with_a_flipped_formula():
    c = dl.lookup(-79.9568)
    skill = [x for x in c if x["table"] == "bile_acid"][0]
    assert skill["reverse"] and skill["formula"] == "-SO3" and skill["delta_theo"] < 0
    assert any(x["table"] == "observed" and x["delta_theo"] == -79.957 for x in c)


def test_taurine_is_named_although_the_suspect_table_gives_no_rationale():
    c = dl.lookup(107.0041)
    assert c[0]["table"] == "bile_acid" and c[0]["rationale"] == "taurine conjugation"
    observed = [x for x in c if x["table"] == "observed"]
    assert observed and observed[0]["status"] == "none"


def test_mirror_is_opt_in_for_the_signed_observed_table():
    plain = [x for x in dl.lookup(107.0041) if x["table"] == "observed"]
    assert all(x["delta_theo"] > 0 for x in plain)
    assert not [x for x in dl.lookup(-107.0041) if x["table"] == "observed"]
    mirrored = [x for x in dl.lookup(-107.0041, mirror_observed=True) if x["table"] == "observed"]
    assert mirrored and mirrored[0]["reverse"] and "opposite sign" in mirrored[0]["note"]


def test_flip_formula_and_formula_mass():
    assert dl.flip_formula("+O -S") == "-O +S"
    assert dl.flip_formula("+C2H3NO") == "-C2H3NO"
    assert abs(dl.formula_mass("SO3") - 79.95681) < 1e-5
    assert abs(dl.formula_mass("+C4H10N2 -O") - 70.08948) < 1e-5


def test_peptide_residue_swaps_are_kept_out_of_the_label():
    c = [x for x in dl.lookup(-14.0157) if x["table"] == "observed"][0]
    label = dl.candidate_label(c)
    assert "AA substitution only (peptides)" in label and "A>G" not in label


def test_hypothesis_names_formulas_and_masses_resolve():
    assert dl.resolve_hypothesis("sulfation")["formula"] == "+SO3"
    assert dl.resolve_hypothesis("SO3")["label"] == "sulfation"
    assert dl.resolve_hypothesis("tauro")["label"] == "taurine conjugation"
    assert abs(dl.resolve_hypothesis("C6H8O6")["mass"] - 176.0321) < 1e-4
    assert dl.resolve_hypothesis("-79.9568")["mass"] == 79.9568
    try:
        dl.resolve_hypothesis("not a modification")
    except ValueError as exc:
        assert "cannot read hypothesis" in str(exc)
    else:
        raise AssertionError("an unreadable hypothesis must raise")


def _hop(a, b, delta, sign="known"):
    return {"from": a, "to": b, "delta": delta, "sign": sign}


def _prepass(rows, computed=True):
    analogs = {"computed": computed, "rows": rows, "reason": "test reason"}
    return {"gnps2": {"supplied": True, "network": {"available": True, "analogs": analogs}}}


ROWS = [
    {"id": "N1", "node_id": "2", "library_name": "Cholic acid", "hops": 1, "delta": 79.9568,
     "delta_sign": "known", "path_hops": [_hop("1", "2", 79.9568)]},
    {"id": "N2", "node_id": "3", "library_name": None, "hops": 2, "delta": 95.9517,
     "delta_sign": "known", "path_hops": [_hop("1", "2", 79.9568), _hop("2", "3", 15.9949)]},
    {"id": "N3", "node_id": "4", "library_name": None, "hops": 3, "delta": 111.9466,
     "delta_sign": "known", "path_hops": [_hop("1", "2", 79.9568), _hop("2", "3", 15.9949),
                                          _hop("3", "4", 15.9949)]},
]


def test_hypothesis_matches_totals_and_reports_each_far_hop_once():
    result = dl.check_hypothesis("sulfation", _prepass(ROWS))
    assert result["checked"] and [m["id"] for m in result["matches"]] == ["N1"]
    assert result["matches"][0]["reading"] == "query = Cholic acid + sulfation"
    oxy = dl.check_hypothesis("O", _prepass(ROWS))
    hops = [m for m in oxy["matches"] if m["where"] != "total"]
    assert {m["hop"] for m in hops} == {"2 -> 3", "3 -> 4"}
    assert [m for m in hops if m["hop"] == "2 -> 3"][0]["on_paths_to"] == ["N2", "N3"]


def test_hypothesis_miss_is_explicit():
    result = dl.check_hypothesis("glucuronidation", _prepass(ROWS))
    assert result["checked"] and not result["matches"]
    assert result["message"].startswith("no network difference matches glucuronidation")


def test_hypothesis_with_unknown_sign_checks_both_directions():
    rows = [{"id": "N1", "node_id": "2", "library_name": None, "hops": 1, "delta": 79.9568,
             "delta_sign": "unknown", "path_hops": [_hop("1", "2", 79.9568, "unknown")]}]
    match = dl.check_hypothesis("SO3", _prepass(rows))["matches"]
    assert len(match) == 2 and not any(m["sign_known"] for m in match)


def test_hypothesis_without_a_graphml_checks_nothing():
    assert dl.check_hypothesis("SO3", {"gnps2": {"supplied": False}})["checked"] is False
    result = dl.check_hypothesis("SO3", _prepass([], computed=False))
    assert result["checked"] is False and result["reason"] == "test reason"


def test_cli_lookup_prints_every_source():
    out = io.StringIO()
    with redirect_stdout(out):
        assert dl.main(["79.9568", "--max", "5"]) == 0
    text = out.getvalue()
    assert "[skill]" in text and "[Bittremieux2023]" in text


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
