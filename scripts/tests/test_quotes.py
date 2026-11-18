#!/usr/bin/env python3
"""Tests for the specialist quote bank (references/specialist_quotes.json, scripts/specialist_quotes.py).

Run with `pytest`, or directly: `python3 tests/test_quotes.py`. Needs only jinja2.

What is load-bearing here: every quote is the specialist's own words, word for word as a
reference file records them, so the report never puts invented speech in quotation marks; and
the evidence rows carry those words with their transcript/notebook tags, as the earlier reports did.
"""

from __future__ import annotations

import copy
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.dirname(HERE)
REFERENCES = os.path.join(os.path.dirname(SCRIPTS), "references")
sys.path.insert(0, SCRIPTS)
sys.path.insert(0, os.path.join(SCRIPTS, "report_template"))

import render_report  # noqa: E402
import specialist_quotes  # noqa: E402

EXAMPLE = os.path.join(SCRIPTS, "report_template", "example_context.json")


def _norm(text: str) -> str:
    text = text.replace("“", '"').replace("”", '"').replace("’", "'").replace("‘", "'")
    return " ".join(text.split())


def _example() -> dict:
    with open(EXAMPLE, encoding="utf-8") as fh:
        return json.load(fh)


def test_every_quote_is_verbatim_in_its_reference_file():
    for qid, q in specialist_quotes.load().items():
        path = os.path.join(REFERENCES, q["ref"])
        with open(path, encoding="utf-8") as fh:
            assert _norm(q["quote"]) in _norm(fh.read()), f"{qid}: quote not found in {q['ref']}"


def test_every_tag_is_bracketed_and_every_entry_attaches_somehow_or_by_id():
    for qid, q in specialist_quotes.load().items():
        assert q["tags"] and all(re.fullmatch(r"\[[^\[\]]+\]", t) for t in q["tags"]), qid
        if q.get("ions") or q.get("kind"):
            assert set(q["tables"]) <= {"confirmatory", "exclusionary"}, qid


def test_taurine_row_gets_quote_and_tags():
    row = {"id": "C1", "role": "cargo", "mz": "126.0219", "pct_base": "40", "interpretation": "Taurine cargo",
           "source": "conjugate_fragments.md"}
    specialist_quotes.attach(row, "confirmatory")
    assert row["quote_ids"] == ["taurine_126"]
    assert row["interpretation"] == "Taurine cargo — “a dead giveaway... when you see that, that's a natural bile acid.”"
    assert "[Notebook p.16]" in row["source"] and "[Transcript-STE004/UCSD9]" in row["source"]


def test_attach_is_idempotent_and_respects_text_already_quoted():
    row = {"id": "C4", "role": "cargo", "mz": "126.0220", "pct_base": "28.96",
           "interpretation": "Taurine cargo — “a dead giveaway”",
           "source": "conjugate_fragments.md — [Notebook p.16], [Transcript-STE004/UCSD9]"}
    before = copy.deepcopy(row)
    specialist_quotes.attach(row, "confirmatory")
    specialist_quotes.attach(row, "confirmatory")
    assert row["interpretation"] == before["interpretation"] and row["source"] == before["source"]


def test_208_quote_needs_30_percent_in_the_confirmatory_table_but_not_in_the_exclusionary():
    low = {"mz": "208.0631", "pct_base": "7.98", "interpretation": "amidate", "source": ""}
    assert specialist_quotes.match(low, "confirmatory") == []
    high = {"mz": "208.0631", "pct_base": "45", "interpretation": "D-ring", "source": ""}
    assert specialist_quotes.match(high, "confirmatory") == ["dring_208"]
    excl = {"not_observed": "208.0631 at 7.98%, far below the >30% threshold", "rules_out": "x", "source": ""}
    assert specialist_quotes.match(excl, "exclusionary") == ["dring_208"]


def test_an_ion_named_in_passing_does_not_pull_a_quote_into_an_exclusionary_row():
    row = {"not_observed": "Tri-3,6b,7a-OH failed: no peak within 20 ppm of 125.0960; no peak within 20 ppm of 309.2570",
           "rules_out": "The Tri-3,6b,7a-OH bin", "source": ""}
    assert specialist_quotes.match(row, "exclusionary") == []
    row["not_observed"] = "Tri-3a_12k failed: no peak within 20 ppm of 309.2570"
    assert specialist_quotes.match(row, "exclusionary") == ["ketone12_309"]


def test_the_more_specific_match_wins():
    row = {"not_observed": "211.1481 below the floor while 201.163 is at 15.79%", "rules_out": "TDCA", "source": ""}
    assert specialist_quotes.match(row, "exclusionary") == ["big_small_201"]
    row = {"mz": "201.1633", "pct_base": "15.79", "interpretation": "Large 201", "source": ""}
    assert specialist_quotes.match(row, "confirmatory") == ["keno_201"]


def test_quote_ids_opt_in_and_opt_out_and_unknown_is_an_error():
    row = {"mz": "126.0219", "interpretation": "Taurine", "source": "", "quote_ids": []}
    specialist_quotes.attach(row, "confirmatory")
    assert "giveaway" not in row["interpretation"]
    row = {"mz": "—", "interpretation": "Ketone, not two OH", "source": "", "quote_ids": ["ketone_vs_double_bond"]}
    specialist_quotes.attach(row, "confirmatory")
    assert row["interpretation"].endswith("— “I can't tell a double bond from a ketone, but it's definitely not two hydroxy groups”")
    ctx = _example()
    ctx["confirmatory_evidence_rows"][0]["quote_ids"] = ["no_such_quote"]
    try:
        render_report.resolve_context(ctx, render_report.load_palette())
    except render_report.ContextError as exc:
        assert "no_such_quote" in str(exc)
    else:
        raise AssertionError("an unknown quote id must be a ContextError")


def test_example_report_rows_carry_the_specialist_quotes():
    ctx = render_report.resolve_context(_example(), render_report.load_palette())
    rows = {r["id"]: r for r in ctx["confirmatory_evidence_rows"] + ctx["exclusionary_evidence_rows"]}
    assert "a dead giveaway" in rows["C4"]["interpretation"]
    assert "keno always has a nice 201" in rows["C7"]["interpretation"]
    assert "unstable D-ring" in rows["X7"]["rules_out"]
    assert "a big 201 would mean" in rows["X1"]["rules_out"]
    html = render_report.render_html(ctx)
    assert html.count("a dead giveaway") == 1      # attached once, not twice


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
