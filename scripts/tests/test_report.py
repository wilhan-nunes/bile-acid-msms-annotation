#!/usr/bin/env python3
"""Tests for the report renderer (scripts/report_template/render_report.py).

Run with `pytest`, or directly: `python3 tests/test_report.py`. Needs only jinja2
(no massql/pyyaml), so it runs in a bare environment; the real-PDF test uses
Chrome/Chromium or WeasyPrint when present and prints SKIP when neither is.

What is load-bearing here: Section 9 must stay traceable. Every tree node takes its
color from the shared palette, every evidence id it cites must exist in the Section 4
tables, and the HTML is the default output (the PDF only with --pdf, every section expanded). The cargo-evidence table (A rows)
lists only candidates still in play; ruled-out ones stay in the exclusionary table.
"""

from __future__ import annotations

import json
import os
import re
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
TEMPLATE_DIR = os.path.join(os.path.dirname(HERE), "report_template")
sys.path.insert(0, TEMPLATE_DIR)

import render_report

EXAMPLE = os.path.join(TEMPLATE_DIR, "example_context.json")


def _context() -> dict:
    with open(EXAMPLE, "r", encoding="utf-8") as handle:
        return json.load(handle)


def _resolved() -> dict:
    return render_report.resolve_context(_context(), render_report.load_palette())


def _raises(exc_type, fn, *args) -> str:
    try:
        fn(*args)
    except exc_type as exc:
        return str(exc)
    raise AssertionError(f"expected {exc_type.__name__}")


# --------------------------------------------------------------------------
# Section 9: palette, evidence links, structure
# --------------------------------------------------------------------------

def test_example_context_resolves_and_renders_section_9():
    html = render_report.render_html(_resolved())
    assert "9. Diagnostic Decision Tree" in html
    assert "Alternatives ruled out" in html
    assert "node-excluded" in html


def test_contexts_never_hard_code_colors():
    """Colors come from the palette; a hex code in the context would bypass it."""
    raw = open(EXAMPLE, encoding="utf-8").read()
    assert not re.search(r"#[0-9a-fA-F]{6}\b", raw), "example context contains a hard-coded hex color"


def test_tree_node_colors_come_from_the_palette():
    palette = render_report.load_palette()
    context = _resolved()
    for node in render_report._walk(context["decision_tree"]):
        assert node["color"] == palette["roles"][node["role"]]["color"], node["label"]


def test_tree_chips_use_the_same_color_as_the_evidence_table_rows():
    context = _resolved()
    by_id = {row["id"]: row["color"]
             for table in render_report.EVIDENCE_TABLES for row in context[table]}
    for node in render_report._walk(context["decision_tree"]):
        for ref in node["evidence_refs"]:
            assert ref["color"] == by_id[ref["id"]], ref["id"]


def test_tree_covers_both_evidence_tables():
    context = _resolved()
    cited = {ref["id"] for node in render_report._walk(context["decision_tree"]) for ref in node["evidence_refs"]}
    assert any(i.startswith("C") for i in cited), "tree cites no confirmatory evidence"
    assert any(i.startswith("X") for i in cited), "tree cites no exclusionary evidence"


def test_legend_lists_exactly_the_roles_in_use():
    palette = render_report.load_palette()
    context = _resolved()
    used = {row["role"] for table in render_report.EVIDENCE_TABLES for row in context[table]}
    used |= {node["role"] for node in render_report._walk(context["decision_tree"])}
    assert [item["color"] for item in context["tree_legend"]] == \
           [spec["color"] for role, spec in palette["roles"].items() if role in used]


def test_every_evidence_row_shows_a_colored_ref_chip_in_section_4():
    html = render_report.render_html(_resolved())
    for ref_id in ("C1", "C11", "X1", "X10"):
        assert re.search(rf'class="ref" style="background: #[0-9a-f]{{6}};">{ref_id}</span>', html), ref_id


def test_missing_decision_tree_is_an_error_not_a_silent_skip():
    context = _context()
    del context["decision_tree"]
    assert "decision_tree is required" in _raises(render_report.ContextError, render_report.resolve_context,
                                                 context, render_report.load_palette())


def test_unknown_evidence_id_in_tree_is_an_error():
    context = _context()
    context["decision_tree"]["children"][0]["children"][0]["evidence"] = ["C1", "C99"]
    message = _raises(render_report.ContextError, render_report.resolve_context, context, render_report.load_palette())
    assert "C99" in message


def test_unknown_role_is_an_error():
    context = _context()
    context["confirmatory_evidence_rows"][0]["role"] = "not-a-role"
    assert "unknown role" in _raises(render_report.ContextError, render_report.resolve_context,
                                     context, render_report.load_palette())


def test_duplicate_evidence_id_is_an_error():
    context = _context()
    context["exclusionary_evidence_rows"][0]["id"] = "C1"
    assert "duplicate evidence id" in _raises(render_report.ContextError, render_report.resolve_context,
                                              context, render_report.load_palette())


def test_bad_verdict_tier_is_an_error():
    context = _context()
    context["decision_tree_verdict"]["tier"] = "certain"
    assert "tier" in _raises(render_report.ContextError, render_report.resolve_context,
                             context, render_report.load_palette())


def test_section_numbering_is_stable_without_a_tree_stall():
    context = _context()
    del context["tree_stall_section"]
    html = render_report.render_html(render_report.resolve_context(context, render_report.load_palette()))
    assert "5. Automated Tree Outcome" in html
    assert "9. Diagnostic Decision Tree" in html


# --------------------------------------------------------------------------
# HTML is the default deliverable; the PDF is on demand (--pdf)
# --------------------------------------------------------------------------

def _run_main(extra_args, fake_write_pdf):
    """Run main() in a temp dir with write_pdf stubbed; return (exit code, files written, calls)."""
    calls = []

    def stub(html_path, pdf_path):
        calls.append((html_path, pdf_path, open(html_path, encoding="utf-8").read()))
        return fake_write_pdf(html_path, pdf_path)

    original = render_report.write_pdf
    render_report.write_pdf = stub
    try:
        with tempfile.TemporaryDirectory() as tmp:
            context_path = os.path.join(tmp, "ctx.json")
            with open(context_path, "w", encoding="utf-8") as handle:
                json.dump(_context(), handle)
            code = render_report.main(["--context", context_path, "--out", os.path.join(tmp, "report"),
                                       "--no-embed-image", "--no-pubchem", *extra_args])
            files = sorted(os.listdir(tmp))
            html = open(os.path.join(tmp, "report.html"), encoding="utf-8").read() if "report.html" in files else ""
    finally:
        render_report.write_pdf = original
    return code, files, calls, html


def _fake_pdf(html_path, pdf_path):
    with open(pdf_path, "wb") as handle:
        handle.write(b"%PDF-1.4\n")
    return "stub"


def test_html_only_by_default_without_the_download_link():
    never = lambda *a: (_ for _ in ()).throw(AssertionError("called"))  # noqa: E731
    for extra in ([], ["--html-only"]):  # --html-only is kept as a no-op
        code, files, calls, html = _run_main(extra, never)
        assert code == 0 and calls == []
        assert files == ["ctx.json", "report.html"]
        assert "Download this report as PDF" not in html


def test_pdf_flag_writes_the_pdf_from_an_expanded_copy_and_links_it():
    code, files, calls, html = _run_main(["--pdf", "--no-overflow-check"], _fake_pdf)
    assert code == 0
    assert files == ["ctx.json", "report.html", "report.pdf"]
    assert len(calls) == 1
    assert 'href="report.pdf" download' in html
    printed = calls[0][2]
    assert printed.count('<details class="section') == printed.count('<details class="section" open') \
        + printed.count('<details class="section page-start" open')


def test_missing_pdf_engine_fails_loudly_and_keeps_the_html():
    def boom(html_path, pdf_path):
        raise render_report.PdfEngineError("no engine")

    code, files, calls, html = _run_main(["--pdf"], boom)
    assert code == 2, "a missing PDF engine must not look like success"
    assert files == ["ctx.json", "report.html"], files  # no PDF, and the expanded copy is removed


def test_inconsistent_context_exits_nonzero_without_writing_a_report():
    bad = _context()
    bad["decision_tree"]["children"][0]["children"][0]["evidence"] = ["C99"]
    with tempfile.TemporaryDirectory() as tmp:
        context_path = os.path.join(tmp, "ctx.json")
        with open(context_path, "w", encoding="utf-8") as handle:
            json.dump(bad, handle)
        code = render_report.main(["--context", context_path, "--out", os.path.join(tmp, "r"), "--no-embed-image"])
        assert code == 1
        assert sorted(os.listdir(tmp)) == ["ctx.json"]


def test_real_pdf_render_when_an_engine_is_available():
    has_weasy = True
    try:
        import weasyprint  # noqa: F401
    except Exception:  # noqa: BLE001 - ImportError, or missing pango/cairo libraries
        has_weasy = False
    if not (render_report.find_chrome() or has_weasy):
        print("SKIP  test_real_pdf_render_when_an_engine_is_available: no Chrome/Chromium/WeasyPrint here", end=" ")
        return
    with tempfile.TemporaryDirectory() as tmp:
        html_path, pdf_path = os.path.join(tmp, "r.html"), os.path.join(tmp, "r.pdf")
        with open(html_path, "w", encoding="utf-8") as handle:
            handle.write(render_report.render_html(_resolved()))
        render_report.write_pdf(html_path, pdf_path)
        with open(pdf_path, "rb") as handle:
            assert handle.read(5) == b"%PDF-"


def _sections(html: str) -> dict:
    """Section number -> True when its <details> is open."""
    return {int(m.group(2)): bool(m.group(1)) for m in
            re.finditer(r'<details class="section[^"]*"( open)?>\s*<summary><h2>(\d+)\.', html)}


def test_sections_are_collapsible_and_network_analogs_is_section_11():
    context = _resolved()
    context["network_analogs"] = {"computed": False, "intro": "No analog table: test."}
    html = render_report.render_html(context)
    opened = {1: True, 2: True, 3: True, 4: False, 5: False, 6: False, 7: False, 8: False, 9: True, 10: True,
              11: False}
    assert _sections(html) == opened
    section_8 = html[html.index("8. Chromatographic"):html.index("9. Diagnostic Decision Tree")]
    assert "Network analogs" not in section_8 and "No analog table: test." not in section_8
    assert html.index("10. Proposed Final Structures") < html.index("11. Network Analogs") < html.index("<footer>")
    assert set(_sections(render_report.render_html(dict(context, expand_all=True))).values()) == {True}
    del context["network_analogs"]
    assert 11 not in _sections(render_report.render_html(context))


def test_every_cited_id_links_to_the_row_that_defines_it():
    html = render_report.render_html(_resolved())
    anchors = set(re.findall(r'<tr id="ev-([CXA]\d+)"', html))
    links = re.findall(r'<a class="ref" href="#ev-([CXAN]\d+)"', html)
    assert {"C1", "X1", "A1"} <= anchors and links and set(links) <= anchors
    # "[#A1]–[#A2]" in the Section 3 call became chips; bare ids such as "C3" (carbon 3) stay text
    assert re.search(r'see <a class="ref" href="#ev-A1"[^>]*>A1</a>–<a class="ref" href="#ev-A2"', html)
    assert "[#" not in html and "at C3 and C7" in html


def test_prose_citation_of_an_unknown_id_is_an_error():
    context = _context()
    context["unresolved_aspects"][0]["text"] += " See [#C99]."
    assert "C99" in _raises(render_report.ContextError, render_report.resolve_context,
                            context, render_report.load_palette())


# --------------------------------------------------------------------------
# Section 4: cargo-evidence table (v3.1)
# --------------------------------------------------------------------------

def test_cargo_table_renders_after_the_exclusionary_table():
    html = render_report.render_html(_resolved())
    assert 'id="cargo"' in html
    assert html.index("Exclusionary (negative) evidence") < html.index('id="cargo"') < html.index("Step-7 validation pass")
    assert re.search(r'class="ref"[^>]*>A1<', html)


def test_cargo_rows_link_to_c_and_x_rows_with_their_colors():
    context = _resolved()
    rows = {row["id"]: row for table in render_report.EVIDENCE_TABLES for row in context[table]}
    for group in context["cargo_evidence_groups"]:
        for row in group["rows"]:
            for chip in row["for_refs_resolved"] + row["against_refs_resolved"]:
                assert chip["color"] == rows[chip["id"]]["color"]


def test_ruled_out_candidates_are_rejected_from_the_cargo_table():
    context = _context()
    context["cargo_evidence_groups"][0]["rows"][0]["status"] = "ruled_out"
    message = _raises(render_report.ContextError, render_report.resolve_context, context, render_report.load_palette())
    assert "exclusionary" in message


def test_cargo_row_citing_an_unknown_id_is_an_error():
    context = _context()
    context["cargo_evidence_groups"][0]["rows"][0]["for_refs"] = ["C99"]
    assert "C99" in _raises(render_report.ContextError, render_report.resolve_context,
                            context, render_report.load_palette())


def test_tree_may_cite_cargo_rows():
    context = _context()
    context["decision_tree"]["children"][0]["children"][0]["evidence"] = ["C1", "A1"]
    render_report.resolve_context(context, render_report.load_palette())


def test_report_without_cargo_groups_still_renders():
    context = _context()
    del context["cargo_evidence_groups"]
    for row in context["aspect_rows"]:   # the Section 3 call cites the removed A rows
        row["call"] = row["call"].replace(" — see [#A1]–[#A2]", "")
    html = render_report.render_html(render_report.resolve_context(context, render_report.load_palette()))
    assert 'id="cargo"' not in html and "Step-7 validation pass" in html


# --------------------------------------------------------------------------
# Section 7: host prior / expected producer / plausible route (v3.1)
# --------------------------------------------------------------------------

def test_section_7_renders_the_three_parts_and_followups():
    context = _context()
    context["species_context_followups"] = ["Run the chow itself"]
    html = render_report.render_html(render_report.resolve_context(context, render_report.load_palette()))
    section = html[html.index("7. Species"):html.index("8. Chromatographic")]
    for part in render_report.SPECIES_CONTEXT_PARTS:
        assert part in section
    assert "Run the chow itself" in section


def test_section_7_parts_out_of_order_are_an_error():
    context = _context()
    context["species_context_rows"] = list(reversed(context["species_context_rows"]))
    assert "Host prior" in _raises(render_report.ContextError, render_report.resolve_context,
                                   context, render_report.load_palette())


def test_section_7_text_only_still_renders():
    context = _context()
    del context["species_context_rows"]
    html = render_report.render_html(render_report.resolve_context(context, render_report.load_palette()))
    assert "Prior, not evidence." in html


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
