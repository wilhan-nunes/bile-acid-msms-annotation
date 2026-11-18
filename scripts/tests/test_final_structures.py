#!/usr/bin/env python3
"""Tests for Section 10, the proposed final structures (scripts/final_structures.py).

Run with `pytest`, or directly: `python3 tests/test_final_structures.py`. Needs rdkit and jinja2;
no network (PubChem is stubbed or switched off).

What is load-bearing here: every steroid is drawn with the ABCD rings in the standard
orientation; a name is standardized only through the vendored metabolite-annotation-cleanup
code, and a PubChem title replaces it only for an exact, stereo-defined structure whose record
knows the proposed name; the tier is never changed; and a context without `final_structures`
renders as it did before the section existed.
"""

from __future__ import annotations

import copy
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.dirname(HERE)
VENDORED = os.path.join(SCRIPTS, "metabolite_annotation_cleanup")
sys.path.insert(0, SCRIPTS)
sys.path.insert(0, os.path.join(SCRIPTS, "report_template"))

from rdkit import Chem  # noqa: E402

import final_structures as fs  # noqa: E402
import render_report  # noqa: E402

EXAMPLE = os.path.join(SCRIPTS, "report_template", "example_context.json")

TCDCA = "C[C@H](CCC(=O)NCCS(=O)(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2[C@@H](C[C@H]4[C@@]3(CC[C@H](C4)O)C)O)C"
STEROIDS = {
    "cholic acid": "C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1([C@H](C[C@H]3[C@H]2[C@@H](C[C@H]4[C@@]3(CC[C@H](C4)O)C)O)O)C",
    "TCDCA": TCDCA,
    "3-oxo": "C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC[C@H]4[C@@]3(CCC(=O)C4)C)C",
    "delta5": "C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C",
    "C23 nor": "C[C@H](CC(=O)O)[C@H]1CC[C@@H]2[C@@]1([C@H](C[C@H]3[C@H]2[C@@H](C[C@H]4[C@@]3(CC[C@H](C4)O)C)O)O)C",
    "C27 THCA": "C[C@H](CCCC(C)C(=O)O)[C@H]1CC[C@@H]2[C@@]1([C@H](C[C@H]3[C@H]2[C@@H](C[C@H]4[C@@]3(CC[C@H](C4)O)C)O)O)C",
    "bile alcohol": "C[C@H](CCCC(C)(C)O)[C@H]1CC[C@@H]2[C@@]1([C@H](C[C@H]3[C@H]2[C@@H](C[C@H]4[C@@]3(CC[C@H](C4)O)C)O)O)C",
}


def _centroid(conf, idxs):
    pts = [conf.GetAtomPosition(i) for i in idxs]
    return sum(p.x for p in pts) / len(pts), sum(p.y for p in pts) / len(pts)


def _entry(**kw):
    return {"name": "taurochenodeoxycholic acid (TCDCA)", "smiles": TCDCA, "tier": "probable", **kw}


# --------------------------------------------------------------------------
# Orientation
# --------------------------------------------------------------------------

def test_every_steroid_is_drawn_in_the_standard_abcd_orientation():
    for name, smiles in STEROIDS.items():
        mol, orientation = fs.orient(Chem.MolFromSmiles(smiles))
        assert orientation == "standard ABCD", name
        pos = fs.core_match(mol)
        conf = mol.GetConformer()
        ax, ay = _centroid(conf, [pos[i] for i in (1, 2, 3, 4, 5, 10)])
        dx, dy = _centroid(conf, [pos[i] for i in (13, 14, 15, 16, 17)])
        assert ax < dx and ay < dy, f"{name}: ring A must sit lower left of ring D"
        assert conf.GetAtomPosition(pos[18]).y > conf.GetAtomPosition(pos[13]).y, f"{name}: C18 must point up"
        assert conf.GetAtomPosition(pos[19]).y > conf.GetAtomPosition(pos[10]).y, f"{name}: C19 must point up"
        assert conf.GetAtomPosition(pos[20]).x > conf.GetAtomPosition(pos[17]).x, f"{name}: side chain goes right"
        for p, idx in pos.items():
            x, y = fs.TEMPLATE[p]
            got = conf.GetAtomPosition(idx)
            assert abs(got.x - 1.5 * x) < 1e-6 and abs(got.y - 1.5 * y) < 1e-6, f"{name}: C{p} not pinned"


def test_drawing_is_deterministic():
    first = fs.draw_svg(fs.orient(Chem.MolFromSmiles(TCDCA))[0])
    second = fs.draw_svg(fs.orient(Chem.MolFromSmiles(TCDCA))[0])
    assert first == second
    assert first.startswith("<svg") and "width='100%'" in first


def test_a_non_steroid_falls_back_to_the_default_layout_with_a_warning():
    entries = [_entry(name="benzene", smiles="c1ccccc1")]
    warnings = fs.build(entries, lookup=False)
    assert entries[0]["orientation"].startswith("default")
    assert entries[0]["svg"]
    assert any("no ABCD steroid core" in w for w in warnings)


# --------------------------------------------------------------------------
# Naming
# --------------------------------------------------------------------------

def test_offline_names_go_through_the_cleanup_cascade_and_keep_hedge_words():
    raw = '"Candidate Trihydroxylated bile acid (delta mass 163.0664; putative explanation: tyrosine)" M+H'
    entries = [_entry(), _entry(name=raw, tier="tentative")]
    fs.build(entries, lookup=False)
    assert entries[0]["display_name"] == "taurochenodeoxycholic acid (TCDCA)"
    assert entries[1]["display_name"] == "Candidate Trihydroxylated bile acid (Δm = 163.0664 Da)"
    assert entries[1]["name"] == raw, "the name as proposed is kept"
    assert [e["tier"] for e in entries] == ["probable", "tentative"]
    assert all("not reached" in e["naming_note"] for e in entries)


def _with_pubchem(hits, entries):
    original = fs.pubchem_enrich.enrich

    def fake(names, **kw):
        rows = original(names, lookup=False, cache_path=None)
        for row, hit in zip(rows, hits):
            row.update(hit)
        return rows

    fs.pubchem_enrich.enrich = fake
    try:
        return fs.build(entries, lookup=True)
    finally:
        fs.pubchem_enrich.enrich = original


def test_pubchem_title_is_used_only_when_its_record_knows_the_proposed_name():
    entries = [_entry(), _entry(name="isoTCDCA")]
    hits = [{"match_via": "inchikey", "pubchem_cid": "387316", "pubchem_title": "Taurochenodeoxycholic Acid",
             "synonyms": "Taurochenodeoxycholic acid; TCDCA"},
            {"match_via": "inchikey", "pubchem_cid": "97043675", "pubchem_title": "Ursodeoxycholic Acid impurity 101",
             "synonyms": "Ursodeoxycholic Acid impurity 101"}]
    warnings = _with_pubchem(hits, entries)
    assert entries[0]["display_name"] == "Taurochenodeoxycholic Acid"
    assert "name_conflict" not in entries[0]
    assert entries[1]["display_name"] == "isoTCDCA"
    assert "impurity 101" in entries[1]["naming_note"] and entries[1]["name_conflict"]
    assert any("isoTCDCA" in w for w in warnings)
    assert [e["tier"] for e in entries] == ["probable", "probable"]


def test_pubchem_title_is_not_used_for_undefined_stereocentres_or_a_name_search():
    flat = "CC(CCC(=O)O)C1CCC2C1(C(CC3C2C(CC4C3(CCC(C4)O)C)O)O)C"
    entries = [_entry(name="cholic acid", smiles=flat), _entry(name="cholic acid", smiles=STEROIDS["cholic acid"])]
    hits = [{"match_via": "inchikey", "pubchem_cid": "303", "pubchem_title": "Ox bile extract", "synonyms": "cholic acid"},
            {"match_via": "name", "pubchem_cid": "221493", "pubchem_title": "Cholic Acid", "synonyms": "cholic acid"}]
    _with_pubchem(hits, entries)
    assert [e["display_name"] for e in entries] == ["cholic acid", "cholic acid"]
    assert "undefined stereocentres" in entries[0]["naming_note"]
    assert entries[1]["pubchem_title"] == ""


# --------------------------------------------------------------------------
# Partial structures: draw what is claimed, mark what is not
# --------------------------------------------------------------------------

# A real report's call: taurine-type cargo with an extra CH2N2 unit (taurocyamine by formula only)
# on an oxo-dihydroxy C24 acid, ring positions, the OH/oxo split and C5 unresolved.
TAUROCYAMINE_SKELETON = "C[C@H](CCC(=O)NC(=N)NCCS(=O)(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CCC4[C@@]3(CCCC4)C)C"


def _partial(**kw):
    return {"name": "N-amidino-taurine (taurocyamine) conjugate of an oxo-dihydroxy C24 acid",
            "smiles": TAUROCYAMINE_SKELETON, "tier": "tentative",
            "unplaced": [{"group": "OH", "count": 2}, {"group": "=O", "count": 1}],
            "tentative_parts": [{"smarts": "NC(=N)NCCS(=O)(=O)O", "note": "cargo: formula fit only"}],
            "not_resolved": ["ring positions of the two OH and the oxo"], **kw}


def test_unplaced_groups_count_in_the_formula_and_mass_but_not_in_the_drawing():
    entries = [_partial()]
    assert fs.build(entries, lookup=False, neutral_mass=555.29782) == []
    e = entries[0]
    assert e["formula"] == "C27H45N3O7S" and e["formula_drawn"] == "C27H47N3O4S"
    assert abs(e["monoisotopic_mass"] - 555.29782) < 1e-4
    assert e["representation"] == "partial" and e["inchikey"] == "", "a skeleton has no InChIKey of its own"
    assert "class='legend'" in e["svg"], "the unplaced groups are listed under the drawing"


def test_partial_drawing_key_names_wavy_stereo_shaded_rings_and_the_tentative_unit():
    entries = [_partial()]
    fs.build(entries, lookup=False)
    key = [k["text"] for k in entries[0]["drawing_key"]]
    assert any("Wavy" in k and "C5" in k for k in key)
    assert any("2 × OH and 1 × =O on rings A–D" in k for k in key), key
    assert any("formula fit only" in k for k in key)
    palette = render_report.load_palette()["roles"]
    colors = {k.get("color") for k in entries[0]["drawing_key"]}
    assert {palette["position_indicator"]["color"], palette["cargo"]["color"]} <= colors


def test_a_complete_structure_has_no_drawing_key():
    entries = [_entry()]
    fs.build(entries, lookup=False)
    assert entries[0]["representation"] == "complete" and entries[0]["drawing_key"] == []


def test_partial_structures_are_never_looked_up_in_pubchem():
    calls = []
    original = fs.pubchem_enrich.enrich

    def spy(names, **kw):
        calls.append(kw.get("lookup", True))
        return original(names, lookup=False, cache_path=None)

    fs.pubchem_enrich.enrich = spy
    try:
        entries = [_partial()]
        fs.build(entries, lookup=True)
    finally:
        fs.pubchem_enrich.enrich = original
    assert True not in calls
    assert "no PubChem lookup" in entries[0]["naming_note"]
    assert entries[0]["display_name"] == entries[0]["name"]


def test_bad_partial_input_is_an_error():
    assert "unplaced group" in _raises(fs.build, [_partial(unplaced=[{"group": "OMe"}])], lookup=False)
    assert "matches nothing" in _raises(fs.build, [_partial(tentative_parts=[{"smarts": "c1ccccc1"}])], lookup=False)
    assert "rings/positions" in _raises(fs.build, [_partial(unplaced=[{"group": "OH", "rings": ["E"]}])], lookup=False)
    assert "steroid core" in _raises(fs.build, [_partial(smiles="CCCCC(=O)O", tentative_parts=[])], lookup=False)


def test_partial_row_renders_its_open_aspects():
    with open(EXAMPLE, encoding="utf-8") as handle:
        context = json.load(handle)
    context["final_structures"] = [_partial(assumed=["conserved backbone stereochemistry"])]
    fs.build(context["final_structures"], lookup=False)
    section = _render(context).split("10. Proposed Final Structures")[1]
    for text in ("partial structure", "drawn skeleton: C27H47N3O4S", "Not resolved:",
                 "ring positions of the two OH and the oxo", "conserved backbone stereochemistry"):
        assert text in section, text


# --------------------------------------------------------------------------
# Input checks and the command line
# --------------------------------------------------------------------------

def _raises(fn, *args, **kw) -> str:
    try:
        fn(*args, **kw)
    except ValueError as exc:
        return str(exc)
    raise AssertionError("expected ValueError")


def test_bad_input_is_an_error():
    assert "SMILES" in _raises(fs.build, [_entry(smiles="C1CC")], lookup=False)
    assert "tier" in _raises(fs.build, [_entry(tier="likely")], lookup=False)
    assert "smiles" in _raises(fs.build, [{"name": "x", "tier": "probable"}], lookup=False)


def test_mass_check_against_the_measured_neutral_mass():
    entries = [_entry()]
    assert fs.build(entries, lookup=False, neutral_mass=499.29676) == []
    assert "mass_check" not in entries[0]
    warnings = fs.build(entries, lookup=False, neutral_mass=515.2917)
    assert "ppm" in entries[0]["mass_check"] and warnings


def test_rerun_is_idempotent():
    entries = [_entry()]
    fs.build(entries, lookup=False)
    once = copy.deepcopy(entries)
    fs.build(entries, lookup=False)
    assert entries == once


def test_cli_with_no_structures_leaves_the_context_alone_and_without_the_key_fails():
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "ctx.json")
        with open(EXAMPLE, encoding="utf-8") as handle:
            context = json.load(handle)
        context["final_structures"], context["final_structures_reason"] = [], "not consistent with a bile acid"
        with open(path, "w", encoding="utf-8") as handle:
            json.dump(context, handle)
        before = open(path, encoding="utf-8").read()
        assert fs.main(["--context", path]) == 0
        assert open(path, encoding="utf-8").read() == before
        del context["final_structures"]
        with open(path, "w", encoding="utf-8") as handle:
            json.dump(context, handle)
        assert fs.main(["--context", path]) == 1


# --------------------------------------------------------------------------
# Rendering
# --------------------------------------------------------------------------

def _render(context: dict) -> str:
    return render_report.render_html(render_report.resolve_context(context, render_report.load_palette()))


def test_section_10_is_required():
    with open(EXAMPLE, encoding="utf-8") as handle:
        context = json.load(handle)
    del context["final_structures"]
    try:
        _render(context)
    except render_report.ContextError as exc:
        assert "Section 10 is part of every report" in str(exc)
    else:
        raise AssertionError("a context without final_structures must not render")


def test_no_structure_needs_a_reason_and_section_10_shows_it():
    with open(EXAMPLE, encoding="utf-8") as handle:
        context = json.load(handle)
    context["final_structures"] = []
    try:
        _render(copy.deepcopy(context))
    except render_report.ContextError as exc:
        assert "final_structures_reason" in str(exc)
    else:
        raise AssertionError("[] without a reason must not render")
    context["final_structures_reason"] = "the data are not consistent with a bile acid"
    section = _render(context).split("10. Proposed Final Structures")[1]
    assert "No structure is drawn: the data are not consistent with a bile acid" in section
    assert 'class="structures"' not in section


def test_prefill_leaves_section_10_as_a_todo():
    import prefill_context
    assert "final_structures" in open(prefill_context.__file__, encoding="utf-8").read()
    with open(EXAMPLE, encoding="utf-8") as handle:
        context = json.load(handle)
    context["final_structures"] = "TODO: Section 10"
    try:
        _render(context)
    except render_report.ContextError as exc:
        assert "final_structures" in str(exc)
    else:
        raise AssertionError("a TODO in final_structures must block rendering")


def test_renderer_draws_entries_final_structures_py_did_not_process():
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "ctx.json")
        with open(EXAMPLE, encoding="utf-8") as src, open(path, "w", encoding="utf-8") as dst:
            dst.write(src.read())
        code = render_report.main(["--context", path, "--out", os.path.join(tmp, "report"), "--html-only",
                                   "--no-embed-image", "--no-pubchem"])
        html = open(os.path.join(tmp, "report.html"), encoding="utf-8").read()
    assert code == 0
    section = html.split("10. Proposed Final Structures")[1]
    assert section.count("<svg") == 4 and "run final_structures.py" not in section


def test_section_10_renders_after_section_9():
    with open(EXAMPLE, encoding="utf-8") as handle:
        context = json.load(handle)
    context["final_structures"] = [_entry(differs_by="C3/C7 stereochemistry unresolved")]
    fs.build(context["final_structures"], lookup=False)
    html = _render(context)
    assert html.index("9. Diagnostic Decision Tree") < html.index("10. Proposed Final Structures")
    assert "<svg" in html and "C3/C7 stereochemistry unresolved" in html
    assert "C26H45NO6S" in html and "tier-probable" in html.split("10. Proposed Final Structures")[1]


def test_unprocessed_entries_render_a_hint_instead_of_failing():
    with open(EXAMPLE, encoding="utf-8") as handle:
        context = json.load(handle)
    context["final_structures"] = [_entry()]
    assert "run final_structures.py" in _render(context)


# --------------------------------------------------------------------------
# The vendored cleanup code still reproduces its own fixtures
# --------------------------------------------------------------------------

def test_vendored_cleanup_fixtures_reproduce():
    for suite in ("test_annotation_rules.py", "test_annotation_fields.py", "test_table_mode.py"):
        proc = subprocess.run([sys.executable, os.path.join(VENDORED, suite)], cwd=VENDORED,
                              capture_output=True, text=True)
        assert proc.returncode == 0, f"{suite}: {proc.stdout[-400:]} {proc.stderr[-400:]}"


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
