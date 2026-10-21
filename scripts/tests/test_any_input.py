#!/usr/bin/env python3
"""Every input type reaches the PDF report through the same fast path.

    python3 tests/test_any_input.py      # or: pytest tests/test_any_input.py

For an MGF entry, a peak-list file with no precursor label, and pasted peak-list text, checks that:
  * extract_context.py writes a cache (input kind, no MS1, no XICs, the reason recorded);
  * annotate_spectrum.py --context gives the same pre-pass as reading the MGF directly;
  * formula_table.py, plot_spectrum.py and prefill_context.py run on it, prefill marks exactly
    the judgment fields TODO, and Sections 1 and 8 say what the input could not provide;
  * render_report.py writes a PDF once the TODO fields are filled (skipped only when this
    machine has no PDF engine at all).

A relaxed-gate pair (3 % of base) also runs end to end to an HTML report with a Section 10 structure:
the cap is on the core call only, and no later step is skipped.

The mzML path is covered by test_fast_path.py. Synthetic spectra validate the plumbing, not the biology.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.dirname(HERE)
sys.path.insert(0, SCRIPTS)
sys.path.insert(0, os.path.join(SCRIPTS, "report_template"))

import prefill_context  # noqa: E402
import render_report  # noqa: E402
import spectrum_io  # noqa: E402
from spectrum_io import Spectrum  # noqa: E402

PRECURSOR = 516.2993          # taurocholic acid [M+H]+
RING = [105.0699, 107.0855, 119.0855, 121.1012, 133.1012, 135.1168, 145.1012, 147.1168,
        159.1168, 161.1325, 173.1325, 175.1481, 199.1481, 209.1325, 213.1638]
JUDGMENT_TODO = {"annotation_statement_prefix", "annotation_statement_desc", "annotation_statement_name",
                 "annotation_statement_suffix", "aspect_rows", "skeleton_note", "cargo_evidence_groups",
                 "unresolved_aspects", "species_context_text", "species_context_followups", "decision_tree",
                 "decision_tree_verdict", "final_structures"}


def _target(scan=12) -> Spectrum:
    peaks = {mz: 6e3 + 300 * i for i, mz in enumerate(RING)}
    peaks.update({337.2526: 3.0e4, 319.2420: 1.6e4, 126.0219: 4.0e4, 462.2673: 1.0e5})
    mz = np.array(sorted(peaks))
    return Spectrum(mz=mz, intensity=np.array([peaks[m] for m in mz]), scan=scan, ms_level=2,
                    precursor_mz=PRECURSOR, precursor_charge=1, rt_seconds=400.0, polarity="positive")


def _decoy(scan, rt, precursor) -> Spectrum:
    rng = np.random.default_rng(scan)
    mz = np.sort(rng.uniform(80, precursor - 5, 25))
    return Spectrum(mz=mz, intensity=rng.uniform(1e3, 1e5, 25), scan=scan, ms_level=2,
                    precursor_mz=precursor, precursor_charge=1, rt_seconds=rt, polarity="positive")


def _run(*args) -> subprocess.CompletedProcess:
    proc = subprocess.run([sys.executable, *args], capture_output=True, text=True, cwd=SCRIPTS, timeout=300)
    assert proc.returncode == 0, proc.stderr
    return proc


def _fast_path(out: str, scan: int, *source) -> dict:
    """extract -> annotate -> formula -> plot -> prefill, as SKILL.md's fast path runs them."""
    ctx = os.path.join(out, f"context_{scan}.json")
    _run("extract_context.py", *source, "--out-dir", out)
    _run("annotate_spectrum.py", "--context", ctx, "--json-out", os.path.join(out, "prepass.json"),
         "--md-out", os.path.join(out, "prepass.md"))
    _run("formula_table.py", "--context", ctx)
    _run("plot_spectrum.py", "--context", ctx, "--evidence", os.path.join(out, "prepass.json"))
    _run("prefill_context.py", "--prepass", os.path.join(out, "prepass.json"),
         "--formula", os.path.join(out, "formula_table.json"), "--context", ctx, "--out", os.path.join(out, "ctx.json"))
    with open(os.path.join(out, "ctx.json")) as h:
        prefilled = json.load(h)
    with open(ctx) as h:
        meta = json.load(h)
    with open(os.path.join(out, "prepass.json")) as h:
        prepass = json.load(h)
    return {"out": out, "ctx": prefilled, "meta": meta, "prepass": prepass}


_STATE: dict = {}


def _inputs() -> dict:
    if _STATE:
        return _STATE
    tmp = tempfile.mkdtemp(prefix="any_input_")
    mgf = os.path.join(tmp, "Mice_Feces_features.mgf")
    spectrum_io.write_mgf([_decoy(10, 395.0, 450.1234), _target(12), _decoy(14, 900.0, PRECURSOR)], mgf)
    target = _target()
    peaks = os.path.join(tmp, "spectrum.tsv")                        # no precursor label
    with open(peaks, "w") as h:
        h.write("m/z\tintensity\n" + "".join(f"{m}\t{i}\n" for m, i in zip(target.mz, target.intensity)))
    pasted = f"PEPMASS={PRECURSOR}\npolarity: positive\n" + "".join(
        f"{m} {i}\n" for m, i in zip(target.mz, target.intensity))
    for name in ("mgf", "peaks", "pasted"):
        os.makedirs(os.path.join(tmp, name))
    _STATE.update({
        "mgf_file": mgf,
        "mgf": _fast_path(os.path.join(tmp, "mgf"), 12, "--mgf", mgf, "--scan", "12"),
        "peaks": _fast_path(os.path.join(tmp, "peaks"), 1, "--peaks", peaks),
        "pasted": _fast_path(os.path.join(tmp, "pasted"), 3, "--peaks", pasted, "--scan", "3"),
    })
    return _STATE


def _fill(ctx: dict) -> dict:
    ctx = json.loads(json.dumps(ctx))
    ctx.update({
        "annotation_statement_prefix": "C24oic(OH)3-tau", "annotation_statement_desc": "synthetic test",
        "annotation_statement_name": "a synthetic taurine conjugate", "annotation_statement_suffix": "(test).",
        "aspect_rows": [{"aspect": "Bile acid", "call": "Yes", "tier": "tentative"}],
        "skeleton_note": "", "cargo_evidence_groups": [], "unresolved_aspects": [{"title": "Test.", "text": "Synthetic."}],
        "species_context_text": "Prior, not evidence.", "species_context_followups": [],
        "decision_tree": {"label": "MS2", "role": "structure", "children": [
            {"label": "Evidence", "role": "structure", "verdict": "neutral", "evidence": ["C1"]}]},
        "decision_tree_verdict": {"label": "test", "tier": "tentative"},
        "final_structures": [], "final_structures_reason": "test",
    })
    ctx["species_context_rows"][1]["finding"] = "Typical for the host."
    ctx["species_context_rows"][2]["finding"] = "Not needed."
    for row in ctx["confirmatory_evidence_rows"]:
        row["interpretation"] = row["interpretation"].replace(prefill_context.TODO, "Checked:")
    if "tree_stall_section" in ctx:
        ctx["tree_stall_section"]["conclusion"] = "Test conclusion."
    return ctx


def _pdf_engine_available() -> bool:
    if render_report.find_chrome():
        return True
    try:
        import weasyprint  # noqa: F401
        return True
    except Exception:  # noqa: BLE001
        return False


def test_cache_records_the_input_kind_and_what_it_lacks():
    s = _inputs()
    for name, kind in (("mgf", "mgf"), ("peaks", "peaks"), ("pasted", "peaks")):
        meta = s[name]["meta"]
        assert meta["input"] == kind, name
        assert meta["ms1_spectra"] == [] and meta["xic"]["traces"] == [] and meta["xic"]["available"] is False
        assert "no MS1" in meta["xic"]["reason"]
        assert meta["ion_form"]["available"] is False


def test_mgf_cache_keeps_coeluting_and_same_precursor_entries():
    meta = _inputs()["mgf"]["meta"]
    assert [m["scan"] for m in meta["ms2_window"]] == [10]                  # 5 s away, inside ±10 s
    assert [s["scan"] for s in meta["same_precursor_ms2"]] == [14]          # same precursor, far in RT


def test_prepass_from_the_mgf_cache_equals_the_direct_mgf_read():
    s = _inputs()
    path = os.path.join(s["mgf"]["out"], "direct.json")
    _run("annotate_spectrum.py", "--mgf", s["mgf_file"], "--scan", "12", "--json-out", path)
    with open(path) as h:
        direct = json.load(h)
    cached = s["mgf"]["prepass"]
    for key in ("bile_acid_verdict", "core_class_screen", "isomer_queries", "classification", "coeluting_ms2"):
        assert cached[key] == direct[key], key


def test_peak_list_without_precursor_uses_the_highest_peak_and_says_so():
    s = _inputs()["peaks"]
    assert abs(s["meta"]["target"]["precursor_mz"] - 462.2673) < 1e-6
    row = s["ctx"]["precursor_rows"][0]
    assert "highest m/z peak" in row["source"] and "assumption" in row["source"]


def test_prefill_marks_only_judgment_fields_todo_for_every_input():
    for name in ("mgf", "peaks", "pasted"):
        ctx = _inputs()[name]["ctx"]
        todo_keys = {path.split(".")[0].split("[")[0] for path in prefill_context.find_todos(ctx)}
        extra = todo_keys - JUDGMENT_TODO - {"confirmatory_evidence_rows", "species_context_rows", "tree_stall_section"}
        assert not extra, (name, extra)


def test_sections_1_and_8_say_what_the_input_cannot_provide():
    for name, label in (("mgf", "MGF entry"), ("peaks", "peak list"), ("pasted", "peak list")):
        ctx = _inputs()[name]["ctx"]
        assert "No chromatographic data" in ctx["chromatography_intro"]
        assert len(ctx["chromatography_rows"]) == 1 and label in ctx["chromatography_rows"][0]["peaks"]
        fields = {r["field"]: r for r in ctx["precursor_rows"]}
        assert "mzML" not in json.dumps(ctx["precursor_rows"]).replace("supply an mzML", ""), name
        assert fields["Retention time"]["source"] == label
    peaks_rt = {r["field"]: r for r in _inputs()["peaks"]["ctx"]["precursor_rows"]}["Retention time"]
    assert "not recorded" in peaks_rt["value"]


def test_pdf_is_written_for_every_input():
    if not _pdf_engine_available():
        print("SKIP  no PDF engine on this machine")
        return
    for name in ("mgf", "peaks", "pasted"):
        out = _inputs()[name]["out"]
        ctx_path = os.path.join(out, "ctx_filled.json")
        with open(ctx_path, "w") as h:
            json.dump(_fill(_inputs()[name]["ctx"]), h)
        stem = os.path.join(out, "report")
        assert render_report.main(["--context", ctx_path, "--out", stem, "--pdf"]) == 0, name
        with open(stem + ".pdf", "rb") as h:
            assert h.read(5) == b"%PDF-", name


TAURO_TRIHYDROXY_SKELETON = ("C[C@H](CCC(=O)NCCS(=O)(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CCC4"
                             "[C@@]3(CCCC4)C)C")


def test_relaxed_gate_pair_reaches_a_rendered_report_with_a_final_structure():
    """A pair at 3 % of base (adapted 1 % floor met, published 5 % not) runs the whole fast path:
    the cap is on the core call only, and Section 10 still carries a (partial) structure."""
    out = tempfile.mkdtemp(prefix="relaxed_gate_")
    peaks = {mz: 6e3 + 300 * i for i, mz in enumerate(RING)}
    peaks.update({337.2526: 3.0e3, 319.2420: 3.0e3, 126.0219: 4.0e4, 462.2673: 1.0e5})
    pasted = f"PEPMASS={PRECURSOR}\npolarity: positive\n" + "".join(f"{m} {peaks[m]}\n" for m in sorted(peaks))
    run = _fast_path(out, 5, "--peaks", pasted, "--scan", "5")
    verdict = run["prepass"]["bile_acid_verdict"]
    assert verdict["pair_gate"] == "relaxed" and verdict["max_tier"] == "tentative"
    assert verdict["cap_scope"] == "core_call"
    assert run["prepass"]["classification"]["matched"], "the position tree still runs"
    assert "graded on its own evidence" in run["ctx"]["aspect_rows"]
    assert "relaxed-gate pass caps the core call" in run["ctx"]["decision_tree_verdict"]

    ctx = _fill(run["ctx"])
    ctx["aspect_rows"] = [{"aspect": "Bile acid", "call": "Yes (relaxed-gate pair)", "tier": "tentative"},
                          {"aspect": "Hydroxyl count", "call": "3", "tier": "tentative"},
                          {"aspect": "Cargo", "call": "taurine", "tier": "tentative"}]
    ctx["final_structures"] = [{
        "name": "taurine conjugate of a trihydroxy C24 acid", "smiles": TAURO_TRIHYDROXY_SKELETON,
        "tier": "tentative", "unplaced": [{"group": "OH", "count": 3}],
        "not_resolved": ["ring positions of the three OH (relaxed-gate pair; tree stopped at stage2)"],
        "assumed": ["conserved backbone stereochemistry"]}]
    ctx.pop("final_structures_reason", None)
    assert not prefill_context.find_todos(ctx), prefill_context.find_todos(ctx)
    ctx_path = os.path.join(out, "ctx_filled.json")
    with open(ctx_path, "w") as h:
        json.dump(ctx, h)
    _run("final_structures.py", "--context", ctx_path, "--cache", os.path.join(out, "context_5.json"),
         "--no-pubchem")
    stem = os.path.join(out, "report")
    assert render_report.main(["--context", ctx_path, "--out", stem, "--no-embed-image", "--no-pubchem"]) == 0
    with open(stem + ".html", encoding="utf-8") as h:
        html = h.read()
    section = html.split("10. Proposed Final Structures")[1]
    assert "<svg" in section and "taurine conjugate of a trihydroxy C24 acid" in section
    assert "partial structure" in section and "C26H45NO7S" in section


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
