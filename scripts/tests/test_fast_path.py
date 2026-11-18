"""v4 fast path, end to end, on a synthetic mzML.

    python3 tests/test_fast_path.py      # or: pytest tests/test_fast_path.py

Checks that:
  * the pre-pass reads the target scan through the index, without parsing the whole file, and
    gives exactly the result the old whole-file read gave;
  * extract_context -> annotate (cache) -> formula_table -> plot_spectrum -> prefill_context runs,
    prefill fills every mechanical field, and the renderer refuses any TODO left in the context;
  * the figure has two axes, uses only palette colors, and labels the core-pair and base-peak ions;
  * the PDF renders with a Playwright Chromium when that is the only browser, and the overflow
    check passes.

Same caveat as test_all.py: synthetic spectra validate the plumbing, not the biology.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.dirname(HERE)
sys.path.insert(0, SCRIPTS)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(SCRIPTS, "report_template"))

import annotate_spectrum  # noqa: E402
import context_cache  # noqa: E402
import extract_context  # noqa: E402
import formula_table  # noqa: E402
import plot_spectrum  # noqa: E402
import prefill_context  # noqa: E402
import render_report  # noqa: E402
import spectrum_io  # noqa: E402
import synthetic  # noqa: E402
from spectrum_io import Spectrum  # noqa: E402

TARGET_SCAN = 2100
PRECURSOR = 516.2993          # taurocholic acid [M+H]+ (C26H45NO7S + H)
N_DECOYS = 30

# Ring-derived dust ions (odd-mass C/H/O cations) and the trihydroxy core pair.
RING = [105.0699, 107.0855, 119.0855, 121.1012, 133.1012, 135.1168, 145.1012, 147.1168,
        159.1168, 161.1325, 173.1325, 175.1481, 199.1481, 209.1325, 213.1638]


def _target() -> Spectrum:
    peaks = {mz: 6e3 + 300 * i for i, mz in enumerate(RING)}
    peaks.update({337.2526: 3.0e4, 319.2420: 1.6e4, 126.0219: 4.0e4, 462.2673: 1.0e5})
    mz = np.array(sorted(peaks))
    return Spectrum(mz=mz, intensity=np.array([peaks[m] for m in mz]), scan=TARGET_SCAN, ms_level=2,
                    precursor_mz=PRECURSOR, precursor_charge=1, rt_seconds=400.0, polarity="positive",
                    collision_energy=35.0)


def _decoy(i: int, rt: float, precursor: float) -> Spectrum:
    rng = np.random.default_rng(i)
    mz = np.sort(rng.uniform(80, precursor - 5, 25))
    return Spectrum(mz=mz, intensity=rng.uniform(1e3, 1e5, 25), scan=1000 + 10 * i, ms_level=2,
                    precursor_mz=precursor, precursor_charge=1, rt_seconds=rt, polarity="positive",
                    collision_energy=35.0)


def _fixture(tmp: str) -> str:
    """~60 spectra: decoys spread over 0-900 s, two co-eluting MS2 near the target, and one later
    MS2 on the same precursor (outside the window, so only the whole-run pass sees it)."""
    spectra = [_decoy(i, 20.0 + 30.0 * i, 300.0 + 7 * i) for i in range(N_DECOYS)]
    spectra.append(_target())
    spectra.append(_decoy(97, 404.0, 450.1234))                 # co-isolated, other precursor
    spectra.append(_decoy(98, 397.0, PRECURSOR))                 # same precursor, inside the window
    spectra.append(_decoy(99, 850.0, PRECURSOR))                 # same precursor, far away
    spectra[-3].scan, spectra[-2].scan, spectra[-1].scan = 2101, 2099, 2900
    spectra.sort(key=lambda s: s.rt_seconds)
    path = os.path.join(tmp, "Mice_StomachConts_synthetic.mzML")
    synthetic.write_synthetic_mzml(path, spectra)
    return path


_STATE: dict = {}


def _run_fast_path() -> dict:
    """Run every fast-path step once and share the outputs between the tests."""
    if _STATE:
        return _STATE
    tmp = tempfile.mkdtemp(prefix="ba_fastpath_")
    mzml = _fixture(tmp)
    out = os.path.join(tmp, "out")
    extract_context.extract(mzml, TARGET_SCAN, out)
    ctx_json = os.path.join(out, f"context_{TARGET_SCAN}.json")
    prepass_json = os.path.join(out, "prepass.json")
    md = os.path.join(out, "prepass.md")
    assert annotate_spectrum.main(["--context", ctx_json, "--json-out", prepass_json, "--md-out", md]) == 0
    assert formula_table.main(["--context", ctx_json]) == 0
    png = os.path.join(out, f"spectrum_{TARGET_SCAN}.png")
    assert plot_spectrum.main(["--context", ctx_json, "--evidence", prepass_json, "--out", png]) == 0
    prefill = os.path.join(out, "ctx_prefill.json")
    assert prefill_context.main(["--prepass", prepass_json, "--formula", os.path.join(out, "formula_table.json"),
                                 "--context", ctx_json, "--out", prefill]) == 0
    _STATE.update(tmp=tmp, mzml=mzml, out=out, ctx_json=ctx_json, prepass_json=prepass_json, md=md,
                  png=png, prefill=prefill)
    return _STATE


# --------------------------------------------------------------------------- B: one read

def test_indexed_read_parses_only_the_neighbourhood():
    s = _run_fast_path()
    with spectrum_io.IndexedMzml(s["mzml"]) as reader:
        total = len(reader)
        target, ms1, ms2 = reader.neighbourhood(TARGET_SCAN, 10.0)
        parsed = reader.n_parsed
    assert target.scan == TARGET_SCAN and target.ms_level == 2
    assert total >= 60, total
    assert parsed <= 12, f"parsed {parsed} of {total} spectra -- the whole file was read"
    everything = list(spectrum_io.iter_mzml(s["mzml"]))
    expected = {x.scan for x in everything if x.ms_level == 2 and abs(x.rt_seconds - 400.0) <= 10.0}
    assert {x.scan for x in ms2} == expected                          # +/-10 s window, nothing else
    assert {2099, 2101, TARGET_SCAN} <= expected
    assert ms1, "nearest MS1 not fetched"


def test_load_mzml_scan_does_not_iterate_the_file():
    s = _run_fast_path()
    calls = []
    original = spectrum_io.iter_mzml
    spectrum_io.iter_mzml = lambda *a, **k: calls.append(1) or original(*a, **k)
    try:
        assert spectrum_io.load_mzml_scan(s["mzml"], TARGET_SCAN).scan == TARGET_SCAN
    finally:
        spectrum_io.iter_mzml = original
    assert not calls


def test_prepass_identical_to_the_whole_file_read():
    s = _run_fast_path()
    everything = list(spectrum_io.iter_mzml(s["mzml"]))
    target = next(x for x in everything if x.scan == TARGET_SCAN)
    old = annotate_spectrum.annotate(target, [x for x in everything if x.ms_level == 1],
                                     [x for x in everything if x.ms_level == 2])
    with open(s["prepass_json"]) as handle:
        new = json.load(handle)
    old = json.loads(json.dumps(old))
    new["input"]["source"] = old["input"]["source"]
    assert old == new


def test_cache_has_xics_and_same_precursor_scans():
    s = _run_fast_path()
    cache = context_cache.ContextCache(s["ctx_json"])
    labels = [t["label"] for t in cache.meta["xic"]["traces"]]
    assert labels == ["[M+H]+", "[M+NH4]+", "[M+Na]+", "[M+K]+", "[M+H-H2O]+"]
    precursor_trace = cache.meta["xic"]["traces"][0]
    assert any(abs(p["rt_min"] - 400 / 60) <= 0.1 for p in precursor_trace["peaks"])
    assert {x["scan"] for x in cache.meta["same_precursor_ms2"]} == {2099, 2900}
    assert cache.meta["run"]["length_min"] > 14


def test_markdown_and_json_written_in_one_run_without_engine_noise():
    s = _run_fast_path()
    assert os.path.getsize(s["md"]) > 0 and os.path.getsize(s["prepass_json"]) > 0
    proc = subprocess.run([sys.executable, os.path.join(SCRIPTS, "annotate_spectrum.py"), "--context", s["ctx_json"],
                           "--json-out", os.path.join(s["out"], "p2.json"), "--engine", "both"],
                          capture_output=True, text=True)
    assert "TOTAL QUERIES" not in proc.stdout, proc.stdout[:300]
    assert "engines" in proc.stdout


# --------------------------------------------------------------------------- C: prefill

MECHANICAL = ("precursor_rows", "collision_energy_note", "spectrum_image_src", "spectrum_caption",
              "confirmatory_evidence_rows", "exclusionary_evidence_rows", "validation_pass_text",
              "parity_check_text", "chromatography_rows", "footer_text")
TODO_FIELDS = {"annotation_statement_prefix", "annotation_statement_desc", "annotation_statement_name",
               "annotation_statement_suffix", "aspect_rows", "skeleton_note", "cargo_evidence_groups",
               "unresolved_aspects", "species_context_text", "species_context_rows[1].finding",
               "species_context_rows[2].finding", "species_context_followups", "decision_tree",
               "decision_tree_verdict", "final_structures"}


def _prefill() -> dict:
    with open(_run_fast_path()["prefill"]) as handle:
        return json.load(handle)


def test_prefill_fills_every_mechanical_field():
    ctx = _prefill()
    for key in MECHANICAL:
        assert ctx.get(key), f"{key} not filled"
        if key != "confirmatory_evidence_rows":      # its precursor-arithmetic row asks for one judgment
            assert prefill_context.TODO not in json.dumps(ctx[key]), f"{key} still has a TODO"
    rows = ctx["confirmatory_evidence_rows"]
    assert [r for r in rows if prefill_context.TODO in json.dumps(r)] == [r for r in rows
                                                                          if str(r.get("mz", "")).endswith("(neutral)")]
    assert [r["id"] for r in rows] == [f"C{i}" for i in range(1, len(rows) + 1)]
    assert rows[0]["role"] == "core" and rows[0]["mz"] == ["337.2526", "319.2420"]
    assert any(r.get("mz", "").endswith("(neutral)") for r in rows if isinstance(r.get("mz"), str))
    assert ctx["exclusionary_evidence_rows"][0]["id"] == "X1"
    assert any("[M+NH4]+" in r["not_observed"] for r in ctx["exclusionary_evidence_rows"])   # ammonium row
    assert ctx["species_context_rows"][0]["part"] == "Host prior"
    assert "Mouse" in ctx["species_context_rows"][0]["finding"]
    assert ctx["_next_ids"] == {"C": len(rows) + 1, "X": len(ctx["exclusionary_evidence_rows"]) + 1, "A": 1}
    assert "Collision energy 35" in ctx["collision_energy_note"]


def test_prefill_rows_carry_the_specialist_quotes_and_tags():
    ctx = _prefill()
    rows = ctx["confirmatory_evidence_rows"]
    assert rows[0]["quote_ids"] == ["core_pair"]
    assert "the more hydroxyls, the smaller the number" in rows[0]["interpretation"]
    assert "[Transcript-UCSD9]" in rows[0]["source"]
    dust = next(r for r in rows if str(r["mz"]).endswith("ring ions"))
    assert "the dust tells you where the things are attached" in dust["interpretation"]
    taurine = [r for r in rows if "126.0219" in r["mz"]]
    assert taurine and all("a dead giveaway" in r["interpretation"] and "[Notebook p.16]" in r["source"]
                           for r in taurine)
    absent = next(r for r in ctx["exclusionary_evidence_rows"] if "[M+NH4]+" in r["not_observed"])
    assert "What we don't see is informative as well." in absent["rules_out"]
    ketone = next(r for r in ctx["exclusionary_evidence_rows"] if "309.2570" in r["not_observed"])
    assert "big 309" in ketone["rules_out"] and "[Notebook p.28/31]" in ketone["source"]


def test_prefill_marks_exactly_the_judgment_fields_todo():
    todos = set(prefill_context.find_todos(_prefill()))
    judgment = {t for t in todos if not t.startswith(("confirmatory_evidence_rows", "tree_stall_section"))}
    assert judgment == TODO_FIELDS, judgment ^ TODO_FIELDS


def test_renderer_refuses_any_todo():
    s = _run_fast_path()
    proc = subprocess.run([sys.executable, os.path.join(SCRIPTS, "report_template", "render_report.py"),
                           "--context", s["prefill"], "--out", os.path.join(s["out"], "r")],
                          capture_output=True, text=True)
    assert proc.returncode == 1
    assert "TODO" in proc.stderr and "aspect_rows" in proc.stderr
    assert not os.path.exists(os.path.join(s["out"], "r.pdf"))


# --------------------------------------------------------------------------- E: figure

def test_figure_two_axes_palette_colors_and_labels():
    s = _run_fast_path()
    with open(os.path.splitext(s["png"])[0] + ".json") as handle:
        info = json.load(handle)
    palette = plot_spectrum.load_palette()
    allowed = {spec["color"].lower() for spec in palette["roles"].values()} | {palette["unassigned_peak_color"].lower()}
    assert info["n_axes"] == 2
    assert set(c.lower() for c in info["drawn_colors"]) <= allowed | {"#000000", "#ffffff"}, info["drawn_colors"]
    assert {337.2526, 319.242} <= set(info["labels_top"])            # core pair
    assert info["base_peak_mz"] in info["labels_top"]                 # base peak
    assert {337.2526, 319.242} <= set(info["labels_zoom"])
    assert info["zoom"] == [95.0, 345.0]


# --------------------------------------------------------------------------- D: PDF + overflow

def _filled_context() -> dict:
    ctx = _prefill()
    ctx.update({
        "annotation_statement_prefix": "C24oic(OH)3-tau", "annotation_statement_desc": "synthetic test",
        "annotation_statement_name": "a synthetic taurine conjugate", "annotation_statement_suffix": "(test).",
        "aspect_rows": [{"aspect": "Bile acid", "call": "Yes", "tier": "tentative"}],
        "skeleton_note": "", "cargo_evidence_groups": [], "unresolved_aspects": [{"title": "Test.", "text": "Synthetic."}],
        "species_context_text": "Prior, not evidence.", "species_context_followups": [],
        "decision_tree": {"label": "MS2", "role": "structure", "children": [
            {"label": "Core pair", "role": "core", "verdict": "pass", "evidence": ["C1"]}]},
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


def test_pdf_renders_with_playwright_chromium_and_overflow_passes():
    s = _run_fast_path()
    pw = render_report._playwright_chromes()
    if not pw:
        print("SKIP  no Playwright Chromium on this machine")
        return
    # Hide every other browser: only the Playwright build may be found.
    saved = {k: os.environ.get(k) for k in ("PATH", "BILE_ACID_CHROME")}
    os.environ["PATH"] = os.path.dirname(sys.executable)
    os.environ.pop("BILE_ACID_CHROME", None)
    try:
        chrome = render_report.find_chrome()
        assert chrome in pw, chrome
        ctx_path = os.path.join(s["out"], "ctx.json")
        with open(ctx_path, "w") as handle:
            json.dump(_filled_context(), handle)
        stem = os.path.join(s["out"], "report")
        assert render_report.main(["--context", ctx_path, "--out", stem, "--pdf"]) == 0
        with open(stem + ".pdf", "rb") as handle:
            assert handle.read(5) == b"%PDF-"
        assert render_report.check_overflow(chrome, stem + ".html") == []
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


def test_overflow_check_flags_a_wide_table():
    pw = render_report.find_chrome()
    if not pw:
        print("SKIP  no Chrome")
        return
    s = _run_fast_path()
    ctx = _filled_context()
    ctx["confirmatory_evidence_rows"][0]["interpretation"] = '<span style="display:inline-block;width:1500px">x</span>'
    path = os.path.join(s["out"], "wide.json")
    with open(path, "w") as handle:
        json.dump(ctx, handle)
    assert render_report.main(["--context", path, "--out", os.path.join(s["out"], "wide"), "--no-overflow-check"]) == 0
    warnings = render_report.check_overflow(pw, os.path.join(s["out"], "wide.html"))
    assert warnings and "Confirmatory" in warnings[0], warnings


# --------------------------------------------------------------------------- run time

def test_run_time_is_recorded_and_printed_in_the_report():
    import datetime as dt

    s = _run_fast_path()
    ctx = _prefill()
    started = ctx["annotation_started_at"]
    assert started and started.endswith("Z")
    now = dt.datetime.fromisoformat(started.replace("Z", "+00:00")) + dt.timedelta(minutes=3, seconds=12)
    assert render_report.run_time_text(ctx, now=now).startswith("Run time: 3 min 12 s, start to finish")
    assert render_report.run_time_text({}).startswith("Run time: not recorded")
    assert "1 h 0 min 5 s" in render_report.run_time_text({"annotation_started_at": "2026-10-12T10:00:00Z"},
                                                          now=dt.datetime(2026, 10, 12, 11, 0, 5, tzinfo=dt.timezone.utc))
    html_path = os.path.join(s["out"], "report.html")
    if os.path.exists(html_path):            # written by the PDF test
        with open(html_path, encoding="utf-8") as handle:
            assert "Run time:" in handle.read() and "start to finish" in open(html_path, encoding="utf-8").read()


def test_started_at_is_taken_from_the_command_line():
    s = _run_fast_path()
    out = os.path.join(s["tmp"], "out2")
    assert extract_context.main(["--mzml", s["mzml"], "--scan", str(TARGET_SCAN), "--out-dir", out,
                                 "--started-at", "2026-10-12T21:03:05Z"]) == 0
    assert context_cache.ContextCache(os.path.join(out, f"context_{TARGET_SCAN}.json")).meta["started_at"] \
        == "2026-10-12T21:03:05Z"


# --------------------------------------------------------------------------- A: setup

def test_setup_env_installs_nothing_when_all_present():
    proc = subprocess.run(["bash", os.path.join(SCRIPTS, "setup_env.sh")], capture_output=True, text=True, timeout=120)
    assert proc.returncode == 0, proc.stderr
    assert "all packages present" in proc.stdout


def _main() -> int:
    tests = [(name, obj) for name, obj in sorted(globals().items()) if name.startswith("test_") and callable(obj)]
    failures = []
    for name, test in tests:
        try:
            test()
            print(f"PASS  {name}")
        except Exception as exc:  # noqa: BLE001
            failures.append((name, exc))
            print(f"FAIL  {name}: {type(exc).__name__}: {exc}")
    if _STATE.get("tmp"):
        shutil.rmtree(_STATE["tmp"], ignore_errors=True)
    print(f"\n{len(tests) - len(failures)}/{len(tests)} passed")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(_main())
