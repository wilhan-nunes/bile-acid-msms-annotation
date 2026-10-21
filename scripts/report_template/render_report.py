#!/usr/bin/env python3
"""Render report_template.html against a JSON context and produce the HTML report.

    python render_report.py --context example_context.json --out example_report [--pdf]

This writes example_report.html (the default deliverable; Sections 1-3, 9 and 10 open,
the rest collapsed). With --pdf it also writes example_report.pdf, on demand, from a copy
with every section expanded: rendered by headless Chrome/Chromium, with WeasyPrint as a
fallback; if neither is available the command fails loudly, keeps the HTML, and exits
non-zero rather than quietly handing back HTML only.

The context JSON schema is documented by example_context.json. Three things in it
are checked before anything is rendered, because the Section 9 decision tree is
only useful if it stays traceable to the rest of the report:

  * every evidence row has a unique `id` (C1.. confirmatory, X1.. exclusionary, A1.. cargo evidence)
  * cargo-evidence rows cite only existing C/X ids, and never carry status `ruled_out`
    and a `role` from spectrum_palette.json;
  * every decision_tree node has a `role`, and every id in its `evidence` list
    exists in one of the two evidence tables;
  * colors are never written in the context - they are resolved from the palette,
    the same palette the annotated spectrum in Section 2 must be drawn with;
  * `final_structures` (Section 10) is present: a list of structures, or [] with
    `final_structures_reason`. Entries final_structures.py has not drawn yet are drawn here.
  * when a graphml was supplied, the Section 11 analog table (`network_analogs`, N1..) is present,
    every cited N id exists, no network value in the text is typed in by hand, and every N row
    still matches the graphml, which is read again (scripts/network_check.py). Tree nodes may
    cite N ids only with verdict `neutral`: network analogs are context, never evidence.
  * an id cited in prose as `[#C3]` exists; it renders as a chip linking to its row, as the
    tree and cargo chips do.

Before rendering, every confirmatory and exclusionary row gets the specialist quote and the
transcript/notebook tags that fit it (scripts/specialist_quotes.py), so a row written by hand
carries them as the prefilled rows do.

`spectrum_image_src` should point at the annotated-spectrum PNG for that scan; by
default it is embedded as a base64 data URI so the HTML is a single portable file.
"""

from __future__ import annotations

import argparse
import base64
import glob
import json
import re
import mimetypes
import os
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import jinja2

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

import network_check  # noqa: E402
import specialist_quotes  # noqa: E402
DEFAULT_TEMPLATE = os.path.join(HERE, "report_template.html")
DEFAULT_PALETTE = os.path.join(HERE, "spectrum_palette.json")

TIERS = ("confirmed", "probable", "tentative", "unresolved")
SPECIES_CONTEXT_PARTS = ("Host prior", "Expected producer", "Plausible route")
# Ruled-out candidates are deliberately absent: they belong in the exclusionary table only.
CARGO_STATUSES = ("supported", "favoured", "possible", "disfavoured", "unresolved")
EVIDENCE_TABLES = ("confirmatory_evidence_rows", "exclusionary_evidence_rows")
# An evidence id cited in prose, e.g. "see [#A1]–[#A2]"; rendered as a chip linking to its row.
# Bare "C3" stays text: it is as often carbon 3 as row C3.
CITE_RE = re.compile(r"\[#([CXAN]\d+)\]")

CHROME_NAMES = ("google-chrome", "google-chrome-stable", "chromium", "chromium-browser", "chrome", "msedge")
CHROME_MAC_APPS = (
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    "/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge",
)


class ContextError(ValueError):
    """The report context is inconsistent; fix it rather than render a misleading report."""


class PdfEngineError(RuntimeError):
    """No PDF engine is available, or the one that ran did not produce a valid PDF."""


# --------------------------------------------------------------------------- context


def load_palette(path: str = DEFAULT_PALETTE) -> dict:
    with open(path, "r", encoding="utf-8") as handle:
        return json.load(handle)


def _role_color(roles: dict, role, where: str) -> str:
    if role not in roles:
        raise ContextError(f"{where}: unknown role {role!r}; palette roles are {sorted(roles)}")
    return roles[role]["color"]


def _walk(node: dict):
    yield node
    for child in node.get("children", []):
        yield from _walk(child)


def tree_evidence_warnings(evidence_rows: list, tree_nodes: list) -> list:
    """Return human-readable warnings about how well the tree covers the evidence tables.

    evidence_rows: every confirmatory and exclusionary row, already carrying its
                   resolved `id`, `role` and `color`.
    tree_nodes:    every node in the decision tree (root, branches and leaves),
                   already carrying `role`, `color` and `evidence` (a list of ids).

    Structural errors (unknown ids or roles, missing tree, duplicate ids) are raised
    elsewhere; this hook is only for the *judgement* calls, and its warnings are
    printed to stderr but never block the report.

    TODO(human): decide what "the tree is faithful to the evidence tables" means here.
    Candidates: (a) a row that no node cites, (b) a node whose role color is shared by
    none of the rows it cites, which is exactly the drift between Sections 2, 4 and 9
    that the palette exists to prevent, (c) a leaf with a verdict but no evidence.
    Return one string per problem; return [] to accept everything.
    """
    return []


TODO_MARK = "TODO:"


def find_todos(obj, path: str = "") -> list:
    """Paths of every string that still contains 'TODO:' (keys starting with '_' are agent notes, skipped)."""
    found = []
    if isinstance(obj, dict):
        for key, value in obj.items():
            if not str(key).startswith("_"):
                found += find_todos(value, f"{path}.{key}" if path else str(key))
    elif isinstance(obj, list):
        for index, value in enumerate(obj):
            found += find_todos(value, f"{path}[{index}]")
    elif isinstance(obj, str) and TODO_MARK in obj:
        found.append(path)
    return found


def resolve_context(context: dict, palette: dict) -> dict:
    """Attach colors and evidence links from the palette; raise ContextError on any inconsistency."""
    todos = find_todos(context)
    if todos:
        raise ContextError(f"{len(todos)} field(s) still marked TODO (written by prefill_context.py for you to "
                           "fill): " + ", ".join(todos))
    # Section 10 (SKILL.md Step 11) is part of every report: the structures the reasoning supports,
    # or the reason none can be drawn.
    structures = context.get("final_structures")
    if not isinstance(structures, list):
        raise ContextError("final_structures is required: Section 10 is part of every report. Give one entry per "
                           "structure still in play, a partial structure when no compound can be named (SKILL.md "
                           "Step 11), or [] with final_structures_reason saying why no structure can be drawn")
    if not structures and not str(context.get("final_structures_reason") or "").strip():
        raise ContextError("final_structures is []: give final_structures_reason, saying why no structure can be drawn")
    roles = palette["roles"]
    try:
        specialist_quotes.attach_all(context)
    except KeyError as exc:
        raise ContextError(str(exc.args[0])) from None

    evidence = {}
    for table in EVIDENCE_TABLES:
        for index, row in enumerate(context.get(table, [])):
            where = f"{table}[{index}]"
            for field in ("id", "role"):
                if field not in row:
                    raise ContextError(f"{where}: missing required field {field!r}")
            if row["id"] in evidence:
                raise ContextError(f"{where}: duplicate evidence id {row['id']!r}")
            row["color"] = _role_color(roles, row["role"], f"{where} ({row['id']})")
            evidence[row["id"]] = row

    # Section 4 cargo-evidence table (A1..): each row cites C/X rows, and is itself citable by the tree
    cargo_ids = []
    for g_index, group in enumerate(context.get("cargo_evidence_groups", [])):
        for index, row in enumerate(group.get("rows", [])):
            where = f"cargo_evidence_groups[{g_index}].rows[{index}]"
            for field in ("id", "candidate", "status", "tier"):
                if field not in row:
                    raise ContextError(f"{where}: missing required field {field!r}")
            if row["status"] == "ruled_out":
                raise ContextError(f"{where} ({row['id']}): ruled-out candidates are not listed in the cargo "
                                   "table; keep them as an exclusionary (X) row only")
            if row["status"] not in CARGO_STATUSES:
                raise ContextError(f"{where}: status must be one of {CARGO_STATUSES}, got {row['status']!r}")
            if row["tier"] not in TIERS:
                raise ContextError(f"{where}: tier must be one of {TIERS}, got {row['tier']!r}")
            if row["id"] in evidence:
                raise ContextError(f"{where}: duplicate evidence id {row['id']!r}")
            role = row.get("role") or "cargo"
            row["role"] = role
            row["color"] = _role_color(roles, role, f"{where} ({row['id']})")
            cargo_ids.append(row)
    for row in cargo_ids:
        for side in ("for_refs", "against_refs"):
            unknown = [ref for ref in row.get(side, []) if ref not in evidence]
            if unknown:
                raise ContextError(f"cargo row {row['id']}: {side} cites ids in neither C/X table: {unknown}")
            row[side + "_resolved"] = [{"id": ref, "color": evidence[ref]["color"]} for ref in row.get(side, [])]
    for row in cargo_ids:
        evidence[row["id"]] = row

    tree = context.get("decision_tree")
    if not tree:
        raise ContextError(
            "decision_tree is required: Section 9 is part of every report. "
            "See example_context.json for the shape."
        )

    try:
        network_check.validate(context)
    except network_check.NetworkContextError as exc:
        raise ContextError(str(exc)) from None
    network_ids = set(((context.get("network_analogs") or {}).get("index") or {}))
    network_color = _role_color(roles, "structure", "network analog chips")
    context["network_chip_color"] = network_color

    used_roles = {row["role"] for row in evidence.values()}
    for node in _walk(tree):
        where = f"decision_tree node {node.get('label')!r}"
        if "role" not in node:
            raise ContextError(f"{where}: missing required field 'role'")
        node["color"] = _role_color(roles, node["role"], where)
        cited_n = [ref for ref in node.get("evidence", []) if ref in network_ids]
        if cited_n and node.get("verdict") != "neutral":
            raise ContextError(f"{where}: cites network analogs {cited_n}, which are context only; such a node "
                               "must have verdict 'neutral'")
        unknown = [ref for ref in node.get("evidence", []) if ref not in evidence and ref not in network_ids]
        if unknown:
            raise ContextError(f"{where}: cites evidence ids that are in neither table: {unknown}")
        node["evidence_refs"] = [{"id": ref, "color": network_color if ref in network_ids else evidence[ref]["color"]}
                                 for ref in node.get("evidence", [])]
        used_roles.add(node["role"])

    cite_colors = {ref: row["color"] for ref, row in evidence.items()}
    cite_colors.update({ref: network_color for ref in network_ids})
    unknown = sorted(set(CITE_RE.findall(json.dumps(context, ensure_ascii=False))) - set(cite_colors))
    if unknown:
        raise ContextError(f"[#…] citations name evidence ids that are in no table: {unknown}")
    context["cite_colors"] = cite_colors

    # Section 7 (source_and_diet_context.md §3): host prior / expected producer / plausible route
    parts = [row.get("part") for row in context.get("species_context_rows", [])]
    for index, row in enumerate(context.get("species_context_rows", [])):
        for field in ("part", "finding"):
            if field not in row:
                raise ContextError(f"species_context_rows[{index}]: missing required field {field!r}")
    if parts and parts[:3] != list(SPECIES_CONTEXT_PARTS):
        raise ContextError(f"species_context_rows must start with the parts {SPECIES_CONTEXT_PARTS} in that order, got {parts}")

    verdict = context.get("decision_tree_verdict")
    if verdict and verdict.get("tier") not in TIERS:
        raise ContextError(f"decision_tree_verdict.tier must be one of {TIERS}, got {verdict.get('tier')!r}")

    context["tree_legend"] = [
        {"label": spec["label"], "color": spec["color"]} for role, spec in roles.items() if role in used_roles
    ]

    for warning in tree_evidence_warnings(list(evidence.values()), list(_walk(tree))):
        print(f"warning: {warning}", file=sys.stderr)
    return context


def run_time_text(context: dict, now=None) -> str:
    """'Run time: 3 min 12 s, start to finish (…)', from annotation_started_at to now (render time)."""
    import datetime as dt

    started = context.get("annotation_started_at")
    if not started:
        return "Run time: not recorded (no annotation_started_at in the context)"
    try:
        t0 = dt.datetime.fromisoformat(str(started).replace("Z", "+00:00"))
    except ValueError:
        return f"Run time: not recorded (unreadable annotation_started_at {started!r})"
    if t0.tzinfo is None:
        t0 = t0.replace(tzinfo=dt.timezone.utc)
    now = now or dt.datetime.now(dt.timezone.utc)
    seconds = max(0, int(round((now - t0).total_seconds())))
    hours, rest = divmod(seconds, 3600)
    minutes, secs = divmod(rest, 60)
    span = (f"{hours} h {minutes} min {secs} s" if hours else f"{minutes} min {secs} s" if minutes else f"{secs} s")
    return (f"Run time: {span}, start to finish (started {t0.strftime('%Y-%m-%d %H:%M:%S')} UTC, "
            f"report rendered {now.astimezone(dt.timezone.utc).strftime('%Y-%m-%d %H:%M:%S')} UTC)")


def caption_warning(context: dict, base_dir: str) -> str | None:
    """plot_spectrum.py writes <png>.json with the caption that matches the drawn zoom; warn when the
    context's spectrum_caption says something else (e.g. the figure was redrawn after prefill)."""
    src = context.get("spectrum_image_src")
    if not src or src.startswith("data:"):
        return None
    sidecar = os.path.splitext(src if os.path.isabs(src) else os.path.join(base_dir, src))[0] + ".json"
    if not os.path.isfile(sidecar):
        return None
    with open(sidecar, encoding="utf-8") as handle:
        drawn = json.load(handle).get("caption")
    if drawn and context.get("spectrum_caption") != drawn:
        return ("spectrum_caption does not match the figure (it was drawn with a different zoom); "
                f"use: {drawn}")
    return None


def embed_image(context: dict, base_dir: str) -> None:
    src = context.get("spectrum_image_src")
    if not src or src.startswith("data:"):
        return
    image_path = src if os.path.isabs(src) else os.path.join(base_dir, src)
    mime, _ = mimetypes.guess_type(image_path)
    with open(image_path, "rb") as handle:
        encoded = base64.b64encode(handle.read()).decode("ascii")
    context["spectrum_image_src"] = f"data:{mime or 'image/png'};base64,{encoded}"


def draw_final_structures(context: dict, base_dir: str, lookup: bool = True) -> None:
    """Run final_structures.py on Section 10 entries it has not processed yet, so a report never goes
    out with its structures undrawn. Raises ContextError on a bad entry.

    It runs in a child process: RDKit and WeasyPrint load conflicting native libraries, and importing
    WeasyPrint after RDKit in one process crashes it (segmentation fault)."""
    structures = context.get("final_structures")
    if not isinstance(structures, list) or all(isinstance(s, dict) and s.get("svg") for s in structures):
        return
    script = os.path.join(os.path.dirname(HERE), "final_structures.py")
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "structures.json")
        with open(path, "w", encoding="utf-8") as handle:
            json.dump({"final_structures": structures}, handle, ensure_ascii=False)
        cmd = [sys.executable, script, "--context", path,
               "--pubchem-cache", os.path.join(base_dir, "pubchem_cache.json")] + ([] if lookup else ["--no-pubchem"])
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            raise ContextError("final_structures: " + (proc.stderr.strip() or proc.stdout.strip())
                               .removeprefix("error: "))
        with open(path, encoding="utf-8") as handle:
            context["final_structures"] = json.load(handle)["final_structures"]
    print(f"final_structures: drew {len(structures)} structure(s) for Section 10 (final_structures.py had not run; "
          "run it with --cache to check each mass against the precursor)")
    if proc.stderr.strip():
        print(proc.stderr.strip(), file=sys.stderr)


def render_html(context: dict, template_path: str = DEFAULT_TEMPLATE) -> str:
    env = jinja2.Environment(
        loader=jinja2.FileSystemLoader(os.path.dirname(template_path)),
        autoescape=jinja2.select_autoescape(["html"]),
        undefined=jinja2.StrictUndefined if os.environ.get("REPORT_STRICT") else jinja2.Undefined,
    )
    html = env.get_template(os.path.basename(template_path)).render(**context)
    colors = context.get("cite_colors") or {}
    return CITE_RE.sub(lambda m: f'<a class="ref" href="#ev-{m.group(1)}" style="background: {colors[m.group(1)]};">'
                                 f"{m.group(1)}</a>" if m.group(1) in colors else m.group(0), html)


# --------------------------------------------------------------------------- PDF


def _playwright_chromes() -> list:
    """Chromium builds installed by Playwright (`playwright install chromium`).

    Searched under /opt/pw-browsers, $PLAYWRIGHT_BROWSERS_PATH and the per-user Playwright cache.
    headless_shell is preferred over the full Chromium: it is built for --print-to-pdf, and the full
    build can start but never write the PDF in sandboxed shells (each attempt then waits out the
    timeout). Newest build first."""
    roots = []
    for root in (os.environ.get("PLAYWRIGHT_BROWSERS_PATH"), "/opt/pw-browsers",
                 os.path.expanduser("~/.cache/ms-playwright"),
                 os.path.expanduser("~/Library/Caches/ms-playwright")):
        if root and root not in roots and os.path.isdir(root):
            roots.append(root)
    full, shell = [], []
    for root in roots:
        full += glob.glob(os.path.join(root, "chromium-*", "chrome-linux", "chrome"))
        full += glob.glob(os.path.join(root, "chromium-*", "chrome-linux64", "chrome"))
        full += glob.glob(os.path.join(root, "chromium-*", "chrome-mac*", "Chromium.app", "Contents", "MacOS", "Chromium"))
        shell += glob.glob(os.path.join(root, "chromium_headless_shell-*", "chrome-linux", "headless_shell"))
        shell += glob.glob(os.path.join(root, "chromium_headless_shell-*", "chrome-*", "chrome-headless-shell"))
    by_build = lambda p: [int(x) for x in re.findall(r"-(\d+)", p)[:1]] or [0]
    return sorted(shell, key=by_build, reverse=True) + sorted(full, key=by_build, reverse=True)


def find_chrome() -> str | None:
    """Locate a Chrome/Chromium/Edge binary: $BILE_ACID_CHROME, then PATH, then macOS app bundles,
    then any Playwright-installed Chromium (so the PDF does not fall back to WeasyPrint, or fail,
    on machines that only have Playwright's browser)."""
    candidates = [os.environ.get("BILE_ACID_CHROME")]
    candidates += [shutil.which(name) for name in CHROME_NAMES]
    candidates += list(CHROME_MAC_APPS)
    candidates += _playwright_chromes()
    for candidate in candidates:
        if candidate and os.path.isfile(candidate) and os.access(candidate, os.X_OK):
            return candidate
    return None


def _check_pdf(pdf_path: str, engine: str) -> None:
    if not os.path.isfile(pdf_path) or os.path.getsize(pdf_path) == 0:
        raise PdfEngineError(f"{engine} ran but wrote no PDF to {pdf_path}")
    with open(pdf_path, "rb") as handle:
        if handle.read(5) != b"%PDF-":
            raise PdfEngineError(f"{engine} wrote {pdf_path}, but it is not a PDF")


def _wait_for_stable_file(path: str, proc: subprocess.Popen, timeout: float) -> bool:
    """True once `path` exists and has kept the same non-zero size for ~1 s (i.e. Chrome finished writing)."""
    deadline = time.monotonic() + timeout
    last_size, stable_since = -1, None
    while time.monotonic() < deadline:
        size = os.path.getsize(path) if os.path.isfile(path) else 0
        if size > 0 and size == last_size:
            stable_since = stable_since or time.monotonic()
            if time.monotonic() - stable_since >= 1.0:
                return True
        else:
            last_size, stable_since = size, None
        if proc.poll() not in (None, 0):
            return False  # Chrome died before writing anything useful
        time.sleep(0.25)
    return False


def pdf_via_chrome(chrome: str, html_path: str, pdf_path: str, timeout: float = 120.0) -> None:
    # Chrome's headless --print-to-pdf can write the file and then linger (child processes keep
    # its pipes open), so `subprocess.run` would block forever. Instead: send its output to a
    # file, wait for the PDF to stop growing, then stop Chrome's whole process group ourselves.
    if os.path.exists(pdf_path):
        os.remove(pdf_path)  # never mistake a stale PDF from an earlier run for this run's output
    with tempfile.TemporaryDirectory() as profile:
        cmd = [
            chrome, "--headless", "--disable-gpu", "--no-pdf-header-footer",
            f"--user-data-dir={profile}", f"--print-to-pdf={pdf_path}",
            Path(html_path).resolve().as_uri(),
        ]
        if hasattr(os, "geteuid") and os.geteuid() == 0:  # containers/CI run as root; Chrome refuses without this
            cmd.insert(2, "--no-sandbox")
        log_path = os.path.join(profile, "chrome.log")
        with open(log_path, "w") as log:
            proc = subprocess.Popen(cmd, stdout=log, stderr=log, start_new_session=True)
            try:
                finished = _wait_for_stable_file(pdf_path, proc, timeout)
            finally:
                if proc.poll() is None:
                    os.killpg(proc.pid, signal.SIGTERM)
                    try:
                        proc.wait(timeout=5)
                    except subprocess.TimeoutExpired:
                        os.killpg(proc.pid, signal.SIGKILL)
        if not finished:
            with open(log_path) as log:
                raise PdfEngineError(f"{chrome} produced no PDF within {timeout:.0f}s: {log.read().strip()[-400:]}")
    _check_pdf(pdf_path, "Chrome")


def pdf_via_weasyprint(html_path: str, pdf_path: str) -> None:
    import weasyprint  # imported lazily: optional dependency

    weasyprint.HTML(filename=html_path).write_pdf(pdf_path)
    _check_pdf(pdf_path, "WeasyPrint")


def write_pdf(html_path: str, pdf_path: str) -> str:
    """Render html_path to pdf_path; return the name of the engine used."""
    failures = []
    chrome = find_chrome()
    if chrome:
        try:
            pdf_via_chrome(chrome, html_path, pdf_path)
            return "chrome"
        except (PdfEngineError, subprocess.TimeoutExpired) as exc:
            failures.append(f"Chrome ({chrome}): {exc}")
    try:
        pdf_via_weasyprint(html_path, pdf_path)
        return "weasyprint"
    except ImportError:
        failures.append("WeasyPrint: not installed")
    except Exception as exc:  # WeasyPrint raises assorted errors when pango/cairo libs are missing
        failures.append(f"WeasyPrint: {exc}")
    raise PdfEngineError(
        "could not produce a PDF. " + " | ".join(failures) + ". Install Google Chrome or Chromium "
        "(or set BILE_ACID_CHROME to its binary), or `pip install weasyprint`."
    )


# --------------------------------------------------------------------------- overflow check

# Letter page minus the 0.5 in @page margins, in CSS px (96/in): what the PDF lays out into.
PRINT_CONTENT_WIDTH_PX = int((8.5 - 1.0) * 96)
_OVERFLOW_SCRIPT = """
<script>
window.addEventListener('load', function () {
  document.querySelectorAll('details').forEach(function (d) { d.open = true; });  // measure collapsed sections too
  var limit = document.body.getBoundingClientRect().right + 1, out = [];
  var sel = 'table, figure, figure img, .tree-wrap, .tree, .tree-verdict-box, .legend, pre';
  document.querySelectorAll(sel).forEach(function (el) {
    var r = el.getBoundingClientRect();
    var over = Math.max(r.right - limit, el.scrollWidth - el.clientWidth);
    if (over > 1) {
      var head = '', p = el;
      while (p && !head) { p = p.previousElementSibling || p.parentElement; if (p && /^(H[23]|SUMMARY)$/.test(p.tagName)) head = p.textContent.trim(); }
      out.push({element: el.tagName.toLowerCase() + (el.className ? '.' + el.className.split(' ')[0] : ''),
                section: head.slice(0, 60), overflow_px: Math.round(over), width_px: Math.round(r.width)});
    }
  });
  var pre = document.createElement('pre'); pre.id = '__overflow__';
  pre.textContent = JSON.stringify(out); document.body.appendChild(pre);
});
</script>
"""


def check_overflow(chrome: str, html_path: str, timeout: float = 60.0) -> list | None:
    """Lay the report out at the PDF's content width (print CSS applied) in headless Chrome and
    return one warning per table / figure / tree wider than the page. None if the check could not run."""
    with open(html_path, encoding="utf-8") as handle:
        html = handle.read()
    # Apply the print rules on screen so the layout matches the PDF, then add the measuring script.
    html = html.replace("@media print {", "@media all {").replace("</body>", _OVERFLOW_SCRIPT + "</body>")
    with tempfile.TemporaryDirectory() as tmp:
        probe = os.path.join(tmp, "probe.html")
        with open(probe, "w", encoding="utf-8") as handle:
            handle.write(html)
        cmd = [chrome, "--headless", "--disable-gpu", f"--user-data-dir={tmp}/profile",
               f"--window-size={PRINT_CONTENT_WIDTH_PX},1200", "--hide-scrollbars",
               "--virtual-time-budget=3000", "--dump-dom", Path(probe).resolve().as_uri()]
        if hasattr(os, "geteuid") and os.geteuid() == 0:
            cmd.insert(2, "--no-sandbox")
        out_path = os.path.join(tmp, "dom.html")
        with open(out_path, "w") as out, open(os.devnull, "w") as err:
            proc = subprocess.Popen(cmd, stdout=out, stderr=err, start_new_session=True)
            try:
                proc.wait(timeout=timeout)
            except subprocess.TimeoutExpired:
                os.killpg(proc.pid, signal.SIGKILL)
                return None
        with open(out_path, encoding="utf-8", errors="replace") as handle:
            dom = handle.read()
    match = re.search(r'<pre id="__overflow__">(.*?)</pre>', dom, re.S)
    if not match:
        return None
    import html as html_lib

    items = json.loads(html_lib.unescape(match.group(1)))
    return [f"{i['element']} in “{i['section'] or 'top of report'}” is {i['overflow_px']} px wider than "
            f"the page ({i['width_px']} px vs {PRINT_CONTENT_WIDTH_PX} px)" for i in items]


# --------------------------------------------------------------------------- CLI


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--template", default=DEFAULT_TEMPLATE)
    parser.add_argument("--palette", default=DEFAULT_PALETTE, help="role -> color palette shared with the spectrum plot")
    parser.add_argument("--context", required=True, help="JSON file matching example_context.json's schema")
    parser.add_argument("--out", help="output path; its extension is ignored - writes <stem>.html, and <stem>.pdf "
                                      "with --pdf (default: <context stem> next to the context file)")
    parser.add_argument("--pdf", action="store_true",
                        help="also write <stem>.pdf (on demand; the HTML is the default deliverable)")
    parser.add_argument("--html-only", action="store_true", help=argparse.SUPPRESS)  # no-op: HTML only is the default
    parser.add_argument("--no-overflow-check", action="store_true",
                        help="skip the headless-Chrome check for tables/figures wider than the page")
    parser.add_argument("--no-pubchem", action="store_true",
                        help="when Section 10 structures are drawn here, standardize their names offline")
    parser.add_argument("--no-embed-image", action="store_true",
                        help="leave spectrum_image_src as-is instead of inlining it as a data URI")
    parser.add_argument("--graphml", help="the network graphml, when it has moved since prefill (the Section 11 "
                                          "analog rows are checked against it)")
    return parser


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)

    with open(args.context, "r", encoding="utf-8") as handle:
        context = json.load(handle)

    stem = os.path.splitext(args.out or os.path.splitext(args.context)[0])[0]
    html_path, pdf_path = stem + ".html", stem + ".pdf"

    base_dir = os.path.dirname(os.path.abspath(args.context))
    mismatch = caption_warning(context, base_dir)
    if mismatch:
        print(f"warning: {mismatch}", file=sys.stderr)
    if not args.no_embed_image:
        embed_image(context, base_dir=base_dir)
    if args.pdf:
        context.setdefault("pdf_href", os.path.basename(pdf_path))

    try:
        resolve_context(context, load_palette(args.palette))
        try:
            network_check.recheck_graphml(context, args.graphml)
        except (network_check.NetworkContextError, network_check.gnps2_io.InputFormatError) as exc:
            raise ContextError(str(exc)) from None
        draw_final_structures(context, base_dir, lookup=not args.no_pubchem)   # only once the context is valid
    except ContextError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    context["run_time_text"] = run_time_text(context)
    print(context["run_time_text"])

    with open(html_path, "w", encoding="utf-8") as handle:
        handle.write(render_html(context, args.template))
    print(f"wrote {html_path}")

    if not args.pdf:
        return 0
    # The PDF and the overflow check use a copy with every section expanded (a collapsed <details>
    # would print as a bare heading), written next to the HTML so relative paths resolve the same.
    expanded_path = stem + ".expanded.html"
    try:
        with open(expanded_path, "w", encoding="utf-8") as handle:
            handle.write(render_html(dict(context, expand_all=True), args.template))
        try:
            engine = write_pdf(expanded_path, pdf_path)
        except PdfEngineError as exc:
            print(f"error: {exc}\nThe HTML was kept at {html_path}, but NO PDF was produced.", file=sys.stderr)
            return 2
        print(f"wrote {pdf_path} (via {engine})")
        if args.no_overflow_check:
            return 0
        chrome = find_chrome()
        warnings = check_overflow(chrome, expanded_path) if chrome else None
    finally:
        os.remove(expanded_path)
    if warnings is None:
        print("overflow check: not run (needs Chrome/Chromium)" if not chrome else "overflow check: could not run")
    elif warnings:
        for warning in warnings:
            print(f"overflow: {warning}")
        print(f"overflow check: {len(warnings)} element(s) wider than the page -- shorten or split those cells "
              "(lists in mz/pct_base/assignment/calc/ppm stack one value per line); the PDF was still written")
    else:
        print("overflow check: passed (no table or figure wider than the page)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
