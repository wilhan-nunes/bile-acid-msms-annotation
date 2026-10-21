# bile-acid-msms-annotation

A Claude skill that annotates MS/MS spectra suspected to be bile acids or bile alcohols. Given a
spectrum (mzML or MGF plus a scan number, a peak-list file, or pasted m/z–intensity pairs), and
optionally GNPS2 context (molecular-network graphml, library matches, feature table), it works out
what the evidence supports: whether this is a bile acid at all, the hydroxylation count, the
conjugate (cargo), the core carbon count and, where the ions allow it, hydroxyl positions and
isomer identity. Every call is tied to a diagnostic ion, ratio or rule from the peer-reviewed
literature, a specialist's lab notebook or interview transcripts, cited and graded
`confirmed` / `probable` / `tentative` / `unresolved`. Library matches are treated as hypotheses,
never as ground truth, and the skill says "cannot determine" rather than guessing.

The current version is in the `name:` line of [`SKILL.md`](SKILL.md) (for example
`bile-acid-msms-annotation-v5.1`); [`CHANGELOG.md`](CHANGELOG.md) records what changed in each
release, why, and the open TODOs.

## What you get

Each annotation is an HTML report (a PDF on request) in ten fixed sections, eleven with a network
graphml:

1. Precursor and input summary
2. Annotated MS/MS spectrum, coloured by ion family
3. Proposed annotation, one tier per aspect
4. Evidence tables: confirmatory, exclusionary, cargo evidence, validation pass
5. Automated tree outcome (or why it stalled)
6. Unresolved aspects
7. Species and diet context (a prior, never evidence)
8. Chromatographic context
9. Diagnostic decision tree, every node citing its evidence rows
10. Proposed final structures, drawn with RDKit in the standard bile-acid orientation, with
    standardized names; partial structures mark what the evidence cannot place
11. Network analogs (only when a graphml is supplied)

Each section is collapsible: 1, 2, 3, 9 and 10 are open by default, the rest closed. Printing
and the PDF show every section.

## Install it in Claude

### Claude apps (claude.ai, desktop)

1. Build the zip (below), or download a released one.
2. Turn on code execution: **Settings → Capabilities → Code execution and file creation**. The
   skill runs Python scripts and installs its packages (massql, pyteomics, RDKit, …) from PyPI on
   first use, which the default sandbox allows.
3. Upload the zip: **Settings → Capabilities → Skills → Upload skill**, and make sure the skill is
   switched on. On Team and Enterprise plans an owner may first need to enable skills for the
   organization.
4. Optional: PubChem lookups for Section 10 names need `pubchem.ncbi.nlm.nih.gov`, which the
   sandbox blocks by default. Without it the report still renders, with the cleaned names and a
   note saying PubChem was not reached. On Team and Enterprise plans an owner can add the domain
   to the allowed list.

A new version uploads alongside an older one when their `name:` differs, so switch off the old
version to be sure which one runs.

### Claude Code

Put the folder in a skills directory, for yourself (`~/.claude/skills/`) or for one project
(`<project>/.claude/skills/`):

```bash
git clone https://github.com/wilhan-nunes/bile-acid-msms-annotation.git \
    ~/.claude/skills/bile-acid-msms-annotation
cd ~/.claude/skills/bile-acid-msms-annotation/scripts && bash setup_env.sh
```

`setup_env.sh` installs only the missing Python packages and reports which PDF engine will be used
(headless Chrome/Chromium, or WeasyPrint as the fallback; needed only for `--pdf`). Start a new
Claude Code session and the skill is picked up.

## Use it

Ask Claude to annotate a spectrum and attach the data, for example:

- "Annotate scan 2588 in BAXplate23_B4.mzML as a possible bile acid."
- "Here is an MGF from GNPS2 with the library hits and the network graphml. What is feature 1432?"
- "Is this a bile acid? precursor 500.3040, positive mode" followed by a pasted peak list.

An mzML file with a scan number gives the most complete report: only it carries MS1, retention
time and chromatograms. With an MGF or a peak list, what the input cannot provide is reported as
unavailable, never invented. The skill asks only when the precursor, ion mode or adduct cannot be
inferred and the answer would change the interpretation. Give the animals' diet if a compound may
be diet-derived; the skill will not ask for it.

With a network graphml, the report adds a table of network analogs (Section 11): every node in the
query's component, the mass difference to each, read from the graphml's node m/z, and the candidate
modifications for that difference from the delta tables (bile-acid shifts, [NashDunn2024] and the
suspect-library deltas of [Bittremieux2023]). These rows are context, never evidence, and the
renderer refuses a report that states a network value not read from the file.

## Run it without Claude

The mechanical steps are plain scripts (`scripts/README.md` documents each one):

```bash
cd scripts
bash setup_env.sh
python3 extract_context.py --mzml <file.mzML> --scan <N> --out-dir OUT
python3 annotate_spectrum.py --context OUT/context_<N>.json --json-out OUT/prepass.json --md-out OUT/prepass.md
#   with GNPS2 files: add --graphml <network.graphml> [--feature-id N] [--quant ...] [--library-hits ...],
#   then check a proposed modification against the network analogs:
#   python3 delta_lookup.py --hypothesis sulfation --prepass OUT/prepass.json
python3 formula_table.py --context OUT/context_<N>.json
python3 plot_spectrum.py --context OUT/context_<N>.json --evidence OUT/prepass.json
python3 prefill_context.py --prepass OUT/prepass.json --formula OUT/formula_table.json \
    --context OUT/context_<N>.json --out OUT/ctx.json
# fill the "TODO:" fields in OUT/ctx.json (the reasoning: SKILL.md Steps 1-11), then
python3 final_structures.py --context OUT/ctx.json --cache OUT/context_<N>.json
python3 report_template/render_report.py --context OUT/ctx.json --out OUT/report_<N>   # OUT/report_<N>.html; add --pdf for a PDF too
```

The renderer refuses a context with any `TODO:` left, or with an inconsistent decision tree, rather
than produce a misleading report.

## Build the zip

```bash
bash scripts/bundle_skill.sh                     # writes ../bile-acid-msms-annotation.zip
bash scripts/bundle_skill.sh "$PWD/bile-acid-msms-annotation-v5.2.zip"
```

It checks that the required files are present and that the `SKILL.md` description fits Claude's
1024-character limit, runs the test suites, and zips the folder without `.git`, caches, earlier
bundles and local scratch (`temp/`, `test_reports/`, `Papers/`).

## Test it

```bash
cd scripts
for t in tests/test_*.py; do python3 "$t"; done
```

The tests use synthetic spectra and the worked example in `scripts/report_template/`; they need no
network. The real-PDF (`--pdf`) tests run when Chrome/Chromium or WeasyPrint is installed and print SKIP
otherwise.

## Repository layout

| Path | Contents |
|---|---|
| `SKILL.md` | The skill: workflow, rules for reading the evidence, report format. Claude reads this first. |
| `references/` | Decision rules, diagnostic ions, cargo fragments, caveats and citations, each with its source and confidence tier. `quick_rules.md` is the one-page index. |
| `scripts/` | The deterministic pipeline: input reading, MassQL pre-pass, formula table, spectrum plot, report prefill, Section 10 structures, renderer. |
| `scripts/rules/` | The MassQL query tables the pre-pass executes. |
| `scripts/report_template/` | Report template, worked example context, colour palette, renderer. |
| `scripts/metabolite_annotation_cleanup/` | Copy of the metabolite-annotation-cleanup skill's name-cleaning code, used for Section 10 names. Do not edit it here. |
| `scripts/tests/` | Test suites. |
| `assets/` | Source material: the published MassQL table, skeleton diagrams, notebook scans and their transcriptions, a bile-acid Orbitrap MS/MS library, session transcripts. |

The Hagey book volumes and the papers behind `references/` are not in the repository (size);
`references/citations.md` lists every source and says which ones ship here.
