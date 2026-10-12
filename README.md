# Bile Acid MS/MS Annotation

A Claude skill for annotating MS2 (MS/MS) spectra suspected to be bile acids or
bile alcohols. Given a spectrum, it works out the hydroxylation count, the
conjugate or cargo, the core carbon number and, where the evidence supports it,
the hydroxylation position and isomer. It uses diagnostic fragment ions and
ratios from peer-reviewed literature, a specialist's lab notebook and interview
transcripts.

Every claim in a report is cited to its source and graded by confidence
(`confirmed` / `probable` / `tentative` / `unresolved`). When the evidence does
not support a call, the skill reports "cannot determine" rather than guessing.

The skill's instructions live in [`SKILL.md`](SKILL.md).

## Inputs

Any of the following, optionally with GNPS2 outputs:

- an **mzML file plus a scan number** (preferred: the only input from which the
  ion form can be measured rather than assumed)
- an **MGF file plus a scan number**
- a **peak list** (TSV/CSV of m/z and intensity, or pasted text) with its
  precursor m/z

Optional GNPS2 context: a molecular-network `.graphml`, library matches, and a
feature (quant) table with peak areas. Library matches are treated as
hypotheses to check, never as ground truth.

## What it produces

A PDF report built from `scripts/report_template/report_template.html`, with
fixed sections: input summary, annotated spectrum, proposed annotation with
confidence tiers, confirmatory and exclusionary evidence tables, unresolved
aspects, taxonomic and chromatographic context, and a diagnostic decision tree.

## How it works

1. **Deterministic pre-pass** (`scripts/`): runs the validated MassQL rule sets
   against the spectrum, so the bile-acid consistency check (core ion pair plus
   the m/z 100–250 "dust" region), core class, hydroxylation count and isomer
   bin come from code rather than from reading peaks by eye.
2. **Reasoning workflow** (`SKILL.md`): conjugate identification,
   stereochemistry, validation, structural description and reconciliation with
   any GNPS2 library matches, each checked against the reference files.
3. **Report**: the results are assembled into a context JSON and rendered to PDF.

Most rules were built in **positive-mode ESI**. Negative-mode spectra are
processed but capped at `tentative`.

## Repository layout

| Path | Contents |
|---|---|
| `SKILL.md` | The skill: workflow, input handling, output format, when to ask the user |
| `references/` | Diagnostic rules, cargo fragments, carbon-count query table, position and stereochemistry rules, dust-region rules, glossary and citations |
| `scripts/` | Pre-pass CLIs (`annotate_spectrum.py`, `batch_screen.py`), MassQL rules, classification tree, report renderer and tests. See [`scripts/README.md`](scripts/README.md) |
| `assets/` | Published MassQL query table, core structure diagrams, Orbitrap reference libraries, precursor tables, plate extractions and session transcripts |

## Running the scripts

```bash
pip install -r scripts/requirements.txt

# mzML + scan number
python3 scripts/annotate_spectrum.py --mzml <file.mzML> --scan <N> --markdown

# peak list
python3 scripts/annotate_spectrum.py --peaks <file-or-text> --precursor <mz> --markdown

# whole-file screen
python3 scripts/batch_screen.py --mzml <file.mzML> --out results.tsv
```

PDF reports need headless Chrome/Chromium or, as a fallback,
`pip install weasyprint`. On Python 3.9, use `pip install pyteomics==4.7.5`.

## Installing the skill

`scripts/bundle_skill.sh` runs the tests and, if they pass, zips the skill into
a self-contained bundle that can be uploaded to Claude as a skill.

```bash
./scripts/bundle_skill.sh bile-acid-msms-annotation.zip
```

## Changelog

- **`update-skill-description` branch:** the `description` field in `SKILL.md`
  was replaced with the placeholder `test`. Claude uses this field to decide
  when to load the skill, so with the placeholder it will rarely be picked up
  automatically; it can still be invoked by name. Restore a full description
  before merging if the skill should trigger on its own.
