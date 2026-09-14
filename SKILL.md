---
name: bile-acid-msms-annotation
description: Annotate a query MS2/MS-MS spectrum (an mzML file plus a scan number, an MGF plus a scan number, a TSV of m/z + intensity, or a pasted list of m/z/intensity pairs) suspected to be a bile acid or bile alcohol. Identifies hydroxylation count, conjugate/cargo type, core carbon number, and (where evidence supports it) hydroxylation position and isomer identity, using diagnostic fragment ions and ratios documented in peer-reviewed literature, a specialist's lab notebook, and interview transcripts. Every claim is cited to its source and graded by confidence; explicitly reports "cannot determine" rather than guessing. Use whenever the user provides bile-acid-suspected MS2 peak data and asks for structural annotation/identification.
---

# Bile Acid MS/MS Annotation

## Core concept — read this first

This skill provides **rule-based, literature- and specialist-grounded annotation reasoning** for bile acid (and bile alcohol) MS2 spectra. It is not a generic structure-elucidation tool and does not invent structures. Every diagnostic call must trace to a specific fragment ion, ion pair, or ratio documented in one of the reference files below, each carrying a source citation and confidence tier (see `references/citations.md`).

**Hard constraint: never fabricate an annotation.** If the evidence needed for a step is missing, ambiguous, or contradictory, say so explicitly in that step's output ("cannot determine X from this spectrum — [reason]") rather than proposing a best guess dressed up as a conclusion. Distinguish confirmed / probable / tentative / unresolved throughout (mirroring the specialist's own notebook convention — see `references/nomenclature_glossary.md`).

**Do not assume anything about the input that isn't stated or inferable.** If precursor m/z, ion mode, adduct, or collision energy materially change the interpretation and cannot be inferred from the data given, ask the user rather than guessing (see "When to ask the user" below).

## Reference files (load on demand, not all at once)

| File | Use for |
|---|---|
| `references/citations.md` | Source tags and confidence-tier definitions — read once at the start of any annotation session |
| `references/diagnostic_core_ions.md` | Step 1–2: confirming bile-acid core, hydroxylation count, ketone-mimicry, bile-alcohol confound |
| `references/conjugate_fragments.md` | Step 3: taurine/glycine/amino-acid/polyamine/sulfate/glucuronide cargo identification |
| `references/carbon_count_massql_table.md` | Step 4: exact query ions for C23/C24/C26/C27/C28 core-carbon-count classes |
| `references/core_structure_reference.md` | Translating fragment-based conclusions into a skeleton/structure description |
| `references/hydroxylation_position_rules.md` | Step 5: the "dust" region, the validated MassQL filtering tree, ketone-position localization |
| `references/stereochemistry_and_caveats.md` | Step 6–7: alpha/beta limitations, mass-defect/parity validation, all documented pitfalls — **read before finalizing any report** |
| `references/nomenclature_glossary.md` | Naming conventions, taxonomic priors, non-bile-acid contaminant classes to rule out |
| `scripts/README.md` | The deterministic pre-pass: CLIs, query semantics, and what it does and does not cover |

Four source documents ship alongside these: `assets/ac5c05677_si_002.xlsx` (the published MassQL query table with per-step FDR/FNR, for borderline calls), `assets/structures.pdf` (core skeleton diagrams), `assets/bax-plate-extractions/` (BAXplate sample-manifest scan + prior transcription CSVs), and `assets/precursor-tables/` (precursor-mass reference-table scan + prior transcription CSVs, including the taurine-conjugate fragment ladders — see `references/citations.md`'s `[Notebook-PrecursorTables]` entry before citing). Other sources cited in `citations.md` live outside this skill and may not be present — see that file's "What ships with this skill" section before pointing a user at one.

## Deterministic pre-pass — run this first

`scripts/` executes the validated MassQL rule sets directly, so the count/class/isomer steps
come from code rather than from reading peaks by eye. **Always run it before starting the
reasoning workflow below**, whatever the input format:

```bash
cd .claude/skills/bile-acid-msms-annotation/scripts

# mzML + scan number — preferred: this is the only mode that can determine the ion form
python3 annotate_spectrum.py --mzml <file.mzML> --scan <N> --markdown

# MGF + scan number
python3 annotate_spectrum.py --mgf <file.mgf> --scan <N> --markdown

# bare peak list (TSV, CSV, or pasted text)
python3 annotate_spectrum.py --peaks <file-or-text> --precursor <mz> --markdown

# whole-file screen (core-class filter via the real massql engine, then annotation)
python3 batch_screen.py --mzml <file.mzML> --out results.tsv
```

See `scripts/README.md` for the query semantics and the full CLI. If the scripts cannot run
(missing `massql`/`pyteomics`), say so and fall back to manual reasoning — do not silently
skip the pre-pass and present the result as if it had run.

**What the pre-pass establishes** (use its JSON/Markdown as the factual substrate for
steps 1, 2, 4 and 5 — do not re-derive these by hand):

- bile-acid core check and hydroxylation count (core-class screening queries)
- core carbon class (C23 / C24 / C27 / aceto / C24-alkylamine / C28-alcohol)
- hydroxylation/ketone position to the extent the published tree reaches, with the evidence
  ions, mass errors, intensities and observed-vs-required ratios for every rule that fired
- **ion form** — charge from the MS1 isotope spacing and adduct from corroborating ions in
  the same MS1 scan (mzML input only)
- co-eluting MS2 at the same retention time: same-precursor scans (corroboration, e.g. other
  collision energies) and other-precursor scans (co-isolation, relevant when a spectrum looks
  chimeric)

**What it does NOT establish** — these remain your reasoning against the reference files:
step 3 (conjugate/cargo identification), step 6 (stereochemistry beyond the ratio rules
already in the catalog), step 7 (validation pass), step 8 (structural description).

**Reading its output honestly:**

- A terminal bin containing `|` (e.g. `Di-3,12b-OH|Di-7,12b-OH`) is an **ambiguity bin**, not
  a compound. Report the set, never one member of it.
- Everything in the report's `unresolved` list must appear in your "Unresolved aspects"
  section. A `null` or `unresolved` field is reported as unresolved — never smoothed over.
- No core-class hit means the spectrum shows no recognized bile-acid core. Say that plainly;
  do not annotate it as a bile acid on the strength of isomer queries alone.
- A `chimeric` flag means paths in more than one hydroxylation category were satisfied —
  check the co-eluting MS2 before treating the spectrum as one compound.
- `--engine both` cross-checks the transparent evaluator against the reference `massql`
  engine. If it reports a disagreement, the calls are unverified — say so rather than
  picking one engine's answer.

## Input handling

Accept whatever the user provides — an mzML or MGF file plus a scan number, a TSV of
`m/z, intensity` columns, a pasted peak list, or an MGF-style block. Steps:

0. **If an mzML file and scan number are available, prefer them** — that is the only input
   from which precursor m/z, retention time, polarity, collision energy and the ion form can
   be *determined* rather than assumed. If the user pastes a peak list but mentions having
   the source file, ask for the file and scan number.
1. Identify the **precursor m/z**: look for an explicit label (`precursor`, `parent`, `PEPMASS`, header metadata) first; only fall back to "highest m/z peak" if nothing is labeled, and say which method was used.
2. Identify **ion mode and adduct**: when the pre-pass returned an `ion_form` assessment with a `best` adduct, use it and cite its evidence (isotope spacing, corroborating MS1 ions) — that is measured, not assumed. Only when no MS1 was available, or the pre-pass reported the ion form as `unresolved`, fall back to the positive-mode ESI `[M+H]+` default (the convention used throughout the reference literature and notebook) — and then say explicitly that this was assumed, not given, and flag if the fragment evidence looks inconsistent with that assumption (e.g., systematic ~17 Da offsets suggesting `[M+NH4]+`, or fragment masses that only make sense in negative mode).
3. Identify **collision energy**, if given — needed to judge how much weight to put on `hydroxylation_position_rules.md` (see its §"Collision-energy dependence").
4. If precursor/adduct/mode genuinely cannot be inferred and the interpretation would materially change depending on it, ask the user before proceeding (see below) rather than picking an assumption silently.

## Step-by-step annotation workflow

Work through these steps in order; each step's output feeds the next, and each should independently state its confidence.

1. **Bile-acid-core check.** Look for a dehydrated-core ion pair (319/337, 321/339, 317/335, or 323/341 — see `diagnostic_core_ions.md` §1). Explicitly check for the bile-alcohol confound (ring ladder present, core pair/cargo absent — `diagnostic_core_ions.md` §3) and for non-bile-acid contaminant classes (PC/lysoPC, PEG, phthalate, acylcarnitine — `nomenclature_glossary.md`). If no core pair and no alternative explanation fits, state plainly that the spectrum does not match known bile-acid or bile-alcohol patterns — do not force an annotation.
2. **Hydroxylation count.** Read off the core pair; apply the ketone-mimicry check against the precursor mass (`diagnostic_core_ions.md` §1). State the count and whether a ketone substitution is suspected.
3. **Conjugate/cargo identification.** Scan for cargo ions (126.0225 taurine, 76/158 glycine, 90 alanine, 84/130 lysine, 172/128/154 putrescine, etc. — `conjugate_fragments.md`); use the odd/even parity check as a first-pass screen for any nitrogen-bearing cargo not in the table. Apply the formal amidate-confirmation rule (precursor − unmodified-BA mass) where useful. If no cargo ions are found, consider free/unconjugated, sulfate, or glucuronide (check for SO3H loss / 113 ion), and flag lower confidence per `conjugate_fragments.md` §"Free (unconjugated) bile acids."
4. **Core carbon count.** Use the side-chain-intact ion and/or the exact query ions in `carbon_count_massql_table.md` for the specific hydroxylation count already established; cross-check with the −14.0201 Da homolog-shift rule if no exact table entry exists for that carbon count.
5. **Hydroxylation/ketone position.** Read the tree path and terminal bin from the pre-pass (`classification` in its report), which executes exactly this filtering tree; use `hydroxylation_position_rules.md` to interpret what that bin means and to weigh the dust-region ratios the report shows. Report which terminal bin is reached, cite its published FDR if from `[Mohanty2026-AC]`, and explicitly flag any known-unresolvable case (e.g., C3 epimers, 3,12,16-(OH)3 vs. monoketone) rather than picking one arbitrarily.
6. **Stereochemistry (alpha/beta).** Attempt only where a validated ion-ratio rule exists (e.g., the 201/211 ratio) or where retention time on a known-comparable gradient supports it. Otherwise state explicitly: "not resolvable from MS/MS alone" (`stereochemistry_and_caveats.md` §1).
7. **Validation pass before finalizing.** Re-check every fragment used as evidence against the mass-defect/proton-count consistency test and the stated tolerance for its rule (`stereochemistry_and_caveats.md` §2). Drop or downgrade any "evidence" peak that fails this check.
8. **Structural description.** Translate the confirmed calls into a skeleton description using `core_structure_reference.md` and standard nomenclature (`nomenclature_glossary.md`), including the book's `CnHoic(OH)k-conjugate` shorthand where helpful.

## Output format

Produce a structured report:

- **Precursor / input summary** — precursor m/z, assumed or given adduct/mode, collision energy if known.
- **Proposed annotation** — class/name, with an overall **confidence tier**: `confirmed` (paper-validated FDR or exact-mass-verified match) / `probable` (multiple specialist-heuristic rules agree, no contradicting evidence) / `tentative` (single weak rule or partial evidence) / `unresolved` (insufficient or conflicting evidence — no annotation given).
- **Evidence table** — one row per diagnostic ion/ratio used: observed m/z → expected m/z (tolerance) → interpretation → source citation tag (e.g., `[Mohanty2026-AC]`, `[Notebook p.21]`, `[Specialist heuristic]`).
- **Unresolved aspects** — explicit list of anything not determinable from this spectrum (e.g., stereochemistry, a specific isomer bin, D-ring position), with the reason.
- **Species/taxonomic context used**, if any, clearly marked as a *prior*, not evidence.

## When to ask the user

- Precursor m/z, ion mode, or adduct cannot be inferred and materially changes the interpretation.
- The spectrum shows a genuinely novel fragment pattern with no matching rule in any reference file, and the user wants a full identification rather than "cannot annotate" (in that case, offer the fallback: propose that exact 4-decimal mass-matching against candidate elemental formulas, as illustrated by the specialist's cyclic-dipeptide worked example in `conjugate_fragments.md`, could be attempted, and ask whether the user wants that deeper, more speculative pass — clearly labeled as unconfirmed pending synthetic standard).
- Species/taxonomic origin is relevant to weighing a prior (`nomenclature_glossary.md`) but wasn't provided and would change which candidate is favored.
- Any point where proceeding would require guessing rather than citing a specific rule.
