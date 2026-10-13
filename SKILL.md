---
name: bile-acid-msms-annotation
description: "Annotate a query MS2/MS-MS spectrum (mzML or MGF plus a scan number, a TSV of m/z + intensity, or pasted m/z/intensity pairs) suspected to be a bile acid or bile alcohol, optionally with GNPS2 context: a molecular-network graphml, library matches, and a feature (quant) table with peak areas. Library matches are hypotheses, never ground truth. Identifies hydroxylation count, conjugate/cargo type, core carbon number, and (where evidence supports it) hydroxylation position and isomer identity, using diagnostic fragment ions and ratios from peer-reviewed literature, a specialist's lab notebook, and interview transcripts. Checks the dust region (m/z 100-250) before concluding a spectrum is not a bile acid. Every claim is cited and graded by confidence; reports \"cannot determine\" rather than guessing. Use whenever the user provides bile-acid-suspected MS2 peak data and asks for structural annotation/identification."
---

# Bile Acid MS/MS Annotation

## Core concept — read this first

This skill provides **rule-based, literature- and specialist-grounded annotation reasoning** for bile acid (and bile alcohol) MS2 spectra. It is not a generic structure-elucidation tool and does not invent structures. Every diagnostic call must trace to a specific fragment ion, ion pair, or ratio documented in one of the reference files below, each carrying a source citation and confidence tier (see `references/citations.md`).

**Hard constraint: never fabricate an annotation.** If the evidence needed for a step is missing, ambiguous, or contradictory, say so explicitly in that step's output ("cannot determine X from this spectrum — [reason]") rather than proposing a best guess dressed up as a conclusion. Distinguish confirmed / probable / tentative / unresolved throughout (mirroring the specialist's own notebook convention — see `references/nomenclature_glossary.md`).

**Do not assume anything about the input that isn't stated or inferable.** If precursor m/z, ion mode, adduct, or collision energy materially change the interpretation and cannot be inferred from the data given, ask the user rather than guessing (see "When to ask the user" below).

## Reference files (load on demand, not all at once)

**Read `references/quick_rules.md` first.** It lists every decision rule with its threshold and the file and section it comes from. Open a full reference file **only for the section a call actually depends on** — e.g. `dust_region_rules.md` §5a when ranking cargo candidates, `stereochemistry_and_caveats.md` §2a when a 0.016–0.021 Da miss appears — rather than reading every file end to end.

| File | Use for |
|---|---|
| `references/quick_rules.md` | **Read first.** One-page checklist of every rule: threshold + file/section to open when a call depends on it |
| `references/citations.md` | Source tags and confidence-tier definitions — read once at the start of any annotation session |
| `references/diagnostic_core_ions.md` | Step 1–2: confirming bile-acid core, hydroxylation count, ketone-mimicry, bile-alcohol confound |
| `references/conjugate_fragments.md` | Step 3: taurine/glycine/amino-acid/polyamine/sulfate/glucuronide cargo identification |
| `references/carbon_count_massql_table.md` | Step 4: exact query ions for C23/C24/C26/C27/C28 core-carbon-count classes |
| `references/core_structure_reference.md` | Translating fragment-based conclusions into a skeleton/structure description |
| `references/dust_region_rules.md` | **Step 1** (and **Step 3** for §5a candidate ranking): the dust-region consistency test (100–250, ≥7 odd-mass ring ions), the four-row pair/dust verdict matrix, mass-defect outliers (leak vs cargo), and the ammonium-adduct / blocked-carboxylate inference — **read before Step 1** |
| `references/hydroxylation_position_rules.md` | Step 5: the "dust" region, the validated MassQL filtering tree, ketone-position localization |
| `references/fragment_pattern_fingerprints.md` (+ `references/diagnostic_fragment_patterns.json`) | Step 5–6: granular relative-intensity "fingerprints" of the dust-region ion cluster (157/159/161 and neighbours) per position/stereo combination — supplementary to, never above, §B's paper-validated tree calls |
| `references/stereochemistry_and_caveats.md` | Step 3 and 6–7: alpha/beta limitations, mass-defect/parity validation, **§2a sulfur near-miss check (CHNOS element set, the 0.0178/0.0186 Da signature deltas, ³⁴S isotope)**, all documented pitfalls, **§1b RT-order corroboration against the internal Orbitrap library**, **§6 polarity scope (most rules are positive-mode)** — **read before finalizing any report** |
| `references/rt_order_reference.json` (+ `scripts/rt_order_context.py`, + `assets/orbitrap-library/`) | Step 6: per-run, RT-sorted list of already-identified bile acids, for the RT-order corroboration check — `stereochemistry_and_caveats.md` §1b, corroboration only, never standalone |
| `references/nomenclature_glossary.md` | Naming conventions, taxonomic priors, non-bile-acid contaminant classes to rule out |
| `references/source_and_diet_context.md` | Section 7: the three-part host prior / expected producer / plausible route, the **diet check** for compounds atypical for the host (e.g. fish-type conjugates in mice fed fish-meal chow), the verified-chow table, follow-ups — context only, never evidence |
| `scripts/README.md` | The deterministic pre-pass: CLIs, query semantics, and what it does and does not cover |
| `scripts/report_template/` | Step 10 / output: `report_template.html` (the outline for every report), `example_context.json` (schema by example), `spectrum_palette.json` (ion-family colors shared by spectrum, evidence tables and decision tree), `render_report.py` (validates, renders HTML, produces the PDF) |

Several source documents ship alongside these: `assets/ac5c05677_si_002.xlsx` (the published MassQL query table with per-step FDR/FNR, for borderline calls), `assets/structures.pdf` (core skeleton diagrams), `assets/bax-plate-extractions/` (BAXplate sample-manifest scan + prior transcription CSVs), `assets/precursor-tables/` (precursor-mass reference-table scan + prior transcription CSVs, including the taurine-conjugate fragment ladders — see `references/citations.md`'s `[Notebook-PrecursorTables]` entry before citing), and `assets/orbitrap-library/` (two bile-acid-only Orbitrap MGF libraries, real MS2 spectra matched to the raw mzML runs — see `references/citations.md`'s `[OrbitrapLibrary]` and `[OrbitrapLibrary-RTOrder]` entries; the latter also backs the RT-order corroboration check, `references/stereochemistry_and_caveats.md` §1b). Other sources cited in `citations.md` live outside this skill and may not be present — see that file's "What ships with this skill" section before pointing a user at one.

## Fast path — run this first, in this order

Every mechanical step is a bundled script; your job is Steps 1–9 of the reasoning and the fields
marked `TODO:`. Work in one output folder (`OUT`) and run from `scripts/`:

```bash
START=$(date -u +%Y-%m-%dT%H:%M:%SZ)                # the report's run time is measured from here
bash setup_env.sh                                   # once per session: installs only what is missing (~1 s when nothing is)
python3 extract_context.py --mzml <file.mzML> --scan <N> --out-dir OUT --started-at "$START"   # reads the mzML ONCE
python3 annotate_spectrum.py --context OUT/context_<N>.json \
    --json-out OUT/prepass.json --md-out OUT/prepass.md                     # pre-pass, both outputs in one run
python3 formula_table.py --context OUT/context_<N>.json                     # OUT/formula_table.tsv/.json (+ S near-miss, offset, 34S)
python3 plot_spectrum.py --context OUT/context_<N>.json --evidence OUT/prepass.json   # OUT/spectrum_<N>.png (Section 2)
python3 prefill_context.py --prepass OUT/prepass.json --formula OUT/formula_table.json \
    --context OUT/context_<N>.json --out OUT/ctx.json                       # every mechanical field filled; the rest "TODO:"
#   -> reason through Steps 1-9 below; fill ONLY the TODO fields in OUT/ctx.json and add rows from _next_ids;
#      place every item in _agent_notes (pre-pass "unresolved" -> Section 6); then delete _agent_notes if you like
#   -> if you highlighted new ions, redraw:  plot_spectrum.py --context ... --evidence OUT/ctx.json
python3 report_template/render_report.py --context OUT/ctx.json --out OUT/report_<N>   # PDF + HTML + overflow check
```

`adduct_context.py --context OUT/context_<N>.json --summary` prints the ammonium state and the
XIC peak table on their own (prefill already places both). MGF or peak-list input: run
`annotate_spectrum.py --mgf …/--peaks …` directly — the cache, formula table and figure need an mzML.

**Rules for the fast path:**

- **Do not write ad hoc scripts for anything these scripts cover** — formula assignment, sulfur
  checks, XICs, ammonium, the figure, evidence rows, the validation and parity text, rendering.
  If a bundled script is wrong or missing something, say so and fix the script; do not work
  around it with a one-off.
- **Do not re-read the mzML after `extract_context.py` has run.** Everything later reads the cache.
- **`--engine pure` is the default.** Run `annotate_spectrum.py --context … --engine both` only when a
  tree call is borderline (an observed ratio within 10% of a bound — prefill puts a note in
  `_agent_notes`) or when the user asks.
- `render_report.py` refuses to render while any `TODO:` remains, and after writing the PDF it
  checks every table and figure against the page width and prints any overflow — fix the cell it
  names instead of rasterizing pages to look.
- **Run time.** The report prints how long the annotation took, start to finish: from `--started-at`
  (or, if omitted, when `extract_context.py` started) to the moment `render_report.py` renders it.
  Prefill copies the start into `annotation_started_at`; for MGF or peak-list input set that field
  yourself (UTC, e.g. `2026-10-12T21:03:05Z`) when you start, or the report says "not recorded".
- Evidence ids are stable: prefill writes `C1…`, `X1…` in a fixed order and `_next_ids` gives the
  next free id, so add rows without renumbering.

## Deterministic pre-pass — what it runs and how to read it

`scripts/` executes the validated MassQL rule sets directly, so the count/class/isomer steps
come from code rather than from reading peaks by eye. **Always run it before starting the
reasoning workflow below**, whatever the input format (the Fast path above runs it from the cache):

```bash
cd .claude/skills/bile-acid-msms-annotation/scripts

# from the extract_context cache — preferred (the mzML is not read again)
python3 annotate_spectrum.py --context OUT/context_<N>.json --json-out OUT/prepass.json --md-out OUT/prepass.md

# mzML + scan number directly (indexed: only the scan, nearest MS1 and the ±10 s MS2 are read)
python3 annotate_spectrum.py --mzml <file.mzML> --scan <N> --markdown

# MGF + scan number
python3 annotate_spectrum.py --mgf <file.mgf> --scan <N> --markdown

# bare peak list (TSV, CSV, or pasted text)
python3 annotate_spectrum.py --peaks <file-or-text> --precursor <mz> --markdown

# GNPS2 context — any combination, all optional (context only; see "GNPS2 inputs" below)
python3 annotate_spectrum.py --mgf <feature.mgf> --scan <feature id> \
    --quant <feature_table.csv> --library-hits <libraryhits.tsv> --graphml <network.graphml> \
    --mobile-phase-ammonium yes|no|unknown --markdown
# add --feature-id N when the spectrum's GNPS2 feature/row ID is known (otherwise it is matched
# on precursor m/z + RT, and an ambiguous match is reported as ambiguous)

# whole-file screen (core-class filter via the real massql engine, then annotation)
python3 batch_screen.py --mzml <file.mzML> --out results.tsv
```

See `scripts/README.md` for the query semantics and the full CLI. If the scripts cannot run
(missing `massql`/`pyteomics`), say so and fall back to manual reasoning — do not silently
skip the pre-pass and present the result as if it had run.

**What the pre-pass establishes** (use its JSON/Markdown as the factual substrate for
steps 1, 2, 4 and 5 — do not re-derive these by hand):

- **bile-acid consistency** (`bile_acid_verdict`, `dust_region`): whether the diagnostic pair fired, whether ≥7 odd-mass ring ions sit in m/z 100–250, ¹³C peaks set aside, even-mass/nitrogen ions set aside as cargo-like, mass-defect outliers with their leak-vs-cargo action, and the precursor's free-vs-conjugated class
- **ammonium adduct among co-eluting ions** (`ammonium_adduct`): present / absent / ambiguous / not assessable / not applicable — and whether an absence is informative
- **GNPS2 context** (`gnps2`, only when supplied): how the spectrum was tied to a feature, quant summary and co-eluting features, network neighbours, and library hits reconciled against the verdict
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
already in the catalog), step 7 (validation pass), step 8 (structural description), step 9
(reconciling a library match with your own conclusion).

**Reading its output honestly:**

- A terminal bin containing `|` (e.g. `Di-3,12b-OH|Di-7,12b-OH`) is an **ambiguity bin**, not
  a compound. Report the set, never one member of it.
- Everything in the report's `unresolved` list must appear in your "Unresolved aspects"
  section. A `null` or `unresolved` field is reported as unresolved — never smoothed over.
- No core-class hit means no recognized bile-acid core **pair** — it does not yet mean "not a bile acid". Read `bile_acid_verdict`: the dust region decides what happens next (workflow Step 1). Never annotate a bile acid on the strength of isomer queries alone.
- `verdict.label = unresolved` with a reason is reported as unresolved. A negative-mode input is always gated (rules were built in positive mode): report the pre-pass output as unvalidated and cap confidence at `tentative`.
- An **ammonium `absent`** result means something only if `informative` is true; `not_assessable` means nothing may be inferred. It never names a substituent — but it **does rank candidates**: the specialist's general rule is that ammonium adducts are seen when a free carboxylic acid is present, so an informative absence argues against any candidate structure with a free –COOH (Step 3, `dust_region_rules.md` §5a). Also compare the ammonium result with the final annotation as a **consistency check** (a trend, not proof): adduct absent but the annotation has a free COOH, sulfate or phosphate → flag; adduct present but every acidic group blocked → flag; a taurine conjugate without an adduct → note only, no flag (`dust_region_rules.md` §5 item 5, `adduct_context.ammonium_consistency`). Flags never change a tier on their own.
- **Library matches are hypotheses.** The `reconciliation` field records agreement/conflict with the verdict; it never raises a tier and a high cosine is not evidence. A conflict is reported in the Unresolved list, not resolved in the library's favour.
- A `chimeric` flag means paths in more than one hydroxylation category were satisfied —
  check the co-eluting MS2 before treating the spectrum as one compound.
- `--engine both` cross-checks the transparent evaluator against the reference `massql`
  engine. Run it only for a borderline tree call (a ratio within 10% of a bound) or when the
  user asks. If it reports a disagreement, the calls are unverified — say so rather than
  picking one engine's answer.

## Input handling

Accept whatever the user provides — an mzML or MGF file plus a scan number, a TSV of
`m/z, intensity` columns, a pasted peak list, or an MGF-style block — **optionally together with GNPS2 outputs** (below). Steps:

0. **If an mzML file and scan number are available, prefer them** — that is the only input
   from which precursor m/z, retention time, polarity, collision energy and the ion form can
   be *determined* rather than assumed. If the user pastes a peak list but mentions having
   the source file, ask for the file and scan number.
1. Identify the **precursor m/z**: look for an explicit label (`precursor`, `parent`, `PEPMASS`, header metadata) first; only fall back to "highest m/z peak" if nothing is labeled, and say which method was used.
2. Identify **ion mode and adduct**: when the pre-pass returned an `ion_form` assessment with a `best` adduct, use it and cite its evidence (isotope spacing, corroborating MS1 ions) — that is measured, not assumed. Only when no MS1 was available, or the pre-pass reported the ion form as `unresolved`, fall back to the positive-mode ESI `[M+H]+` default (the convention used throughout the reference literature and notebook) — and then say explicitly that this was assumed, not given, and flag if the fragment evidence looks inconsistent with that assumption (e.g., systematic ~17 Da offsets suggesting `[M+NH4]+`, or fragment masses that only make sense in negative mode).
3. Identify **collision energy**, if given — needed to judge how much weight to put on `hydroxylation_position_rules.md` (see `stereochemistry_and_caveats.md` §4). **Always evaluate the dust region, whatever the energy**: below NCE ≈ 44–45 (e.g. HCD 35) expect fewer, weaker dust ions, but still count and read them, report the hints they give, and state the energy next to every dust-based call. Lower energy is a caveat, not a tier change — lower a tier only when the dust evidence itself is thin.
4. If precursor/adduct/mode genuinely cannot be inferred and the interpretation would materially change depending on it, ask the user before proceeding (see below) rather than picking an assumption silently.
5. **Diet (optional).** If the user gives the animals' diet (chow name or ingredient list), keep it for Section 7 (`source_and_diet_context.md`). Do not ask for it; if it is missing and the compound turns out atypical for the host, say so in the report.
6. **Polarity.** Rules in these references were built in **positive mode** (`stereochemistry_and_caveats.md` §6). For a negative-mode spectrum run the pre-pass but say every positive-derived rule is unvalidated there, cap confidence at `tentative`, and never state "not a bile acid" — state that no positive-mode-derived rule applies.

### GNPS2 inputs (all optional, any combination)

The user may also upload, alongside the spectrum or mzML+scan:

| Input | What it gives | What it must NOT be used as |
|---|---|---|
| **Network graphml** (`--graphml`) | node ↔ feature link, best ion/adduct, component, neighbours with cosine and Δm/z | an annotation of this node — a neighbour's library name is a hypothesis about relatedness |
| **Library matches** (`--library-hits`, or the library columns on the graphml node) | a candidate name, cosine, shared peaks, adduct | **ground truth.** Even a high-cosine match must pass through Steps 1–8 first |
| **Quant / feature table** (`--quant`; MZmine/IIMN `… Peak area`, or the aligned-features CSV) | co-eluting features (for the ammonium check and chimera/leak reasoning), ion-identity adduct labels, in-source-fragment flags, per-sample areas | structural evidence — areas say *how much*, not *what* |

Join: the spectrum is tied to a feature by explicit `--feature-id`, else by MGF scan number *when verified against the precursor m/z*, else by precursor m/z + RT. An ambiguous match is reported as ambiguous; do not pick a candidate. If the user supplies a library file but no feature id and no table to match against, ask for the feature id.

**Mobile-phase ammonium** (`--mobile-phase-ammonium yes|no|unknown`): use it if the user states it, but **do not ask**. When it is not stated, assume some ammonium is present (most acetonitrile-containing buffers carry some) and say in the report that it was assumed. Only a mobile phase known to lack ammonium (`no`) makes an absent adduct uninformative.

## Step-by-step annotation workflow

Work through these steps in order; each step's output feeds the next, and each should independently state its confidence.

1. **Is there any evidence for a bile acid? (core pair, then dust).** Read `references/dust_region_rules.md` first, then the pre-pass's `bile_acid_verdict` and `dust_region`. Look for a dehydrated-core ion pair (319/337, 321/339, 317/335, or 323/341 — `diagnostic_core_ions.md` §1) **and** the dust region (m/z 100–250: ≥7 odd-mass ring-derived ions; even-mass ions are nitrogen-bearing cargo and are set aside). Apply the matrix:
   - **pair + dust** → bile-acid evidence present; grade normally.
   - **pair, no dust** → **still a bile acid** (energy likely went to the cargo); every dust-ratio rule then cannot fire, so position calls are `unresolved`.
   - **no pair, dust passes** → *bile-acid-like from the dust alone*, `tentative` at most. Before reporting it, run the bile-alcohol confound (`diagnostic_core_ions.md` §3) and the non-bile-acid classes (PC/lysoPC, PEG, phthalate, acylcarnitine — `nomenclature_glossary.md`; phenolic/3-keto-Δ4 steroid markers — `hydroxylation_position_rules.md` §D).
   - **no pair, no dust** → say exactly: *"The data are not consistent with anything we know about bile acids at the moment."* Propose no structure. This is a statement about current knowledge, not a proof.
   Then handle **mass-defect outliers**: an ion whose decimal fits no formula is **excluded as a co-eluting leak** if the precursor is an unconjugated bile acid, kept as a **candidate cargo ion** (→ Step 3) if the precursor is a conjugate, and left unresolved if the precursor class is unknown/ambiguous. Read the ammonium result the same way it is defined: absence counts only if the data could have shown the adduct. This step only counts and classifies the dust ions; their relative-intensity *shape* is read later, in Steps 5–6, against `hydroxylation_position_rules.md` §A and the fingerprint library (`references/fragment_pattern_fingerprints.md`).
2. **Hydroxylation count.** Read off the core pair; apply the ketone-mimicry check against the precursor mass (`diagnostic_core_ions.md` §1). State the count and whether a ketone substitution is suspected.
3. **Conjugate/cargo identification.** Scan for cargo ions (126.0225 taurine, 76/158 glycine, 90 alanine, 84/130 lysine, 172/128/154 putrescine, etc. — `conjugate_fragments.md`); use the odd/even parity check as a first-pass screen for any nitrogen-bearing cargo not in the table. Apply the formal amidate-confirmation rule (precursor − unmodified-BA mass) where useful. Start from what Step 1 already set aside: the pre-pass's nitrogen/sulfur-bearing dust ions and any `candidate_cargo_ion` outliers. Isobaric cargo pairs (e.g. C24 + glycine vs C23 + alanine) are reported together, not collapsed. When fitting a formula to an unknown cargo or neutral loss, search **C, H, N, O and S**; if the best plausible CHNO formula is off by 0.016–0.021 Da, run the **sulfur near-miss check** (`stereochemistry_and_caveats.md` §2a, `dust_region.sulfur_near_miss`): prefer an S formula that fits, use the precursor and cargo-retaining fragments vs cargo-free ions to place the sulfur (`systematic_offset`), check the ³⁴S A+2 peak when MS1 is available (`s34_check`), and never accept a CHNO cargo that carries an unexplained systematic error — downgrade it and list the S alternative in the cargo-evidence table, with errors in Da and ppm. If no cargo ions are found, consider free/unconjugated, sulfate, or glucuronide (check for SO3H loss / 113 ion), and flag lower confidence per `conjugate_fragments.md` §"Free (unconjugated) bile acids."
   **When the cargo (or a cargo sub-unit) is fixed only to a formula with several candidate identities, rank the candidates with the ammonium result before calling them indistinguishable** (`dust_region_rules.md` §5a). Write each candidate as the whole intact molecule, count its free acidic groups (free –COOH, –SO₃H, glucuronide –COOH, phosphate), and apply the pre-pass's `ammonium_adduct` state: an informative *absence* disfavours (mobile phase `unknown`) or rules out (mobile phase `yes`) the free-acid candidates and favours blocked ones (esters, amides, lactones); a *presence* does the reverse unless a group common to all candidates explains it. Example: a C₆H₁₃NO₃ unit amidated to Met with no `[M+NH4]+` among the co-eluting ions → a threonine ethyl / serine propyl ester is favoured over a free hydroxy-leucine/norleucine. Pick *among* blocked candidates only with fragment evidence. Record every candidate still in play for each cargo question — with its evidence for and against — in the Section 4 cargo-evidence table; candidates you rule out go to the exclusionary table instead.
4. **Core carbon count.** Use the side-chain-intact ion and/or the exact query ions in `carbon_count_massql_table.md` for the specific hydroxylation count already established; cross-check with the −14.0201 Da homolog-shift rule if no exact table entry exists for that carbon count.
5. **Hydroxylation/ketone position.** Read the tree path and terminal bin from the pre-pass (`classification` in its report), which executes exactly this filtering tree; use `hydroxylation_position_rules.md` to interpret what that bin means and to weigh the dust-region ratios the report shows. Report which terminal bin is reached, cite its published FDR if from `[Mohanty2026-AC]`, and explicitly flag any known-unresolvable case (e.g., C3 epimers, 3,12,16-(OH)3 vs. monoketone) rather than picking one arbitrarily. Where the tree doesn't reach (e.g. 23R vs 23S, 16α, Δ5), or as a secondary corroboration/conflict check, compare the dust cluster's relative-intensity shape against `references/fragment_pattern_fingerprints.md`'s library — never above `tentative`, and any disagreement with that file's own §A grid is reported as a conflict, not resolved.
   **m/z 209.1325 (C16H17+).** If it is prominent, state its structural meaning in the evidence row, not just its size: five conjugated C=C in rings A/B/C ⇒ for a monohydroxy-diketo call, the OH and both ketones are in A/B/C (strong positional evidence); for any other call, two extra ring C=C in A/B/C (rarer, ~10%). Its absence rules nothing out. The old "2 OH in ring A" and "12α vs 12β" readings are retired (`hydroxylation_position_rules.md` §D.1).
6. **Stereochemistry (alpha/beta).** Attempt only where a validated ion-ratio rule exists (e.g., the 201/211 ratio), where retention time on a known-comparable gradient supports it, or where the fingerprint library (`references/fragment_pattern_fingerprints.md`) gives a `medium`-confidence match — each capped at the tier its own source allows. Otherwise state explicitly: "not resolvable from MS/MS alone" (`stereochemistry_and_caveats.md` §1).
   **RT-order corroboration, if the query spectrum's FILENAME matches a run in the internal Orbitrap library** (`stereochemistry_and_caveats.md` §1b): once a candidate identity is on the table from Steps 1–5, run `scripts/rt_order_context.py --filename <FILENAME> --rt <query_rt_min>` and check whether the candidate's expected elution position is consistent with its RT-neighbouring, already-identified compounds *from that same run*. Report agreement as corroboration (never raising the tier above what Steps 1–5 support) and disagreement as a conflict in Unresolved — never as a standalone identification, and never across different FILENAMEs/runs.
7. **Validation pass before finalizing.** Re-check every fragment used as evidence against the mass-defect/proton-count consistency test and the stated tolerance for its rule (`stereochemistry_and_caveats.md` §2). Drop or downgrade any "evidence" peak that fails this check. Any assignment whose error falls in the 0.016–0.021 Da sulfur window gets the §2a sulfur check before it is dropped or accepted. State mass errors in both Da and ppm. A peak ~1.0034 above a stronger ion is its ¹³C isotope peak, not a fragment.
8. **Structural description.** Translate the confirmed calls into a skeleton description using `core_structure_reference.md` and standard nomenclature (`nomenclature_glossary.md`), including the book's `CnHoic(OH)k-conjugate` shorthand where helpful.
9. **Reconcile with GNPS2 library matches (only if supplied).** *After* Steps 1–8 — never before, to avoid anchoring on the library name — compare your own conclusion with each library hit: `class_consistent` (both point to a bile acid; now compare the specific name and isomer with *your* evidence and bin — do not adopt the name), `conflict_library_not_bile_acid`, `conflict_library_claims_bile_acid` (the match is not accepted as ground truth), `agree_not_bile_acid`, or `cannot_reconcile`. Check the hit's adduct and precursor Δm/z against the measured ion form. A contaminant class (e.g. PEG) can score a high cosine. Report conflicts under Unresolved; cosine never raises a tier. Network neighbours and Δm/z to a neighbour may suggest a *hypothesis* to test — label it as one.
10. **Report.** Assemble steps 1–9 into the context JSON and render the PDF report as described in "Output format" below — including the Section 4 cargo-evidence table built from Step 3 and the Section 9 decision tree, whose nodes cite the evidence-table ids from steps 1–7.

## Output format — the report is a PDF built from the template

**Every report uses `scripts/report_template/report_template.html` as its outline, and the deliverable is the PDF.** Do not hand-write a different layout, and do not answer with the report body pasted into chat instead of the file. Start from `prefill_context.py`'s output (Fast path), which already has the shape of `scripts/report_template/example_context.json` (a complete worked report for scan 2588) with every mechanical field filled; fill the `TODO:` fields and render it. Multi-ion evidence rows give **lists** for `mz`, `pct_base`, `assignment`, `calc` and `ppm` (one value per ion, drawn stacked in one cell) instead of `a / b` strings:

```bash
python3 scripts/report_template/render_report.py --context <ctx.json> --out <report-stem>
# writes <report-stem>.pdf (the default deliverable) and <report-stem>.html (its source)
```

Give the user the **PDF** path first; the HTML is the source and carries a "Download this report as PDF" link. The PDF is made by headless Chrome/Chromium — found on PATH, as an app bundle, or as a Playwright-installed Chromium (`/opt/pw-browsers`, `$PLAYWRIGHT_BROWSERS_PATH`) — or WeasyPrint as a fallback. After the PDF it runs the overflow check and prints any table or figure wider than the page; fix those cells and re-render rather than inspecting pages by eye. If no engine is available the command exits non-zero and says so — report that plainly ("PDF could not be produced: …"), never present the HTML as if it were the PDF. `--html-only` exists for deliberate opt-out only; use it only if the user asks. The renderer also rejects an inconsistent context (unknown evidence id, unknown color role, missing decision tree) instead of producing a misleading report — fix the context rather than working around the error.

### Sections (numbering is fixed — Section 9 is always the decision tree)

1. **Precursor / input summary** — precursor m/z, given-or-measured adduct/mode, collision energy, how each was obtained.
2. **Annotated MS/MS spectrum** — one PNG from `scripts/plot_spectrum.py`, two full-width panels stacked: **top**, the full range (lowest peak to precursor + ~20, relative intensity 0–130%) with a dotted line at the precursor, titled "Scan N, RT x min — full range, precursor m/z adduct (measured|assumed)"; **bottom**, the dust region and core pair (default m/z 95 to the upper core-pair ion + ~8; `--zoom LO HI`) on its own y scale. Highlighted ions take their role color from the palette (unassigned peaks: `unassigned_peak_color`) and carry vertical 4-decimal labels in that color; the legend lists only the roles present plus "Unassigned". `spectrum_caption` is the script's caption ("Scan N (RT …, precursor …). Top: full range. Bottom: m/z LO–HI on its own scale, where the cargo ions and the ring-derived "dust" sit. Colors follow the shared palette; gray stems are unassigned peaks.").
3. **Proposed annotation** — class/name plus an aspect table (one call per aspect; for cargo aspects give only the call and point to the cargo-evidence rows, e.g. "see A9–A12" — the alternatives live in Section 4), each aspect with a **confidence tier**: `confirmed` (paper-validated FDR or exact-mass-verified match) / `probable` (multiple specialist-heuristic rules agree, no contradicting evidence) / `tentative` (single weak rule or partial evidence) / `unresolved` (insufficient or conflicting evidence — no annotation given).
4. **Evidence tables** — *confirmatory* (one row per diagnostic ion/ratio: observed → calculated m/z, ppm, interpretation, source tag such as `[Mohanty2026-AC]`, `[Notebook p.21]`, `[Specialist heuristic]`) and *exclusionary* (what was not observed or failed, and what that rules out), plus a third table, **cargo evidence** (`cargo_evidence_groups`, rows `A1…`), and the step-7 validation pass. **Every row carries an `id` (`C1…` confirmatory, `X1…` exclusionary, `A1…` cargo) and a `role`.**
   The **cargo-evidence table** compiles everything about what is attached to the bile acid in one place, so cargo possibilities are not scattered between Sections 3 and 6. Organise it as one group per question the cargo raises, in order — typically (1) cargo composition (elemental formula), (2) residue bound directly to the bile acid, (3) the bond to the bile acid (C-24 amide vs ring ester), then, for multi-unit cargos, the bond between units and (5) the identity of each unresolved unit. Each group header carries the group's call and tier. Each row is one candidate with: `candidate`, `formula` (or a one-line descriptor, e.g. its count of free acidic groups for the §5a ammonium ranking), `for_text`/`for_refs` and `against_text`/`against_refs` (short reasons plus the C/X ids they rest on — the renderer rejects ids that don't exist), `status` (`supported` / `favoured` / `possible` / `disfavoured` / `unresolved`) and `tier`. **Only candidates still in play are listed: a candidate that is ruled out stays in the exclusionary table only** (the renderer rejects `status: ruled_out`), and a disfavoured candidate that becomes ruled out (e.g. the mobile phase is confirmed to contain ammonium) moves there. Use as few groups as the cargo needs — a plain taurine conjugate needs just composition and bond (see `example_context.json`); a free bile acid has no cargo table. Section 9 tree leaves may cite `A` ids.
5. **Why the automated tree stalled** (only if it did; otherwise an "Automated Tree Outcome" note keeps the numbering stable).
6. **Unresolved aspects** — explicit list of anything not determinable from this spectrum (e.g., stereochemistry, a specific isomer bin, D-ring position), with the reason. For cargo questions, state what remains open and what would settle it, and refer to the cargo-evidence rows rather than re-listing the candidates.
7. **Species/taxonomic context used**, clearly marked as a *prior*, not evidence — written in three parts (`source_and_diet_context.md` §3): **host prior**, **expected producer** (the clade where the compound is documented) and **plausible route** (diet-derived plausible / diet checked, no match / diet not provided), plus follow-ups that would test the route (context fields `species_context_rows`, `species_context_followups`). When the compound is atypical for the host and no diet was given, say the diet is missing and is the first thing to check — do not ask for it. Never changes a tier.
8. **Chromatographic context** — supporting orientation, never evidence.
9. **Diagnostic decision tree** — see below.

### Where the new results go (no template change)

The dust / verdict / ammonium / GNPS2 results fit the existing sections:

| Result | Section |
|---|---|
| Bile-acid consistency verdict and its ceiling tier | **3** (an aspect row) and the Section 9 verdict box (never a tier above `bile_acid_verdict.max_tier`) |
| Counted ring ions (with formulas/ppm), ammonium adduct **present**, RT-order **bracketing supports** the candidate | **4** confirmatory rows |
| Dust absent/failed, outlier **excluded as leak**, ammonium **absent** (with its caveats, and naming which free-acid candidates it disfavours or rules out — §5a), library conflicts, RT-order **bracketing conflicts** with the candidate | **4** exclusionary rows (each says what it rules out — or, for an uninformative absence, that it rules out nothing) |
| "Not consistent …" wording, unresolved outliers, `not_assessable` ammonium, ammonium **consistency flags** (and the taurine note), which cargo question is still open after the ranking (the ranking itself lives in the Section 4 cargo-evidence table — never write "none is supported" when the ammonium result is informative), unmatched GNPS2 inputs, RT-order `run_not_in_library`/`before_first`/`after_last` (no bracketing pair) | **6** |
| Feature/quant summary, co-eluting features, network neighbours | **8** (supporting orientation, never evidence) |
| Host prior, expected producer, plausible route (diet), follow-ups | **7** (`species_context_rows` + `species_context_followups`; a missing diet for an atypical compound is also listed in **6**) |
| Every cargo candidate still in play (composition, bound residue, linkage, unit identity), with its status, tier and the C/X rows for and against it — including the §5a ammonium ranking | **4** cargo-evidence table (`A` rows); Section 3 gives only the call, Section 6 only what stays open |
| Leaf nodes for the above | **9**, citing the `C`/`X`/`A` ids from Section 4 |

### Section 9 and the color palette

`scripts/report_template/spectrum_palette.json` is the single source of truth for color: each ion family has a **role** (`core`, `base_peak`, `cargo`, `position_indicator`, `cluster_ratio`, `isomer_ratio`, `dring`, plus `structure` and `excluded` for scaffolding and ruled-out classes). The rules:

- **Draw the Section 2 spectrum with the palette** — `plot_spectrum.py` does it: each highlighted ion takes the role of the evidence row that uses it (pass the final context as `--evidence`; rows with `"in_figure": false` — dust count, ion form, precursor arithmetic — are skipped), unassigned peaks the palette's `unassigned_peak_color`. Never invent a new color for a figure or write a hex code in a context — the renderer resolves every color from the palette, which is what keeps Sections 2, 4 and 9 matching.
- **Tag each evidence row with its `role`**; the row's `Ref` chip in Section 4 takes that color.
- **Build the tree as root → branches → leaves**: a branch for *core identity & conjugate*, one for *hydroxylation position*, and one for *alternatives ruled out*. Each leaf is a labeled node for one key fragment or decision rationale, with a `role`, a `verdict` (`pass` ✓ supports the annotation, `excluded` ⊘ alternative ruled out — drawn dashed, `neutral` – context only, `fail` ✗ a test failed), a one-line `detail`, and an `evidence` list of the `C`/`X` ids it stands on. A node with no evidence ids is a claim with no citation — do not add one.
- **The verdict box at the bottom of the tree carries the overall `tier`** from Section 3 — never a tier the tables don't support. Anything in Section 6's unresolved list stays unresolved in the tree; do not draw a confident leaf for it.

## When to ask the user

- Precursor m/z, ion mode, or adduct cannot be inferred and materially changes the interpretation.
- *(Not a reason to ask:)* an unstated **mobile phase** — assume some ammonium is present and say so in the report; free-acid candidates are then *disfavoured*, not ruled out (`dust_region_rules.md` §5a).
- GNPS2 library hits were given but the spectrum cannot be tied to a feature (no feature id, no table to match on, or an ambiguous match).
- The input is **negative mode** and the user expects a bile-acid call: explain that the rules are positive-mode and ask whether positive-mode data exist.
- The spectrum shows a genuinely novel fragment pattern with no matching rule in any reference file, and the user wants a full identification rather than "cannot annotate" (in that case, offer the fallback: propose that exact 4-decimal mass-matching against candidate elemental formulas, as illustrated by the specialist's cyclic-dipeptide worked example in `conjugate_fragments.md`, could be attempted, and ask whether the user wants that deeper, more speculative pass — clearly labeled as unconfirmed pending synthetic standard).
- Species/taxonomic origin is relevant to weighing a prior (`nomenclature_glossary.md`) but wasn't provided and would change which candidate is favored.
- *(Not a reason to ask:)* a missing **diet** for a compound atypical for the host — note it in Sections 6–7 instead (`source_and_diet_context.md` §2).
- Any point where proceeding would require guessing rather than citing a specific rule.
