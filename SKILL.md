---
name: bile-acid-msms-annotation-v5.6
description: "Annotate a query MS2/MS-MS spectrum (mzML or MGF plus a scan number, a TSV of m/z + intensity, or pasted m/z/intensity pairs) suspected to be a bile acid or bile alcohol, optionally with GNPS2 context: a molecular-network graphml, library matches, and a feature (quant) table with peak areas. Library matches are hypotheses, never ground truth. Identifies hydroxylation count, conjugate/cargo type, core carbon number, and (where evidence supports it) hydroxylation position and isomer identity, using diagnostic fragment ions and ratios from peer-reviewed literature, a specialist's lab notebook, and interview transcripts. Checks the dust region (m/z 100-250) and screens sodiated, potassiated, dimer and negative-mode ions for a core neutral loss before concluding a spectrum is not a bile acid. Every claim is cited and graded by confidence; reports \"cannot determine\" rather than guessing. Use whenever the user provides bile-acid-suspected MS2 peak data and asks for structural annotation/identification."
---

# Bile Acid MS/MS Annotation

## Core concept — read this first

This skill provides **rule-based, literature- and specialist-grounded annotation reasoning** for bile acid (and bile alcohol) MS2 spectra. It is not a generic structure-elucidation tool and does not invent structures. Every diagnostic call must trace to a specific fragment ion, ion pair, or ratio documented in one of the reference files below, each carrying a source citation and confidence tier (see `references/citations.md`).

**Hard constraint: never fabricate an annotation.** If the evidence needed for a step is missing, ambiguous, or contradictory, say so explicitly in that step's output ("cannot determine X from this spectrum — [reason]") rather than proposing a best guess dressed up as a conclusion. Distinguish confirmed / probable / tentative / unresolved throughout (mirroring the specialist's own notebook convention — see `references/nomenclature_glossary.md`).

**Do not assume anything about the input that isn't stated or inferable.** If precursor m/z, ion mode, adduct, or collision energy materially change the interpretation and cannot be inferred from the data given, ask the user rather than guessing (see "When to ask the user" below).

## Design principle (v5): evidence first, then the skillset and literature, then reasoning

Work in this order, and keep the three stages visibly separate in the report:

1. **Collect evidence without deciding.** Assign formulas to every ion and neutral loss of interest, over C, H, N, O and S (plus Na or K when the precursor carries the metal), with no candidate list — `formula_table.py` does this for every peak. Record the precursor arithmetic, the diagnostic ions, the neutral losses and the ring (dust) ions as rows before any structure is named.
2. **Link each piece of evidence to the skillset and the literature.** Every row is matched to a rule or a table in the reference files and carries its source tag. Tables name things; they never limit what may be proposed. A cargo that is not in `conjugate_fragments.md` is still reported, as the formula the evidence supports, marked tentative.
3. **Then reason.** Combine the linked evidence into calls, state what is unresolved, and grade each call.

Findings from the 201 spectrum benchmark (see "Calibration and regression benchmark") that shape the rules below: the diagnostic ion pair was absent in most missed bile acids, usually because the ion was sodiated, potassiated, a dimer, or negative mode, or because the molecule barely fragmented. Do not conclude "not consistent" from a missing pair until the ion form and core neutral loss screens have been run.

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
| `references/bile_acid_deltas.tsv` (+ `scripts/delta_lookup.py <mass>`) | **Every report:** the one list of known cargos (amidation, sulfation, phosphorylation, glycosylation, acyl rows; read by `dust_region.py` for the precursor class and Step 0 A) and Step 3's cargo vocabulary. It names cargos; it does not bound them (Step 3) |
| `references/suspect_library_deltas/` (+ `scripts/delta_lookup.py --hypothesis`, `scripts/network_analogs.py`) | **Graphml supplied only:** naming the mass differences between the query and its network analogs ("Delta mass reference and network analogs" below); `delta_lookup.py <mass>` reads these tables too on any report |
| `references/specialist_quotes.json` (+ `scripts/specialist_quotes.py`) | Section 4: the specialist's own words, verbatim from the files above, with their `[Transcript-…]` / `[Notebook p.…]` tags — attached to evidence rows by prefill and again by the renderer |
| `references/source_and_diet_context.md` | Section 7: the three-part host prior / expected producer / plausible route, the **diet check** for compounds atypical for the host (e.g. fish-type conjugates in mice fed fish-meal chow), the verified-chow table, follow-ups — context only, never evidence |
| `scripts/README.md` | The deterministic pre-pass: CLIs, query semantics, and what it does and does not cover |
| `scripts/final_structures.py` (+ `scripts/metabolite_annotation_cleanup/`, vendored unchanged) | Step 11 (every report): Section 10's structure drawings (RDKit, standard ABCD orientation) and standardized names |
| `scripts/report_template/` | Step 10 / output: `report_template.html` (the outline for every report), `example_context.json` (schema by example), `spectrum_palette.json` (ion-family colors shared by spectrum, evidence tables and decision tree), `render_report.py` (validates, renders the HTML report; the PDF only with `--pdf`) |

Several source documents ship alongside these: `assets/ac5c05677_si_002.xlsx` (the published MassQL query table with per-step FDR/FNR, for borderline calls), `assets/structures.pdf` (core skeleton diagrams), `assets/bax-plate-extractions/` (BAXplate sample-manifest scan + prior transcription CSVs), `assets/precursor-tables/` (precursor-mass reference-table scan + prior transcription CSVs, including the taurine-conjugate fragment ladders — see `references/citations.md`'s `[Notebook-PrecursorTables]` entry before citing), and `assets/orbitrap-library/` (two bile-acid-only Orbitrap MGF libraries, real MS2 spectra matched to the raw mzML runs — see `references/citations.md`'s `[OrbitrapLibrary]` and `[OrbitrapLibrary-RTOrder]` entries; the latter also backs the RT-order corroboration check, `references/stereochemistry_and_caveats.md` §1b). Other sources cited in `citations.md` live outside this skill and may not be present — see that file's "What ships with this skill" section before pointing a user at one.

## Fast path — run this first, in this order

Every mechanical step is a bundled script; your job is Steps 1–9 of the reasoning and the fields
marked `TODO:`. Work in one output folder (`OUT`) and run from `scripts/`:

```bash
START=$(date -u +%Y-%m-%dT%H:%M:%SZ)                # the report's run time is measured from here
bash setup_env.sh                                   # once per session: installs only what is missing (~1 s when nothing is)
python3 extract_context.py --mzml <file.mzML> --scan <N> --out-dir OUT --started-at "$START"   # reads the input ONCE
#   MGF:        extract_context.py --mgf <file.mgf> --scan <N> ...
#   peak list:  extract_context.py --peaks <file-or-pasted-text> [--precursor <mz>] [--polarity …] [--scan <label>] ...
python3 annotate_spectrum.py --context OUT/context_<N>.json \
    --json-out OUT/prepass.json --md-out OUT/prepass.md                     # pre-pass, both outputs in one run
#   GNPS2 files, when the user gave them (all optional; the graphml adds the network analog table):
#     ... --graphml <network.graphml> [--feature-id N] [--quant <table.csv>] [--library-hits <hits.tsv>]
#   with a graphml, check each modification you propose against the analogs (see "Network analogs"):
#     python3 delta_lookup.py --hypothesis <name|formula|mass> --prepass OUT/prepass.json
python3 formula_table.py --context OUT/context_<N>.json                     # OUT/formula_table.tsv/.json (+ S near-miss, offset, 34S)
python3 plot_spectrum.py --context OUT/context_<N>.json --evidence OUT/prepass.json   # OUT/spectrum_<N>.png (Section 2)
python3 prefill_context.py --prepass OUT/prepass.json --formula OUT/formula_table.json \
    --context OUT/context_<N>.json --out OUT/ctx.json                       # every mechanical field filled; the rest "TODO:"
#   -> reason through Steps 1-9 below; fill ONLY the TODO fields in OUT/ctx.json and add rows from _next_ids;
#      place every item in _agent_notes (pre-pass "unresolved" -> Section 6); then delete _agent_notes if you like
#   -> if you highlighted new ions, redraw:  plot_spectrum.py --context ... --evidence OUT/ctx.json
#   -> Step 11 (every report): fill "final_structures" in OUT/ctx.json, then
python3 final_structures.py --context OUT/ctx.json --cache OUT/context_<N>.json   # Section 10 drawings + names + mass check
python3 report_template/render_report.py --context OUT/ctx.json --out OUT/report_<N>   # HTML report (add --pdf only if the user asks for a PDF)
```

`adduct_context.py --context OUT/context_<N>.json --summary` prints the ammonium state and the
XIC peak table on their own (prefill already places both). **Every input takes this same path to
the report** — mzML, MGF entry, peak-list file or pasted text. What an MGF or peak list cannot carry
is reported as unavailable, never invented: no MS1 (ion form from Step 0 or assumed; no ³⁴S check),
no chromatograms (Section 8 says so), no run facts; a peak list with no precursor label uses its
highest m/z peak, and Section 1 says that was assumed — ask for the precursor if it matters.

**Step 0 runs inside the pre-pass** (ion form and core neutral loss screen, below): `annotate_spectrum.py` writes it to `prepass.json` → `core_loss_screen` and to the "Step 0" section of `prepass.md`, and `extract_context.py` already used its ion-form choice when the MS1 did not settle the form (`xic_basis.source` says which). Read it before Step 1: it decides which ion form the later steps assume and whether a missing diagnostic pair means "not consistent".

**Rules for the fast path:**

- **Do not write ad hoc scripts for anything these scripts cover** — formula assignment, sulfur
  checks, XICs, ammonium, the figure, evidence rows, the validation and parity text, rendering.
  If a bundled script is wrong or missing something, say so and fix the script; do not work
  around it with a one-off.
- **Do not re-read the mzML after `extract_context.py` has run.** Everything later reads the cache.
- **With a graphml, every network value comes from the analog table** (`network_analogs.py`, run by
  the pre-pass): never state a neighbour's Δm/z, cosine or library name from memory, from the
  library name, or by subtracting m/z values yourself. `render_report.py` checks this (below).
- **`--engine pure` is the default.** Run `annotate_spectrum.py --context … --engine both` only when a
  tree call is borderline (an observed ratio within 10% of a bound — prefill puts a note in
  `_agent_notes`) or when the user asks.
- `render_report.py` refuses to render while any `TODO:` remains, and with `--pdf`, after writing
  the PDF it checks every table and figure against the page width and prints any overflow — fix
  the cell it names instead of rasterizing pages to look.
- **Run time.** The report prints how long the annotation took, start to finish: from `--started-at`
  (or, if omitted, when `extract_context.py` started) to the moment `render_report.py` renders it.
  Prefill copies the start into `annotation_started_at`, for every input type.
- Evidence ids are stable: prefill writes `C1…`, `X1…` in a fixed order and `_next_ids` gives the
  next free id, so add rows without renumbering.
- **Cite ids in prose as `[#C3]`** (`see [#A1]–[#A2]`, `excluded by [#X3]`, `[#N2]`): each renders
  as a chip linking to its row, and an id in no table stops the render. A bare `C3` stays plain
  text, so carbon positions and core sizes (`C3`, `C24`) are never linked by mistake.
- **Keep the specialist's voice in the evidence rows.** Prefill appends the matching quote and its
  transcript/notebook tags to each row it writes (`quote_ids` records which), and `render_report.py`
  does the same for rows you add, matching by ion (taurine 126.0219, 201, 201/211, 208 ≥ 30 %, 309,
  480, alanine 90). Keep those quotes when you rewrite a row. For a row the matcher cannot see — a
  ketone-vs-double-bond call, a sulfate, a glucuronide, a free acid, a putrescine — name the entry
  in `quote_ids` (ids in `references/specialist_quotes.json`); `"quote_ids": []` keeps a row
  unquoted. Quote only from that file: it is checked word for word against the reference files.

## Step 0: ion form and core neutral loss screen (run before the rules)

The pair, dust and tree rules assume a protonated [M+H]+ or [M+H-nH2O]+ ion. Many real spectra are not. Before any rule runs, screen the precursor and peak list as follows. `scripts/core_loss_screen.py` does all of it and the pre-pass runs it for you; to re-check, or for input without a cache: `python3 core_loss_screen.py --context OUT/context_<N>.json` (or `--mgf <file> --scan <N>`, or `--peaks <file-or-text> --precursor <mz> --polarity positive|negative`). Do the screen by hand only if the scripts cannot run, and say so.

**A. Ion form hypotheses.** For the precursor, compute the neutral mass under every plausible form: [M+H]+, [M+H-H2O]+, [M+H-2H2O]+, [M+NH4]+, [M+Na]+, [M+K]+, [2M+H]+, [2M+Na]+, and in negative mode [M-H]-, [2M-H]-, [2M-2H+Na]-. Keep every form whose neutral mass fits a bile acid or conjugate formula within 8 ppm and whose companion ions agree (Na+ at m/z 22.9892, or 38.9632 for K; ammonia loss 17.0265 for NH4; dimer ladders at half mass). With no MS1 scan, report the surviving forms as a ranked list, never a single silent assumption. The script (`ion_forms`) counts a dimer only when its monomer ion is seen, and chooses one form only when it is the single form that fits or is ahead of the other fitting forms on companion ions and MS1 support; otherwise `basis_is_fallback` is true and the ranked list is what you report.

**B. Core neutral loss ladder (adduct agnostic).** Look for a fragment at precursor minus L, where L is the neutral mass of a dehydrated bile acid core: the free acid C(c)H(40+2(c-24))O(2+n) minus H2O, for n = 1 to 5 hydroxyls and core carbon count c = 23 to 28. For C24 this gives 358.2872 (1 OH), 374.2821 (2 OH), 390.2770 (3 OH) and 406.2719 (4 OH). A fragment present at 2 percent of the base peak or more within 0.01 Da is a hit. The residual ion (precursor minus L) is the cargo retaining fragment. The script reports the strongest rung as `core_loss.best` and the rest as `alternatives`, each with its residual-ion formulas (C, H, N, O, S, Na/K) and their charge-carrier readings.
- **Benchmark support [Benchmark201, hypothesis grade].** Of 27 sodiated and negative mode monomer spectra, 18 showed this loss, and in all 18 the loss matched the true hydroxyl count. Negative mode dimers and [M+K]+ showed none (0 of 10). The rule was derived on that set and has not been validated on a hold out set, so every call from this screen is capped at `tentative`.
- **Use it three ways:** (i) as bile-acid evidence when the diagnostic pair is absent (Step 1); (ii) as an independent read of the hydroxyl count (Step 2); (iii) to fix the cargo, by assigning an unrestricted C, H, N, O, S formula to the residual ion under each charge carrier hypothesis ([X+H]+, [X+Na]+, [X+K]+, [X+NH4]+, [X-H]-). Example from the benchmark: a residual ion at m/z 204.0630 under [X+Na]+ fits C9H11NO3 within 1 ppm, the formula of tyrosine.
- If several ladder rungs match, report the one with the strongest residual ion and list the others as alternatives. Do not report a rung as a hydroxyl count if it rests on a peak below 2 percent.

**C. Polarity.** If the spectrum is negative mode, the positive derived pair, dust and ratio rules do not apply, but step B still does, as do cargo anions (for example taurine 124.0074, glycine 74.0248). Report negative mode calls as `tentative` at most, and never write "not consistent with a bile acid" for a negative mode spectrum unless step B and the cargo anion check both fail.

### Mass difference reference ([NashDunn2024], hypothesis grade)

`references/nash_dunn_2024_mass_differences.tsv` holds the published m/z-difference table (all 271 rows of Supplementary File 3; use the 150 with `keep` = 1: annotated, singly charged, no ¹³C-offset copies). It is used to **name and rank** candidates for an observed mass difference. It never limits what may be proposed. Match within 5 ppm of the larger mass, list every row inside tolerance, and report isobaric alternatives together. The paper measured differences between co-eluting **MS1 features**, so reading a row as an MS2 loss or a network modification is an extrapolation; it has not been tested on the benchmark, so calls that rest on it are capped at `tentative`. Step 0 D (`core_loss_screen.small_losses`) applies it to precursor-minus-fragment differences up to 100 Da. Values marked † below are **not** in the paper: they are exact formula masses kept for bile-acid chemistry and cite only the formula (and, for sulfate vs phosphate, `stereochemistry_and_caveats.md` §2a).

- **A. Between two ions in one MS1 scan or between coeluting features (not within a single MS2).** [M+H]+ to [M+NH4]+ 17.0265, to [M+Na]+ 21.9819, to [M+K]+ 37.9559; [M+Na]+ to [M+K]+ 15.9739; isotope spacing 13C 1.0034, 34S 1.9958, 37Cl 1.9971, 18O 2.0043. Neutral adducts: methanol 32.0262, acetonitrile 41.0266, formic acid 46.0055, acetic acid 60.0211, NaOH 39.9925, NaCl 57.9586, sodium formate 67.9874, sodium acetate 82.0031, potassium formate 83.9614, HCl 35.9768.
- **B. Neutral losses within an MS2.** H2O 18.0106, 2 H2O 36.0211, NH3 17.0265, CO 27.9949, CO2 43.9898, HCOOH 46.0055, CH2O 30.0106, CH4O 32.0262, C2H2O 42.0106, C2H4O 44.0262, CH3N 29.0266, CHNO 43.0058, H2 2.0157, CH2 14.0157, C2H2 26.0157.
- **C. Core and cargo modification shifts.** O 15.9949 (added hydroxyl); O minus H2 13.9793 (keto in place of CH2); H2 2.0157 (keto versus hydroxyl, or a double bond); CH2 14.0157 (methyl); C2H2O 42.0106 (acetyl); SO3 79.9568† versus HPO3 79.9663† (sulfate versus phosphate, 0.0095 Da apart, about 19 ppm at m/z 500, resolvable on an Orbitrap).
- **D. Acyl style shifts as candidate esters or cargo residues** (acyl names are mass equivalents only). In the table: C3H4O 56.0262 (propionyl), C4H4O 68.0262 (crotonyl) and C4H6O 70.0419 (butyryl), all three in the paper's "Other" class; C3H4O2 72.0211 (lactyl); C6H10O5 162.0528 (hexose − H2O). Not in the table: malonyl 86.0004†, succinyl 100.0160†, benzoyl 104.0262†, glutaryl 114.0317†, HMG 144.0423†.
- **Isobaric pairs to report together.** CO2 43.9898 versus C2H4O 44.0262; CO 27.9949 versus C2H4 28.0313; C2H2O 42.0106 versus C3H6 42.047; sulfate versus phosphate as above.
- **Not in the table.** Amino acid amidation, glucuronidation (C6H8O6, 176.0321) and sulfation of the cargo are handled by `references/bile_acid_deltas.tsv`, `conjugate_fragments.md` and the formula fit in Step 3, not by this table.
- **Use.** (i) Name the Step 0 neutral losses and residual ion differences. (ii) Rank the adduct hypotheses in Step 0 A when two ions are available. (iii) Network neighbours: when a graphml is supplied, use the analog table and `delta_lookup.py` (next subsection), which include this table; never compute a neighbour's mass difference by hand. If `references/nash_dunn_2024_mass_differences.tsv` is not present, use the lists above; rebuild it with `scripts/build_mass_diff_table.py` from the paper's SI workbook.

### Delta mass reference and network analogs (network part: graphml supplied only)

Without a graphml, the network analogs and `--hypothesis` checks below do not apply. The delta tables and `delta_lookup.py <mass>` do: `references/bile_acid_deltas.tsv` is the cargo list for every report (the precursor class, Step 0 A and Step 3), and a cargo mass can be looked up with or without a network. Step 0 D and the `[NashDunn2024]` reference above work as before.

**Delta tables.** `scripts/delta_lookup.py` names a mass difference from four sources, in this order:
1. `references/bile_acid_deltas.tsv`, owned by the skill and used on every report (not only with a graphml): amidations (taurine 107.0041, glycine 57.0215, the other amino acids and the polyamines), SO3 79.9568 next to HPO3 79.9663, glucuronide 176.0321, hexose 162.0528, core shifts (O, O−H2, H2, H2O, CH2, C2H4, C3H6), the acyl shifts above, and ion-form differences (Na−H, K−H, K−Na, NH3). Each row carries its formula, mass and source.
2. `[NashDunn2024]`: the `keep` = 1 rows.
3. `[Bittremieux2023]` observed deltas: `references/suspect_library_deltas/delta_masses.tsv`, 1,350 deltas between suspects and their library-annotated neighbours, each with a count.
4. `[Bittremieux2023]` curated modifications: `curated_modifications.tsv`.

Sources 1, 2 and 4 list additions, so a negative Δ is matched to them as a `reverse` entry, with the formula change flipped (−79.957 reads `-SO3`). Residue swaps (`AA substitution`) apply to peptides only and are kept out of the labels. A count is a frequency, not proof. A missing delta is infrequent, not impossible. Rebuild the suspect tables with `scripts/build_suspect_delta_tables.py`.

**Network analogs.** With `--graphml`, the pre-pass writes `prepass.json` → `gnps2.network.analogs` and a "Network analogs" section in `prepass.md`. It covers every node in the query's component (`network_analogs.py`):
- **Δ = query m/z − node m/z**, both read from the graphml nodes. The edge's stored delta (`mass_difference`, `DeltaMZ` or `deltamz`) is a check only: its sign is not consistent between exports (on one real file, 40 of 84 edges had the opposite sign). When a node has no m/z, a direct edge's |stored delta| is used with sign `unknown`.
- **Paths:** the shortest path to each node, with each hop named separately, so a two-step relationship (+O then +SO3) reads as two steps.
- **Each row also gives:** candidates from the four sources; the candidate query formula, when the node carries a library SMILES; and an ion-form flag when the two nodes' ion forms differ.
- **Graphml formats:** the loader reads GNPS2, classic GNPS and Cytoscape re-exports, and finds a feature id kept in `name`/`shared name`. It records which attribute names it read (`fields_used`). If the file has neither node m/z nor edge deltas, there is no analog table, and the report says so.

**Use, when a graphml was supplied:**
- (i) Read the analog table before Step 9.
- (ii) Before writing any call that implies a mass shift (a sulfate, a glucuronide, a conjugate, an added hydroxyl, a keto, a methyl or homolog), run `delta_lookup.py --hypothesis <name|formula|mass> --prepass OUT/prepass.json` and cite what it found. A match is context for the call: hypothesis grade, `[Bittremieux2023]`/`[skill]`, capped at `tentative`, never raising a tier. A miss goes to Section 6 ("no network neighbour differs by SO3"). It is not evidence against the call.
- (iii) A neighbour's library name stays a hypothesis about relatedness (Step 9).

**Enforced by `render_report.py`** (`scripts/network_check.py`). The report refuses to render when:
- the Section 11 analog table (`network_analogs`, rows `N1…`) is missing;
- an `N` id is cited that does not exist;
- an `N` row differs from the graphml, which is read again at render time (`--graphml` if it has moved);
- a sentence about a neighbour, edge, node, analog or component contains a decimal number that is not an extracted Δ, node m/z or cosine, a table value, or an evidence-row m/z.

Tree nodes may cite `N` ids only with verdict `neutral`.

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
- **Step 0 screen** (`core_loss_screen`): the ranked ion forms with the basis later steps use, the
  core neutral-loss rungs with residual-ion formulas, negative-mode cargo anions, and small losses
  named from [NashDunn2024] — every call from it capped at `tentative`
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
- No core-class hit means no recognized bile-acid core **pair** — it does not yet mean "not a bile acid". Read `bile_acid_verdict`: the dust region decides what happens next (workflow Step 1). Never annotate a bile acid on the strength of isomer queries alone. Run the Step 0 core neutral loss screen before accepting a no-pair result as "not consistent".
- `verdict.label = unresolved` with a reason is reported as unresolved. A negative-mode input is always gated (rules were built in positive mode): report the pre-pass output as unvalidated and cap confidence at `tentative`. If Step 0 finds a core neutral loss or a cargo anion the label is `bile_acid_like_step0`; if it finds neither the label stays `unresolved` and the verdict asks you to ask the user for positive-mode data.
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
2. Identify **ion mode and adduct**: when the pre-pass returned an `ion_form` assessment with a `best` adduct, use it and cite its evidence (isotope spacing, corroborating MS1 ions) — that is measured, not assumed. When no MS1 was available, or the pre-pass reported the ion form as `unresolved`, do **not** silently default to `[M+H]+`: read the Step 0 ion form screen (`core_loss_screen.ion_forms`), report the ranked surviving forms, and proceed with the best supported one, stating that it was inferred from MS/MS and mass arithmetic. Fall back to `[M+H]+` only when every form fits equally well, and say so.
3. Identify **collision energy**, if given — needed to judge how much weight to put on `hydroxylation_position_rules.md` (see `stereochemistry_and_caveats.md` §4). **Always evaluate the dust region, whatever the energy**: below NCE ≈ 44–45 (e.g. HCD 35) expect fewer, weaker dust ions, but still count and read them, report the hints they give, and state the energy next to every dust-based call. Lower energy is a caveat, not a tier change — lower a tier only when the dust evidence itself is thin.
4. If precursor/adduct/mode genuinely cannot be inferred and the interpretation would materially change depending on it, ask the user before proceeding (see below) rather than picking an assumption silently.
5. **Diet (optional).** If the user gives the animals' diet (chow name or ingredient list), keep it for Section 7 (`source_and_diet_context.md`). Do not ask for it; if it is missing and the compound turns out atypical for the host, say so in the report.
6. **Polarity.** Rules in these references were built in **positive mode** (`stereochemistry_and_caveats.md` §6). For a negative-mode spectrum run the pre-pass and the Step 0 core neutral loss screen, say every positive-derived pair, dust and ratio rule is unvalidated there, cap confidence at `tentative`, and never state "not a bile acid" unless the Step 0 screen and the cargo anion check also fail. A polarity is inferred, not assumed: if the precursor only fits as [M-H]- (for example the positive reading leaves a precursor error near 16 Da), treat the spectrum as negative mode.

### GNPS2 inputs (all optional, any combination)

The user may also upload, alongside the spectrum or mzML+scan:

| Input | What it gives | What it must NOT be used as |
|---|---|---|
| **Network graphml** (`--graphml`) | node ↔ feature link, best ion/adduct, component, and the **network analog table**: every node of the component with Δm/z computed from the node m/z, the path and the delta-table candidates (`N1…`, "Delta mass reference and network analogs") | an annotation of this node (a neighbour's library name is a hypothesis about relatedness), or a source of Δ values typed in by hand |
| **Library matches** (`--library-hits`, or the library columns on the graphml node) | a candidate name, cosine, shared peaks, adduct | **ground truth.** Even a high-cosine match must pass through Steps 1–8 first |
| **Quant / feature table** (`--quant`; MZmine/IIMN `… Peak area`, or the aligned-features CSV) | co-eluting features (for the ammonium check and chimera/leak reasoning), ion-identity adduct labels, in-source-fragment flags, per-sample areas | structural evidence — areas say *how much*, not *what* |

Join: the spectrum is tied to a feature by explicit `--feature-id`, else by MGF scan number *when verified against the precursor m/z*, else by precursor m/z + RT. An ambiguous match is reported as ambiguous; do not pick a candidate. If the user supplies a library file but no feature id and no table to match against, ask for the feature id.

**Mobile-phase ammonium** (`--mobile-phase-ammonium yes|no|unknown`): use it if the user states it, but **do not ask**. When it is not stated, assume some ammonium is present (most acetonitrile-containing buffers carry some) and say in the report that it was assumed. Only a mobile phase known to lack ammonium (`no`) makes an absent adduct uninformative.

## Step-by-step annotation workflow

Work through these steps in order; each step's output feeds the next, and each should independently state its confidence.

1. **Is there any evidence for a bile acid? (core pair, then dust).** Read `references/dust_region_rules.md` first, then the pre-pass's `bile_acid_verdict` and `dust_region`. Look for a dehydrated-core ion pair (319/337, 321/339, 317/335, or 323/341 — `diagnostic_core_ions.md` §1; the pre-pass accepts each ion at ≥1 % of base, adapted from the published 5 %, and a pair below 5 % is a relaxed-gate pass: the core call and the overall tier are `tentative` at most, `cap_scope: core_call`, and nothing else stops — Steps 2–10 run exactly as after a published-floor pass, each later claim graded on its own evidence) **and** the dust region (m/z 100–250: ≥7 odd-mass ring-derived ions; even-mass ions are nitrogen-bearing cargo and are set aside). Apply the matrix:
   - **pair + dust** → bile-acid evidence present; grade normally.
   - **pair, no dust** → **still a bile acid** (energy likely went to the cargo); every dust-ratio rule then cannot fire, so position calls are `unresolved`.
   - **no pair, dust passes** → *bile-acid-like from the dust alone*, `tentative` at most. Before reporting it, run the bile-alcohol confound (`diagnostic_core_ions.md` §3) and the non-bile-acid classes (PC/lysoPC, PEG, phthalate, acylcarnitine — `nomenclature_glossary.md`; phenolic/3-keto-Δ4 steroid markers — `hydroxylation_position_rules.md` §D).
   - **no pair, no dust, but a core neutral loss hit (Step 0 B)** → *bile acid evidence from the neutral loss* (verdict `bile_acid_like_step0`), `tentative` at most; say which ion form was inferred and that the route is not the published pair route.
   - **no pair, no dust, no core neutral loss** → say exactly: *"The data are not consistent with anything we know about bile acids at the moment."* Propose no structure. This is a statement about current knowledge, not a proof.
   Caution on dust alone: ring ions are not specific to bile acids (other steroids and lipids produce them), so a dust only result is a lead to test with the bile-alcohol and contaminant checks, not a call.
   Then handle **mass-defect outliers**: an ion whose decimal fits no formula is **excluded as a co-eluting leak** if the precursor is an unconjugated bile acid, kept as a **candidate cargo ion** (→ Step 3) if the precursor is a conjugate — a listed cargo, or `conjugated_unlisted` (precursor − a core that agrees with the core pair / Step 0 ladder leaves a residual in no row of `bile_acid_deltas.tsv` but with a C/H/N/O/S formula; Step 3) — and left unresolved if the precursor class is unknown/ambiguous (an `unknown` class may still list `residual_candidates` for Step 3). Read the ammonium result the same way it is defined: absence counts only if the data could have shown the adduct. This step only counts and classifies the dust ions; their relative-intensity *shape* is read later, in Steps 5–6, against `hydroxylation_position_rules.md` §A and the fingerprint library (`references/fragment_pattern_fingerprints.md`).
2. **Hydroxylation count.** Read off the core pair; apply the ketone-mimicry check against the precursor mass (`diagnostic_core_ions.md` §1). State the count and whether a ketone substitution is suspected. Cross-check it against the Step 0 core neutral loss ladder: agreement between the pair and the ladder supports the count; disagreement is reported as a conflict, not resolved by picking one. When the extra oxygen could sit on the core or on the cargo (for example a tetrahydroxy core with phenylalanine versus a trihydroxy core with tyrosine, which are isobaric), use the cargo ions to place it: an immonium or [X+H]+ ion carrying the extra oxygen puts it on the cargo. If the ions do not settle it, state both. With a graphml, also run the `--hypothesis` check for the extra oxygen or keto (`O`, `oxo`) and cite it (context only).
3. **Conjugate/cargo identification.** Scan for cargo ions (126.0225 taurine, 76/158 glycine, 90 alanine, 84/130 lysine, 172/128/154 putrescine, etc. — `conjugate_fragments.md`). These listed cargo ions and the cargo rows of `references/bile_acid_deltas.tsv` are one input, not the boundary of the answer ("Cargos beyond the table" below). Use the odd/even parity check as a first-pass screen for any nitrogen-bearing cargo not in the table. Apply the formal amidate-confirmation rule (precursor − unmodified-BA mass) where useful. Start from what Step 1 already set aside: the pre-pass's nitrogen/sulfur-bearing dust ions, any `candidate_cargo_ion` outliers and any `precursor_class.residual_candidates`. Isobaric cargo pairs (e.g. C24 + glycine vs C23 + alanine) are reported together, not collapsed. When fitting a formula to an unknown cargo or neutral loss, search **C, H, N, O and S**; if the best plausible CHNO formula is off by 0.016–0.021 Da, run the **sulfur near-miss check** (`stereochemistry_and_caveats.md` §2a, `dust_region.sulfur_near_miss`): prefer an S formula that fits, use the precursor and cargo-retaining fragments vs cargo-free ions to place the sulfur (`systematic_offset`), check the ³⁴S A+2 peak when MS1 is available (`s34_check`), and never accept a CHNO cargo that carries an unexplained systematic error — downgrade it and list the S alternative in the cargo-evidence table, with errors in Da and ppm. If no cargo ions are found, consider free/unconjugated, sulfate, or glucuronide (check for SO3H loss / 113 ion), and flag lower confidence per `conjugate_fragments.md` §"Free (unconjugated) bile acids." With a graphml, run the `--hypothesis` check for each cargo or sulfate/glucuronide you propose (e.g. `taurine`, `sulfation`) and cite the `N` rows it names. A network match never replaces the cargo ions.
   **Cargo rules from the v5 design (apply on top of the above).** (a) The cargo is the formula the evidence supports. Assign C, H, N, O, S formulas to the residual ion from the Step 0 ladder and to every cargo retaining fragment, with no candidate list; the table in `conjugate_fragments.md` and the mass difference reference above are used to name a formula, never to restrict it. A formula with no table entry is reported as such, tentative, with the formula and ppm error. (b) Name a specific cargo identity only when at least two independent ions support it (for example the [X+H]+ ion and an immonium or water loss ion, or a residual ion plus one diagnostic ion). With one weak ion, or a ladder residual alone, report the formula and mark the identity `unresolved`. In the benchmark, the one clear cargo misassignment (lysine for an N-acetyl-putrescine conjugate) rested on one weak ion and two missing ones. (c) Check the cargo diagnostic ions that the named cargo predicts, and say which are absent: absent expected ions count against the call.
   **Cargos beyond the table.** A cargo mass with no row in `references/bile_acid_deltas.tsv` — precursor − core, the Step 0 ladder residual, a cargo-retaining fragment, a pre-pass `residual_candidates` entry — is reasoned about openly, never forced onto the nearest row and never dropped. Candidates to consider: other amino acids and small peptides (dipeptides, cyclic dipeptides, hydroxy- or N-acyl residues), amines and polyamines (including acetylated ones), sugars and glycosides (pentose, deoxyhexose, HexNAc, disaccharides), acyl and ester cargos (fatty or aromatic acyl, esters of the C-24 carboxyl), multi-unit cargos (two listed units, e.g. a glycine + glucuronide double conjugate `[Notebook p.46]`; the pre-pass lists such sums as `listed_pairs`), and unusual adducts or in-source losses that only look like a cargo. Work from the C, H, N, O, S formula (RDBE, the §2a sulfur near-miss check), nominal-mass parity, the fragments each candidate predicts, `python3 scripts/delta_lookup.py <mass>` (all four delta tables; no graphml needed) and the `[NashDunn2024]` mass-difference reference above. Rules (b) and (c) still apply: name a novel identity only with ≥ 2 independent ions, otherwise report the formula and ppm error with the identity `unresolved`; absent expected ions count against it; a formula-only cargo is `tentative` at most. Pre-pass fields (`dust_region.precursor_class`): `conjugated_unlisted` = no listed match, and with a `core_hint` (the core pair's carbon/OH count, else the Step 0 ladder rung) precursor − a hint-consistent core leaves a residual ≥ 40 Da that is in no TSV row but has a C/H/N/O/S formula (≤ 3 mDa, RDBE ≥ 0); `residual_candidates` gives the core, the residual, formulas with ppm, the nearest listed rows, `listed_pairs` and names from the other delta tables (without a hint they are listed against C24/C27 cores and the class stays `unknown`; when the hint disagrees with every listed match they are listed beside the matches). `isobaric_with_free_acid` marks a C/H/O cargo match (acyl, hexose, glucuronide): the same composition is a free acid (`free_acid_reading`), the class follows the free-vs-conjugated rule (`ambiguous` when that free acid is on the ladder), and `preferred` only records which reading the core hint favours — settle it with the core pair and the cargo ions, not by default.
   **Drug and xenobiotic cargos (a reasoning step; no extra script or table).** For every cargo mass that the listed rows do not explain, also ask whether the cargo could be a drug or other xenobiotic joined to the bile acid. Bile acids are coupled to drugs by condensation, so the drug's neutral mass is the cargo residual + H2O (18.0106). Think through the likely bonds: a C-24 amide to an amine drug, a C-24 ester to a hydroxyl drug, or a ring-hydroxyl (usually 3-OH) ester to a carboxylic acid drug. Any of these may run through a spacer (an amino acid, or a succinyl or glutaryl unit from the `[NashDunn2024]` reference above), which then adds its own delta. Suspect a drug when the residual is large (roughly ≥ 150 Da), has a high RDBE (aromatic rings), or fits only once F, Cl, Br or P is allowed. The C, H, N, O, S search does not cover those four elements, so add them by hand when a drug is in play. A Cl or Br shows its A+2 isotope in MS1 (about 32 % for one Cl, about 97 % for one Br), and F or Cl pulls the mass defect down. Compare the residual + H2O with drugs you know, and with their common metabolites (hydroxylated, N- or O-demethylated, glucuronidated: apply the mass-difference shifts to the drug part). Look for drug-derived product ions: the protonated drug [D+H]+ from amide or ester cleavage, the drug's own known fragments, and cargo-retaining ions that carry the drug's formula. Rule out a non-covalent cluster or a co-eluting drug before you call a conjugate. In a covalent conjugate the precursor equals bile acid + drug − H2O and both the core ions and the drug ions fragment from one precursor; a cluster is [BA + D + H]+ with no water lost. Rules (b) and (c) apply unchanged. Name a drug only with ≥ 2 independent ions, and say which predicted drug fragments are absent. Never let a library hit's name or an assumed dosing history stand in for ions. Without dosing or sample context, a drug name is `tentative` at most and is written "formula consistent with a <drug> conjugate". Record each drug candidate still in play in the Section 4 cargo-evidence table; record what would settle it (dosing records, a standard) in Section 6.
   **When the cargo (or a cargo sub-unit) is fixed only to a formula with several candidate identities, rank the candidates with the ammonium result before calling them indistinguishable** (`dust_region_rules.md` §5a). Write each candidate as the whole intact molecule, count its free acidic groups (free –COOH, –SO₃H, glucuronide –COOH, phosphate), and apply the pre-pass's `ammonium_adduct` state: an informative *absence* disfavours (mobile phase `unknown`) or rules out (mobile phase `yes`) the free-acid candidates and favours blocked ones (esters, amides, lactones); a *presence* does the reverse unless a group common to all candidates explains it. Example: a C₆H₁₃NO₃ unit amidated to Met with no `[M+NH4]+` among the co-eluting ions → a threonine ethyl / serine propyl ester is favoured over a free hydroxy-leucine/norleucine. Pick *among* blocked candidates only with fragment evidence. Record every candidate still in play for each cargo question — with its evidence for and against — in the Section 4 cargo-evidence table; candidates you rule out go to the exclusionary table instead.
4. **Core carbon count.** Use the side-chain-intact ion and/or the exact query ions in `carbon_count_massql_table.md` for the specific hydroxylation count already established; cross-check with the −14.0201 Da homolog-shift rule if no exact table entry exists for that carbon count.
   **Very intense higher-mass C24 ion (observation).** For the C24 alkamine pair matching the hydroxylation count, inspect the higher-m/z ion: monohydroxy 359.2945, dihydroxy 357.2788, trihydroxy 355.2632, and the corresponding ions for higher hydroxylation counts in `carbon_count_massql_table.md`. When this ion is very intense, often even the base peak, there is a high probability that the bile acid is C24-alkamine conjugated. Check the matching lower-m/z partner (341.2839, 339.2682, or 337.2526, respectively), precursor formula and cargo evidence before making the structural call. The intense ion alone is not unique to an alkamine: free bile acids can also produce m/z 357.2788 and 355-region side-chain-retained ions (`conjugate_fragments.md` §"Free (unconjugated) bile acids").
5. **Hydroxylation/ketone position.** Read the tree path and terminal bin from the pre-pass (`classification` in its report), which executes exactly this filtering tree; use `hydroxylation_position_rules.md` to interpret what that bin means and to weigh the dust-region ratios the report shows. Report which terminal bin is reached, cite its published FDR if from `[Mohanty2026-AC]`, and explicitly flag any known-unresolvable case (e.g., C3 epimers, 3,12,16-(OH)3 vs. monoketone) rather than picking one arbitrarily. Where the tree doesn't reach (e.g. 23R vs 23S, 16α, Δ5; or no path at all because the pair sits below the tree's own MassQL floors — stage1 needs ≥2 %, `Dihydroxy_stage2` ≥5 %, so a relaxed-gate pair at 1–2 % reaches no bin), or as a secondary corroboration/conflict check, compare the dust cluster's relative-intensity shape against `references/fragment_pattern_fingerprints.md`'s library — never above `tentative`, and any disagreement with that file's own §A grid is reported as a conflict, not resolved. An unsatisfied tree never skips this step: run the fallback and grade what it gives.
   **m/z 209.1325 (C16H17+).** If it is prominent, state its structural meaning in the evidence row, not just its size: five conjugated C=C in rings A/B/C ⇒ for a monohydroxy-diketo call, the OH and both ketones are in A/B/C (strong positional evidence); for any other call, two extra ring C=C in A/B/C (rarer, ~10%). Its absence rules nothing out. The old "2 OH in ring A" and "12α vs 12β" readings are retired (`hydroxylation_position_rules.md` §D.1).
6. **Stereochemistry (alpha/beta).** Attempt only where a validated ion-ratio rule exists (e.g., the 201/211 ratio), where retention time on a known-comparable gradient supports it, or where the fingerprint library (`references/fragment_pattern_fingerprints.md`) gives a `medium`-confidence match — each capped at the tier its own source allows. Otherwise state explicitly: "not resolvable from MS/MS alone" (`stereochemistry_and_caveats.md` §1).
   **RT-order corroboration, if the query spectrum's FILENAME matches a run in the internal Orbitrap library** (`stereochemistry_and_caveats.md` §1b): once a candidate identity is on the table from Steps 1–5, run `scripts/rt_order_context.py --filename <FILENAME> --rt <query_rt_min>` and check whether the candidate's expected elution position is consistent with its RT-neighbouring, already-identified compounds *from that same run*. Report agreement as corroboration (never raising the tier above what Steps 1–5 support) and disagreement as a conflict in Unresolved — never as a standalone identification, and never across different FILENAMEs/runs.
7. **Validation pass before finalizing.** Re-check every fragment used as evidence against the mass-defect/proton-count consistency test and the stated tolerance for its rule (`stereochemistry_and_caveats.md` §2). Drop or downgrade any "evidence" peak that fails this check. Any assignment whose error falls in the 0.016–0.021 Da sulfur window gets the §2a sulfur check before it is dropped or accepted. State mass errors in both Da and ppm. A peak ~1.0034 above a stronger ion is its ¹³C isotope peak, not a fragment.
8. **Structural description.** Translate the confirmed calls into a skeleton description using `core_structure_reference.md` and standard nomenclature (`nomenclature_glossary.md`), including the book's `CnHoic(OH)k-conjugate` shorthand where helpful.
9. **Reconcile with GNPS2 library matches (only if supplied).** *After* Steps 1–8 — never before, to avoid anchoring on the library name — compare your own conclusion with each library hit: `class_consistent` (both point to a bile acid; now compare the specific name and isomer with *your* evidence and bin — do not adopt the name), `conflict_library_not_bile_acid`, `conflict_library_claims_bile_acid` (the match is not accepted as ground truth), `agree_not_bile_acid`, or `cannot_reconcile`. Check the hit's adduct and precursor Δm/z against the measured ion form. A contaminant class (e.g. PEG) can score a high cosine. Report conflicts under Unresolved; cosine never raises a tier. Network neighbours and Δm/z to a neighbour may suggest a *hypothesis* to test — label it as one. With a graphml, start from the analog table (`prepass.md` "Network analogs"), cite `N` ids for every network statement, and write the summary in `network_analogs.reading` (Section 11).
10. **Report.** Assemble steps 1–9 into the context JSON and render the HTML report as described in "Output format" below — including the Section 4 cargo-evidence table built from Step 3 and the Section 9 decision tree, whose nodes cite the evidence-table ids from steps 1–7.
11. **Proposed final structures (required in every report; Section 10).** Once Steps 1–9 are final, reason through what structure the calls still support and write it into `final_structures` (prefill leaves it as a `TODO:`, and the renderer refuses a context without it), one entry `{"name", "smiles", "tier", "differs_by"}` per structure still in play: the compound named in Section 3 and each isomer its suffix keeps open, or, when no compound can be named, **one partial structure** that draws everything the calls do claim and marks what they do not. Insufficient evidence for a position, a stereocentre or a cargo identity is a reason for a partial structure, not for leaving the section empty. Write `"final_structures": []` only when there is no bile-acid structure to draw at all (verdict "not consistent", or a non-bile-acid class), and then give `final_structures_reason` (one sentence); Section 10 still appears and says why. Building the entry:
   - **`smiles`** holds what is claimed: the core carbon count, the cargo and its bond, and every ring substituent whose position is called (probable or better, or tentative when the row says so). Stereocentres the evidence does not set stay undefined and are drawn with wavy bonds. The backbone stereocentres every vertebrate bile acid shares (8β,9α,10β,13β,14α,17β; 20R for the C24 side chain) may be drawn when the call is a normal bile acid, and are then listed in `assumed`. C5 (5α/5β) and each hydroxyl's α/β are drawn only when Step 6 resolves them.
   - **`unplaced`**: substituents the evidence counts but cannot place (`{"group": "OH" | "=O" | "C=C" | "OSO3H" | "CH3" | "NH2", "count": n, "rings": ["A", …] or "positions": [3, 7, …]}`; leave both keys out for "somewhere on rings A–D"). They are not drawn on an atom: the drawing lists them, shades the rings or positions where they may sit, and adds them to the formula and mass.
   - **`tentative_parts`**: `[{"smarts", "note", "role"}]` for a unit drawn on weaker grounds than the rest, e.g. a cargo fitted by formula only. It is highlighted in the palette colour of `role` (default `cargo`).
   - **`not_resolved`**: short texts naming every aspect left open, including alternatives that fit the same formula (an oxo vs a ring C=C plus a third OH), with what would settle each where known. **`assumed`**: anything drawn that this spectrum does not show.
   - `tier` is the Section 3 tier for that structure, copied, not re-graded.

   Then run `final_structures.py` (Fast path; if it was skipped, `render_report.py` draws the entries itself, without the mass check). It draws each entry with RDKit in the standard ABCD orientation, checks the whole-compound mass, and standardizes the name with the vendored `metabolite-annotation-cleanup` code: the cleaned label, or PubChem's title only for an exact, stereo-defined, complete structure whose record lists the proposed name. A partial structure gets no PubChem lookup. This step feeds nothing back into Steps 1–10, the evidence tables, the tree or any tier, and the names it standardizes appear only in Section 10. Fix a `name_conflict` or `mass_check` warning by correcting the SMILES, `unplaced` or the name, never by changing the evidence.

## Calibration and regression benchmark

These rules were tuned against a benchmark of 201 GNPS library spectra (101 bile acids, 100 non bile acids; ground truth from the library structures, scored only after annotation, library names never used as evidence). Reference results for the rules before the v5 changes: no false positives (0 of 100), sensitivity 60 of 101 for the combined pair and mass route, but only about 30 percent for the pair gate alone at the 5 percent default and about 51 percent at 1 percent. Accuracy for the 60 called spectra: bile acid type 60 of 60, hydroxyl count 52 of 60, cargo 58 of 60, hydroxyl positions called for 8 of 60 (7 right), alpha or beta called for 5 of 60 (4 right), ring fusion never called.

- **Tier meaning, as observed.** `probable` calls were right on 26 of 26 (type, hydroxyl count and cargo). `tentative` calls were wrong on 4 of 25 hydroxyl counts and 2 of 25 cargo calls. `unresolved` hydroxyl counts were wrong on 4 of 9. Keep the tiers as defined, and do not upgrade a call because the narrative sounds confident.
- **Caps that follow from the benchmark.** Dimer forms, sodium and potassium adducts, negative mode, relaxed gate passes (a C24 diagnostic pair that passes the executed 1 percent floor but not the published 5 percent one — `bile_acid_verdict.pair_gate: relaxed`, [Adaptation-2026-10-18]) and Step 0 neutral loss routes are capped at `tentative` until validated on a hold out set. For a relaxed gate pass the cap is on the core (bile acid) call and the overall / verdict box tier only (`cap_scope: core_call`); the analysis continues through Steps 2–10 and Section 10, and each later claim keeps the tier its own evidence supports. Cite these numbers as `[Benchmark201]`.
- **When a rule is changed or added**, re-run the benchmark and report sensitivity, specificity, and per attribute accuracy (type, hydroxyl count, positions, alpha or beta, cargo) in the same form, using a colorblind safe palette. A rule mined from a set of spectra is validated on spectra that were not used to derive it; say which set it came from.
- **Known gaps to close, in the order of expected gain:** sodium and potassium adduct handling (24 missed), negative mode rules (12 missed), soft fragmentation spectra where the precursor is the base peak (16 of 21 missed), extension of the position tree to leaves for the commonest hydroxyl patterns (3,7 / 3,12 / 3,6 / 3,7,12), C27 and unsaturated cores, and a non bile acid test set with full peak lists on disk so the false positive rate of any relaxed gate or dust rule can be measured.

## Output format — the report is an HTML page built from the template

**Every report uses `scripts/report_template/report_template.html` as its outline, and the deliverable is the HTML report.** Do not hand-write a different layout, and do not answer with the report body pasted into chat instead of the file. Start from `prefill_context.py`'s output (Fast path), which already has the shape of `scripts/report_template/example_context.json` (a complete worked report for scan 2588) with every mechanical field filled; fill the `TODO:` fields and render it. Multi-ion evidence rows give **lists** for `mz`, `pct_base`, `assignment`, `calc` and `ppm` (one value per ion, drawn stacked in one cell) instead of `a / b` strings:

```bash
python3 scripts/report_template/render_report.py --context <ctx.json> --out <report-stem>
# writes <report-stem>.html (the deliverable)
# add --pdf only when the user asks for a PDF: also writes <report-stem>.pdf
```

Give the user the **HTML** report path. Produce the PDF only when the user asks for one: re-run with `--pdf`, which also writes `<report-stem>.pdf` (from a fully expanded copy of the HTML, so every section is in it) and adds a "Download this report as PDF" link to the HTML. The PDF is made by headless Chrome/Chromium — found on PATH, as an app bundle, or as a Playwright-installed Chromium (`/opt/pw-browsers`, `$PLAYWRIGHT_BROWSERS_PATH`) — or WeasyPrint as a fallback. After the PDF it runs the overflow check and prints any table or figure wider than the page; fix those cells and re-render rather than inspecting pages by eye. If no engine is available the command exits non-zero, keeps the HTML and says so — report that plainly ("PDF could not be produced: …"), never present the HTML as if it were the PDF. (`--html-only` is still accepted and does nothing.) The renderer also rejects an inconsistent context (unknown evidence id, unknown color role, missing decision tree) instead of producing a misleading report — fix the context rather than working around the error.

### Sections (numbering is fixed — Section 9 is always the decision tree)

Ten sections, eleven when a graphml was supplied. In the HTML each section is collapsible: 1, 2, 3, 9 and 10 open by default, 4–8 and 11 closed; printing from the browser and the PDF show every section expanded.

1. **Precursor / input summary** — precursor m/z, given-or-measured adduct/mode, collision energy, how each was obtained.
2. **Annotated MS/MS spectrum** — one PNG from `scripts/plot_spectrum.py`, two full-width panels stacked: **top**, the full range (lowest peak to precursor + ~20, relative intensity 0–130%) with a dotted line at the precursor, titled "Scan N, RT x min — full range, precursor m/z adduct (measured|assumed)"; **bottom**, the dust region and core pair (default m/z 95 to the upper core-pair ion + ~8; `--zoom LO HI`) on its own y scale. Highlighted ions take their role color from the palette (unassigned peaks: `unassigned_peak_color`) and carry vertical 4-decimal labels in that color; the legend lists only the roles present plus "Unassigned". `spectrum_caption` is the script's caption ("Scan N (RT …, precursor …). Top: full range. Bottom: m/z LO–HI on its own scale, where the cargo ions and the ring-derived "dust" sit. Colors follow the shared palette; gray stems are unassigned peaks.").
3. **Proposed annotation** — class/name plus an aspect table (one call per aspect; for cargo aspects give only the call and point to the cargo-evidence rows, e.g. "see A9–A12" — the alternatives live in Section 4), each aspect with a **confidence tier**: `confirmed` (paper-validated FDR or exact-mass-verified match) / `probable` (multiple specialist-heuristic rules agree, no contradicting evidence) / `tentative` (single weak rule or partial evidence) / `unresolved` (insufficient or conflicting evidence — no annotation given).
4. **Evidence tables** — *confirmatory* (one row per diagnostic ion/ratio: observed → calculated m/z, ppm, interpretation — with the specialist's quote where one fits, e.g. Taurine cargo — “a dead giveaway…” — and source tags such as `[Mohanty2026-AC]`, `[Notebook p.21]`, `[Transcript-UCSD9]`, `[Specialist heuristic]`) and *exclusionary* (what was not observed or failed, and what that rules out), plus a third table, **cargo evidence** (`cargo_evidence_groups`, rows `A1…`), and the step-7 validation pass. **Every row carries an `id` (`C1…` confirmatory, `X1…` exclusionary, `A1…` cargo) and a `role`.**
   The **cargo-evidence table** compiles everything about what is attached to the bile acid in one place, so cargo possibilities are not scattered between Sections 3 and 6. Organise it as one group per question the cargo raises, in order — typically (1) cargo composition (elemental formula), (2) residue bound directly to the bile acid, (3) the bond to the bile acid (C-24 amide vs ring ester), then, for multi-unit cargos, the bond between units and (5) the identity of each unresolved unit. Each group header carries the group's call and tier. Each row is one candidate with: `candidate`, `formula` (or a one-line descriptor, e.g. its count of free acidic groups for the §5a ammonium ranking), `for_text`/`for_refs` and `against_text`/`against_refs` (short reasons plus the C/X ids they rest on — the renderer rejects ids that don't exist), `status` (`supported` / `favoured` / `possible` / `disfavoured` / `unresolved`) and `tier`. **Only candidates still in play are listed: a candidate that is ruled out stays in the exclusionary table only** (the renderer rejects `status: ruled_out`), and a disfavoured candidate that becomes ruled out (e.g. the mobile phase is confirmed to contain ammonium) moves there. Use as few groups as the cargo needs — a plain taurine conjugate needs just composition and bond (see `example_context.json`); a free bile acid has no cargo table. Section 9 tree leaves may cite `A` ids.
5. **Why the automated tree stalled** (only if it did; otherwise an "Automated Tree Outcome" note keeps the numbering stable).
6. **Unresolved aspects** — explicit list of anything not determinable from this spectrum (e.g., stereochemistry, a specific isomer bin, D-ring position), with the reason. For cargo questions, state what remains open and what would settle it, and refer to the cargo-evidence rows rather than re-listing the candidates.
7. **Species/taxonomic context used**, clearly marked as a *prior*, not evidence — written in three parts (`source_and_diet_context.md` §3): **host prior**, **expected producer** (the clade where the compound is documented) and **plausible route** (diet-derived plausible / diet checked, no match / diet not provided), plus follow-ups that would test the route (context fields `species_context_rows`, `species_context_followups`). When the compound is atypical for the host and no diet was given, say the diet is missing and is the first thing to check — do not ask for it. Never changes a tier.
8. **Chromatographic context** — supporting orientation, never evidence. Chromatography only; the network analog table is Section 11.
9. **Diagnostic decision tree** — see below.
10. **Proposed final structures** (Step 11; in every report — with no bile-acid structure to draw, it says why) — one row per structure still in play: RDKit drawing in the standard ABCD orientation (a partial structure marks unresolved stereocentres with wavy bonds, lists unplaced substituents under the drawing and shades where they may sit, and highlights formula-only units), standardized name (with the name as proposed beneath it when they differ), whole-compound formula and mass, InChIKey for a complete structure, tier, and notes: what is not resolved and what is assumed.
11. **Network analogs** (graphml supplied only; "hypotheses about relatedness, not evidence") — the `network_analogs` table (rows `N1…`, locked numbers), its footer and your `network_analogs.reading`. Absent without a graphml. Tree nodes cite `N` ids only with verdict `neutral`.

### Where the new results go (no template change)

The dust / verdict / ammonium / GNPS2 results fit the existing sections:

| Result | Section |
|---|---|
| Bile-acid consistency verdict and its ceiling tier | **3** (an aspect row) and the Section 9 verdict box (never a tier above `bile_acid_verdict.max_tier`; with `cap_scope: core_call` the other aspect rows are graded on their own evidence) |
| Counted ring ions (with formulas/ppm), ammonium adduct **present**, RT-order **bracketing supports** the candidate | **4** confirmatory rows |
| Dust absent/failed, outlier **excluded as leak**, ammonium **absent** (with its caveats, and naming which free-acid candidates it disfavours or rules out — §5a), library conflicts, RT-order **bracketing conflicts** with the candidate | **4** exclusionary rows (each says what it rules out — or, for an uninformative absence, that it rules out nothing) |
| "Not consistent …" wording, unresolved outliers, `not_assessable` ammonium, ammonium **consistency flags** (and the taurine note), which cargo question is still open after the ranking (the ranking itself lives in the Section 4 cargo-evidence table — never write "none is supported" when the ammonium result is informative), unmatched GNPS2 inputs, RT-order `run_not_in_library`/`before_first`/`after_last` (no bracketing pair), a free-acid vs C/H/O-cargo reading (`isobaric_with_free_acid`) the ions do not settle | **6** |
| Feature/quant summary, co-eluting features | **8** (supporting orientation, never evidence) |
| Network analog table (`N1…`: every library-annotated node and every direct neighbour; the rest in `prepass.md`), your `network_analogs.reading`, and the `--hypothesis` checks that matched | **11** (`network_analogs`, locked numbers; tree nodes cite `N` ids only as `neutral`) |
| A `--hypothesis` check with no network match; a graphml that could not be tied to the spectrum or carries no mass data | **6** |
| Host prior, expected producer, plausible route (diet), follow-ups | **7** (`species_context_rows` + `species_context_followups`; a missing diet for an atypical compound is also listed in **6**) |
| Every cargo candidate still in play (composition, bound residue, linkage, unit identity), with its status, tier and the C/X rows for and against it — including the §5a ammonium ranking and any cargo not in `bile_acid_deltas.tsv` (`conjugated_unlisted` / `residual_candidates`: formula and ppm, `tentative` at most) | **4** cargo-evidence table (`A` rows); Section 3 gives only the call, Section 6 only what stays open |
| Step 0: ion form from the screen, core neutral-loss rung and residual-ion formula, cargo anions, small losses named from [NashDunn2024] | **4** confirmatory rows (tier ≤ `tentative`, tags `[Benchmark201]` / `[NashDunn2024]`); a ranked list with no chosen form, or the `[M+H]+` fallback, goes to **6** |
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
- The input is **negative mode** and Step 0 finds nothing: say the positive-mode rules do not apply, report what the screen did and did not find, and ask whether positive-mode data exist. Do not ask before running Step 0.
- The spectrum shows a genuinely novel fragment pattern with no matching rule in any reference file, and the user wants a full identification rather than "cannot annotate" (in that case, offer the fallback: propose that exact 4-decimal mass-matching against candidate elemental formulas, as illustrated by the specialist's cyclic-dipeptide worked example in `conjugate_fragments.md`, could be attempted, and ask whether the user wants that deeper, more speculative pass — clearly labeled as unconfirmed pending synthetic standard).
- Species/taxonomic origin is relevant to weighing a prior (`nomenclature_glossary.md`) but wasn't provided and would change which candidate is favored.
- *(Not a reason to ask:)* a missing **diet** for a compound atypical for the host — note it in Sections 6–7 instead (`source_and_diet_context.md` §2).
- *(Not a reason to ask:)* missing **dosing information** for a drug-conjugate candidate (Step 3). Keep the call `tentative` and note in Section 6 that dosing records would settle it.
- Any point where proceeding would require guessing rather than citing a specific rule.
