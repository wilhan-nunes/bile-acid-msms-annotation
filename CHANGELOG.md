# Changelog — bile-acid-msms-annotation

Versions follow the skill releases tested in claude.ai (`bile-acid-msms-annotation-vN`, with
minor revisions as `vN.M`).
Each entry records the rule change, the expert reasoning behind it, the report that
prompted it, and the files touched.

## v5.9 — 2026-11-24 (C28 precursor bound; report-rendering text clash)

Both defects were reported by a collaborator running the skill on a dataset with a network.

- **C28 bile-alcohol queries gain a precursor window.** The three track-sheet rows
  (`C28 alcohol - 1OH/2OH/3OH`) constrain only two low-mass side-chain ions (e.g. m/z 121.10 and
  139.11), so a scan whose own precursor is 139.11 satisfied them trivially: 605 spectra with a
  precursor below m/z 300 were called C28 bile alcohols. A C28 trihydroxy bile alcohol is ~434 Da.
  The executed queries now also require `MS2PREC=X AND X=range(min=350,max=2000)` (valid MassQL;
  checked against the real `massql` engine). The lower bound sits below [M+H-3H2O]+ (~381) so
  in-source water losses still pass; confirmed by the skill owner. Applied at load time in
  `query_catalog.py` (`adapt_c28_precursor`), so `scripts/rules/BA track sheet - PostMN MassQL
  table.tsv` stays verbatim and `published=True` returns it as written. `msql_eval.py` supports
  `X=range(min=..,max=..)`; a scan with no precursor fails with a stated reason.
- **Report no longer stops on "(e.g. N2)".** The parity sentence in `prefill_context.py` said
  "an even number of N (e.g. N2)"; with a graphml supplied, `network_check` read `N2` as a network
  analog id and aborted rendering. It now says "(e.g. two nitrogens)".
- Files: `scripts/query_catalog.py`, `scripts/msql_eval.py`, `scripts/prefill_context.py`,
  `scripts/annotate_spectrum.py`, `scripts/tests/test_pair_floor.py`, `scripts/tests/synthetic.py`,
  `SKILL.md` (name), `CHANGELOG.md`. Known unrelated failure:
  `test_fast_path.py::test_overflow_check_flags_a_wide_table` fails on the unmodified code too.
- Note: `references/carbon_count_massql_table.md` still lists the C28 queries as published.

## v5.7 — 2026-10-27 (C24 alkamine observation and nomenclature)

- **Step 4 adds an expert-supplied observation:** when the higher-m/z C24 alkamine-pair ion
  (359.2945 for monohydroxy, 357.2788 for dihydroxy, 355.2632 for trihydroxy, etc.)
  is very intense, often the base peak, a C24 alkamine conjugate is highly probable.
  The matching partner ion, precursor formula and cargo evidence still need checking;
  free bile acids can share some of these ions. This observation has no measured
  false-discovery rate.
- **Nomenclature:** `alkamine` replaces `alkylamine` in the skill text, reference
  documentation and five core-screen query labels. The MassQL query strings are unchanged.
  Files: `SKILL.md`, `CHANGELOG.md`, relevant `references/` and `scripts/` files.

## v5.6 — 2026-10-23 (drug and xenobiotic cargos as a reasoning step)

- **Step 3 now asks whether an unlisted cargo could be a drug.** For any cargo mass the
  `bile_acid_deltas.tsv` rows do not explain, the agent reasons about a drug or xenobiotic joined
  to the bile acid: drug neutral = residual + H2O; C-24 amide (amine drug), C-24 ester (hydroxyl
  drug) or ring-hydroxyl ester (carboxylic-acid drug), with or without a spacer; triggers (residual
  ≥ ~150 Da, high RDBE, a fit only with F/Cl/Br/P, which are added by hand with the MS1 Cl/Br A+2
  check); drug metabolites; drug-derived product ions; and a covalent-vs-cluster check
  (BA + D − H2O versus [BA + D + H]+). Rules (b) and (c) apply unchanged: a drug is named only with
  ≥ 2 independent ions, library names and assumed dosing are never evidence, and without dosing
  context the call is `tentative` at most ("formula consistent with a <drug> conjugate").
- **"When to ask the user":** missing dosing information is not a reason to ask; it goes to
  Section 6 as what would settle the call.
- Reasoning only: no script, table or template change. Files: `SKILL.md`.

## v5.5 — 2026-10-21 (a relaxed gate never stops the analysis; open-ended cargo reasoning)

The v5 TODOs 3 and 4. Both rules existed in part; the code and the wording still let the agent stop
at a relaxed core call or treat the cargo list as closed.

- **A relaxed-gate pass caps the core call only.** A C24 pair that clears only the adapted 1 % floor
  ([Adaptation-2026-10-18]) still caps the bile-acid call and the overall / verdict-box tier at
  `tentative`, but no longer reads as a cap on every later step.
  - `verdict.py`: new `cap_scope` (`"core_call"` for a relaxed pass). The reason and the
    `required_checks` say Steps 2–10 continue, each later claim graded on its own evidence; the
    `cap_tier` docstring matches.
  - `annotate_spectrum.py`: the relaxed note is keyed on `pair_gate == "relaxed"`, not on the reason
    text. When no tree path is satisfied and the weakest pair ion is under 5 % (the stage1 queries
    need ≥ 2 %, `Dihydroxy_stage2` ≥ 5 %), the note names those floors and sends the agent to the
    Step 5 fingerprint / dust-ratio fallback instead of "no isomer bin". prepass.md says "core-call
    confidence ceiling". The published MassQL floors are unchanged.
  - `prefill_context.py`: the core row and the `aspect_rows` / `decision_tree_verdict` TODOs state
    the scope. SKILL.md Step 1, Step 5 ("an unsatisfied tree never skips this step"), Calibration
    and "Where the new results go"; `quick_rules.md`.
- **Cargo reasoning is open-ended; `references/bile_acid_deltas.tsv` is the one cargo list.**
  - `dust_region.CARGO_DELTAS` is built from the TSV's 39 cargo rows (amidation, sulfation,
    phosphorylation, glycosylation, acyl), up from 9 hard-coded ones; the old 9 are the fallback
    when the file is missing. Old names kept (`sulfate`, `glucuronide`, `ornithine (low
    confidence)` with a `low_confidence` flag). The Step 0 ion-form fit uses the same set.
  - **C/H/O cargos are isobaric with free acids.** Acyl, hexose and glucuronide are CH2/O/H2 sums,
    so the same composition is a free acid: such matches carry `isobaric_with_free_acid` and a
    `free_acid_reading`, and the free-vs-conjugated conflict rule makes them `ambiguous`, never a
    silent `unconjugated`.
  - **Core hint.** `classify_precursor(core_hint=…)` takes the carbon / hydroxyl count of the core
    pair hit (or the Step 0 ladder rung). Each match records `core_agrees_with_hint`; agreeing
    readings sort first and are named in the reason; for an ambiguous class the hint fills
    `preferred`. The hint never sets the status.
  - **New status `conjugated_unlisted`.** No TSV row fits, but precursor − a hint-consistent core
    leaves a 40–500 Da residual with a C/H/N/O/S formula (≤ 3 mDa, RDBE ≥ 0). Each
    `residual_candidates` entry gives the core, residual, formulas with ppm, the nearest TSV rows,
    pairs of listed cargos that sum to it, and other-table names. Without a hint the residuals are
    listed and the status stays `unknown`; when the hint disagrees with every listed match they are
    listed next to the matches. `apply_outlier_policy` routes `conjugated_unlisted` outliers to
    `candidate_cargo_ion`.
  - prepass.md shows the hint, the isobaric flag and the residuals; prefill's agent notes list the
    `candidate_cargo_ion` outliers and residuals with "reason beyond the table".
  - SKILL.md: the TSV is Step 3's cargo vocabulary in every report (the network tables stay
    graphml-only; `delta_lookup.py <mass>` works without a graphml); new Step 3 paragraph "Cargos
    beyond the table" (other amino acids / peptides, amines, sugars, acyl / ester and multi-unit
    cargos, unusual adducts and in-source losses); a formula-only cargo is `tentative` at most and
    naming one still needs ≥ 2 independent ions. `conjugate_fragments.md` ("Cargos not in this
    table"), `dust_region_rules.md` §4, `quick_rules.md`, `citations.md`, `scripts/README.md`.
  - **Expect more coincidental matches.** With 39 cargos, about 9 % of random precursors in m/z
    350–800 match something under the three assumed adducts (about 4.5 % with one measured adduct),
    and with a hint almost any residual ≥ 40 Da has some formula — which is why a residual is a
    hypothesis for Step 3, not a call.
- **Tests.** `test_pair_floor.py` (+3: scope, relaxed spectrum keeps every pre-pass output, the
  1.5 % fallback note); `test_any_input.py` (+1: a pasted peak list with the pair at 3 % renders a
  report with a partial Section 10 structure); `test_dust_gnps2.py` (+6: TSV source, Tyr-CA,
  `conjugated_unlisted` with and without a hint, isobaric flag, prepass end to end). Two existing
  expectations changed because the larger list adds real matches: 466.3150 [M+H]+ also fits serine /
  threonine on C23 / C22 cores, and 390.3003 [M+NH4]+ is now `ambiguous` (C22 + acetyl = a free C24
  acid). All 13 suites pass (258 tests).

## v5.4 — 2026-10-21 (clickable evidence ids; annotation logic unchanged)

Presentation only, like v5.3.

- **Every cited id links to its row.** C/X/A/N rows carry an `ev-<id>` anchor; the Section 9 tree
  chips, the cargo table's for/against chips and ids cited in prose link to it. Clicking opens the
  row's collapsed section, scrolls to the row and flashes it, and puts a ↩ on the row that returns
  to the exact chip clicked. A `#ev-C3` URL opens on that row. Links survive into the PDF; the ↩
  is hidden in print.
- **Prose citations are explicit: `[#C3]`.** A bare `C3` is as often carbon 3 (or `C24` a core
  size, `X1` a skeleton slot) as an evidence id, so only the marker is linked. `render_report.py`
  rejects a `[#…]` id that is in no table. `example_context.json` shows it in the Section 3
  cargo call (`see [#A1]–[#A2]`).
- **Files.** `report_template.html`, `render_report.py` (`CITE_RE`, check in `resolve_context`,
  chips in `render_html`), `tests/test_report.py` (+2), `example_context.json`, regenerated
  example HTML/PDF, SKILL.md (evidence-id rule), `scripts/README.md`.

## v5.3 — 2026-10-20 (HTML report by default; collapsible sections; Section 11 network analogs; annotation logic unchanged)

Presentation only: the pre-pass, the evidence rows, the tiers, the tree and Sections 1–10 are
unchanged.

- **HTML by default, PDF on request.** `render_report.py --context … --out <stem>` writes only
  `<stem>.html` and exits 0; validation, quote attachment, the `TODO:` gate and the network checks
  are unchanged. `--pdf` also writes `<stem>.pdf` with the same engines (headless
  Chrome/Chromium/headless_shell, WeasyPrint fallback) and the same no-engine behaviour (exit 2,
  HTML kept), then runs the overflow check (`--no-overflow-check` still skips it). The PDF is
  rendered from a fully expanded copy of the HTML, and the "Download this report as PDF" link
  appears only when `--pdf` was used. `--html-only` is accepted as a hidden no-op. The agent gives
  the user the HTML path and makes the PDF only when asked.
- **Collapsible sections.** Each section is a `<details>` element: 1, 2, 3, 9 and 10 open by
  default, 4–8 and 11 closed. Browser printing expands them all; the PDF always shows every
  section.
- **Section 11, Network analogs.** The `network_analogs` table (rows `N1…`, graphml only) moves out
  of Section 8 into its own Section 11, "Network analogs (graphml; hypotheses about relatedness,
  not evidence)", after Section 10, closed by default. Section 8 is chromatography only. A report
  has 10 sections without a graphml and 11 with one. Tree nodes still cite `N` ids only as
  `neutral`.
- **Docs.** SKILL.md (fast path, rules, network enforcement, Steps 9–10, "Output format",
  Sections list, "Where the new results go"), `README.md`, `scripts/README.md`.

## v5.2 — 2026-10-20 (network analogs and delta tables; graphml path only)

Nothing changes when no graphml is supplied: on scan 1228 (`BAXplate23_C10.mzML`),
`prepass.json` and `prepass.md` from this version match v5.1 exactly, and Step 0 D and the
[NashDunn2024] reference are untouched.

- **Why.** The user asked for three things. First, use every available delta table when reasoning
  about a mass-shift hypothesis (e.g. "is the 79.957 of a sulfation consistent with what is
  observed?"), but only when a graphml is supplied. Second, a summary of every possible analog in
  the network during the reasoning. Third, network values must come from the graphml, never assumed.
- **What the code did before.**
  - The fast path never passed `--graphml`, and prefill and the renderer never read the network.
  - Only 8 direct neighbours were kept.
  - The loader read only `cosine_score`/`mass_difference`/`Compound_Name`/`Smiles`. A real
    Cytoscape re-export (`car_plusrise/PlusRise_network.graphml`) uses
    `deltamz`/`EdgeScore`/`library_compound_name`/`library_SMILES`, so it yielded no deltas, no
    cosines and no library names, with no warning.
  - The stored edge delta has an inconsistent sign: on that file, 40 of the component's 84 edges
    disagree with m/z(source) − m/z(target).
- **Delta tables.**
  - `references/suspect_library_deltas/`: the [Bittremieux2023] suspect-library deltas (1,350
    observed with counts, 1,527 curated), built by `scripts/build_suspect_delta_tables.py`.
  - `references/bile_acid_deltas.tsv`: the skill's own bile-acid layer, 51 rows with masses
    computed from the formulas. It covers amidations (taurine, glycine, the amino acids,
    polyamines), SO3 next to HPO3, glucuronide, hexose, core and acyl shifts, and ion-form
    differences. It fills gaps such as taurine +107.004, which the suspect table lists (count 56)
    without a rationale.
- **`scripts/delta_lookup.py`.**
  - One lookup over the bile-acid layer, [NashDunn2024] and both [Bittremieux2023] tables.
  - A negative Δ matches the addition tables as `reverse`, with the formula flipped.
  - Residue swaps are kept out of the labels.
  - `--hypothesis <name|formula|mass> --prepass` lists every network analog whose total Δ, or any
    far hop (each listed once), matches the modification. A miss is stated explicitly.
- **`gnps2_io.py`.**
  - Attribute aliases, with `fields_used` recording which names were read.
  - Feature ids found in `name`/`shared name` (Cytoscape SUID node ids).
  - With a focus, the focus node's whole component is kept.
  - `Network.signed_delta` computes Δ from the node m/z. The stored value is checked for magnitude
    and sign, never used.
  - `mass_data` is `nodes` / `edges_only` / `none`.
- **`scripts/network_analogs.py`.** Every node of the component, each with:
  - the shortest path (ties broken by the highest minimum cosine);
  - Δ = query m/z − node m/z, and each hop named;
  - candidates and the candidate query formula (library SMILES via RDKit + Δ formula);
  - an ion-form flag and an implication line.

  The pre-pass writes it to `prepass.json` (`gnps2.network.analogs`) and `prepass.md`. All direct
  neighbours are now listed, with Δ from the node m/z.
- **Report.**
  - Section 8 gets a "Network analogs" table (rows `N1…`: library-annotated nodes and direct
    neighbours; the rest stay in `prepass.md`), a footer on sign convention, fields read and
    flipped edges, and the agent's `network_analogs.reading`, the one `TODO:`.
  - Tree nodes may cite `N` ids only with verdict `neutral`.
- **Enforcement (`scripts/network_check.py`, run by `render_report.py`).** The renderer refuses:
  - a missing analog block;
  - an unknown `N` id;
  - an edited `N` row;
  - an `N` row that differs from the graphml, which is read again (`--graphml` when it has moved);
  - a decimal number in network prose that is not an extracted value, a table value or an
    evidence m/z.
- **Docs.** SKILL.md has a new subsection, "Delta mass reference and network analogs (graphml
  supplied only)", plus graphml hooks in the fast path, Steps 2, 3 and 9, the GNPS2 inputs table
  and "Where the new results go". Also updated: `quick_rules.md` (new table), `citations.md`
  (`[Bittremieux2023]`, `[skill]` layer), `scripts/README.md` and `README.md`.
- **Tests.**
  - `tests/test_delta_lookup.py` (14) and `tests/test_network_analogs.py` (20, with a
    Cytoscape-style fixture whose stored sign is flipped), both added to `bundle_skill.sh`.
  - `test_dust_gnps2.py`'s focus test was renamed for the component semantics.
- **End-to-end check.** On a real 38-node component (`PlusRise_network.graphml`, scan 12910, a
  carnitine, not a bile acid), the run went from extract, pre-pass with the graphml and prefill to
  a PDF with the Section 8 table and no overflow. The renderer refused five tampered contexts:
  an invented Δ, an unknown `N` id, an edited row, an `N` id on a `pass` node, and a deleted block.
- **Not validated.** No benchmark spectrum carries a network, so the [Benchmark201] numbers do not
  cover this path. Every network-derived statement is capped at `tentative` and never changes a
  verdict or tier.
- **Not done:** `example_context.json` has no analog block. It is a real worked report (scan 2588)
  without a network, and a made-up network does not belong in it; prefill writes the block.

## v5.1 — 2026-10-20 (Section 10: proposed final structures; annotation logic unchanged)

A new step after the reasoning, Step 11, required in every report. Nothing in the pre-pass,
Sections 1–9, the evidence rows or the tiers changed; Section 10 reads the finished calls and
feeds nothing back.

- **Why.** The user asked for the proposed final structures as drawn chemical structures at the
  end of the report, always in the standard bile-acid orientation, with names standardized by
  the `metabolite-annotation-cleanup` skill, in that table only.
- **`scripts/final_structures.py`.** Reads `final_structures` (one `{name, smiles, tier,
  differs_by}` per candidate still in play) from the filled context and adds RDKit facts
  (formula, monoisotopic mass, InChIKey), an optional mass check against the cache's
  `xic_basis.neutral_mass` (`--cache`, 10 ppm, warning only), the standardized name, and an
  inline SVG. The ABCD core is pinned to a fixed template (ring A lower left, D upper right,
  C18/C19 up, side chain to the right) matched with an any-bond-order SMARTS, so ketones, Δ bonds,
  5α/5β, C23–C27 side chains and bile alcohols all match; a non-steroid falls back to RDKit's
  default layout with a note.
- **Naming.** The cleanup skill is vendored unchanged in `scripts/metabolite_annotation_cleanup/`
  (Python only; its `SKILL.md` is the `README.md`; its three test suites pass there). The cascade
  cleans the proposed name; PubChem is queried by the structure's InChIKey/SMILES; the cleanup
  skill's display chain picks the label. The PubChem title is used only for a structure match
  with every stereocentre defined whose record lists the proposed name among its synonyms: in
  testing, the flat cholic-acid record is titled "Ox bile extract" and the 3β-epimer of TCDCA
  "Ursodeoxycholic Acid impurity 101". Otherwise the cleaned label stays and the note says why.
  `--no-pubchem` cleans offline. The tier is copied and never changed.
- **Template.** Section 10 after the Section 9 verdict box.
- **Required in every report.** In the first claude.ai test runs Section 10 was left out, because
  Step 11 was optional and nothing enforced it. Now `prefill_context.py` writes
  `final_structures` as a `TODO:` (so the TODO gate blocks rendering until the reasoning fills it),
  `render_report.py` rejects a context without it, and `[]` is accepted only with
  `final_structures_reason`, which Section 10 prints ("No structure is drawn: …"). When the
  entries were filled but `final_structures.py` was not run, `render_report.py` draws them itself
  (`--no-pubchem` to name them offline), without the `--cache` mass check. It runs the script as a
  child process: importing WeasyPrint after RDKit in one process crashes with a segmentation fault
  (found when the report tests first rendered structures), and WeasyPrint is the PDF fallback where
  no Chrome is installed. `example_context.json` now carries Section 10 entries (inputs only).
- **Partial structures.** When the reasoning supports a structure but not every aspect of it,
  Section 10 still draws it: the claimable skeleton in `smiles`, undefined stereocentres as wavy
  bonds, `unplaced` substituents (counted, not placed) listed under the drawing with their
  possible rings or positions shaded in the `position_indicator` colour and added to the formula
  and mass, `tentative_parts` (e.g. a formula-only cargo) highlighted in their role colour, and
  `not_resolved` / `assumed` lists in the Notes. A partial skeleton gets no InChIKey and no
  PubChem lookup. Insufficient evidence makes a partial structure, not an empty section.
- **Environment.** `rdkit` added to `requirements.txt` and `setup_env.sh`.
- **Version in the name.** SKILL.md's frontmatter is now `name: bile-acid-msms-annotation-v5.1`,
  so the installed skill shows its release (this reverses v5's "the skill keeps its name").
  `prefill_context.py` reads the name from that frontmatter, so the report footer names the
  release that produced it. The folder and the bundle stay `bile-acid-msms-annotation`.
- **Repository README.** `README.md`: what the skill does, how to build the zip, how to install it
  in Claude (claude.ai upload, Claude Code skills folder), and how to use and test it.
- **Tests.** `scripts/tests/test_final_structures.py` (23), added to `bundle_skill.sh`;
  `test_fast_path.py` and `test_any_input.py` count `final_structures` among the judgment TODOs.
- **TODO (next iteration):**
  - **Bundle by allowlist.** `bundle_skill.sh` excludes by pattern, and `scripts/.pytest_cache/`
    slipped in. Switch to a list of what ships, then unzip the bundle and run the test suites from
    that copy, so a runtime file left off the list fails the build instead of shipping. Leave out
    what the skill never reads: `assets/session-transcripts/*/transcript.json` (8.9 MB) and
    `frames/` (8.5 MB; keep `curated_notes.md` and the README), `example_rendered.pdf/.html`,
    `.gitignore`, `scripts/transcription/`, `bundle_skill.sh`. That takes the zip from ~27 MB to ~9 MB.
  - **Source documents from the GitHub repository.** Every reference that says a source file
    "ships with" / is "bundled with" the skill (SKILL.md's source-documents paragraph,
    `references/citations.md` "What ships with this skill", `core_structure_reference.md`,
    `stereochemistry_and_caveats.md`'s session-transcript row, `assets/session-transcripts/README.md`)
    should say it is available in https://github.com/wilhan-nunes/bile-acid-msms-annotation
    instead, for the files the allowlist drops, starting with the scanned PDFs in
    `assets/precursor-tables/` and `assets/bax-plate-extractions/` (5.3 MB) if they go too.
  - (Items 3–4, relaxed gate and open-ended cargo, done in v5.5.)

## v5 — 2026-10-18 (Step 0 screen; Na/K/dimer/negative ion forms; branch `v5`)

Rule changes from the v5 draft (`temp/bile-acid-msms-annotation-v5.skill`, SKILL.md only), with
the code it needed. The skill keeps its name; the v5 draft's `-v5` name, its short description
and its "copy of the original skill" paragraph were not taken.

- **Why.** In the 201-spectrum benchmark [Benchmark201] most missed bile acids lacked the
  diagnostic pair because the ion was sodiated, potassiated, a dimer or negative mode, or barely
  fragmented. A missing pair alone no longer means "not consistent".
- **Step 0 (`scripts/core_loss_screen.py`, run inside the pre-pass).** A: neutral mass under every
  ion form, kept when it fits a bile acid / conjugate within 8 ppm, with companion ions and MS1
  support; a dimer needs its monomer ion. B: core neutral-loss ladder (C23–C28, 1–5 OH, ≥2 % base,
  0.01 Da) with unrestricted C/H/N/O/S/Na/K formulas for the residual ion under each charge
  carrier. C: negative-mode cargo anions (taurine 124.0074, glycine 74.0248). D: small losses named
  from [NashDunn2024]. Everything from it is capped at `tentative`.
- **Verdict.** New label `bile_acid_like_step0`: no pair and no dust but a core loss, or negative
  mode with a core loss or cargo anion. Negative mode with neither stays `unresolved` and asks for
  positive-mode data. "Not consistent" now also requires that Step 0 found no core loss.
- **Ion forms.** `ms1_context` adds `[2M+H]+`, `[2M+Na]+`, `[2M-H]-`, `[2M-2H+Na]-` (and, for
  Step 0 only, `[M+H-2H2O]+`), each with its molecule count and atoms. `extract_context.py` uses
  the Step 0 form when the MS1 does not settle it, instead of always assuming `[M+H]+`.
  `dust_region.classify_precursor` accepts any of these forms.
- **Formulas.** `formula_table.py` lets fragments keep Na or K when the precursor carries it,
  doubles the bounds for a dimer, and assigns negative ions with the electron added (it was
  cation-only and C/H/N/O/S-only, so a sodiated cargo ion such as [tyrosine+Na]+ 204.0631 had no
  formula). New `metal` column.
- **References.** `references/nash_dunn_2024_mass_differences.tsv` (SI File 3, 271 rows, 150 kept;
  two SI typos recomputed) + `scripts/build_mass_diff_table.py`; `[NashDunn2024]` and
  `[Benchmark201]` in `citations.md`; Step 0, the 2-ion cargo rule and the caps in
  `quick_rules.md`; the negative-mode exception in `stereochemistry_and_caveats.md` §6. Seven of
  the draft's inline mass values are not in the paper (SO3, HPO3, malonyl, succinyl, benzoyl,
  glutaryl, HMG) and are marked † as formula masses.
- **SKILL.md.** Design principle (evidence → links → reasoning), Step 0, the mass-difference
  reference, the split Step 1 row, the core-vs-cargo oxygen rule, cargo rules (a)–(c), the
  benchmark section, Step 0 rows in "Where the new results go". "Relaxed gate" is defined as a
  pair found only below the 5 % floor — an inference from the benchmark text; confirm with the
  draft's author.
- **Every input reaches the PDF.** `extract_context.py` also takes `--mgf F --scan N` and
  `--peaks P` (file or pasted text, `--precursor`, `--polarity`, `--scan` label), writing the same
  cache with no MS1, no XICs and empty run facts, each recorded with its reason. A peak list with no
  precursor label uses its highest m/z peak and Section 1 says so. `prefill_context.py` labels the
  sources by input (mzML / MGF entry / peak list), writes "not recorded" for a missing RT and one
  Section 8 row saying chromatograms are unavailable; `plot_spectrum.py` prints "RT not recorded";
  `annotate_spectrum.py --context` on an MGF cache keeps the MGF scan for the GNPS2 join. Tests:
  `scripts/tests/test_any_input.py` (7) — MGF, unlabelled peak-list file and pasted text each reach
  a PDF; the MGF cache gives the same pre-pass as the direct MGF read.
- **Core-pair floor 5 % → 1 % ([Adaptation-2026-10-18], skill owner).** The six C24 pair queries
  run with `INTENSITYPERCENT=1`; `query_catalog.py` applies it at load time and the rule file keeps
  the published 5 % (`load_core_screen_queries(published=True)`). The pre-pass records
  `bile_acid_verdict.pair_gate` (`published` / `relaxed`); a relaxed-only pass is capped at
  `tentative`, and prefill's core row names the adapted floor. On the 323 library spectra: 4 verdicts
  changed (dust-only → bile acid, tentative) and 10 cholic-acid [M+NH4]+ spectra gained the C24
  trihydroxy hit next to the C24-alkamine one. Tests: `scripts/tests/test_pair_floor.py` (6).
- **PDF engine order.** `render_report.py` now prefers Playwright's `chrome-headless-shell` over the
  full Chromium. In sandboxed shells the full build starts but never writes the PDF, so each render
  waited the 120 s timeout plus 60 s for the overflow check before falling back to WeasyPrint (and
  the overflow check could not run). The headless shell writes the PDF in ~2 s and runs the overflow
  check. `test_fast_path.py` now passes 14/14; its two PDF/overflow failures were this.
- **Specialist quotes back in the evidence rows.** The v3 reports quoted the specialist in the
  Section 4 rows with transcript/notebook tags (Taurine cargo — “a dead giveaway”, 201 —
  “keno always has a nice 201”, `[Transcript-UCSD9]`, `[Notebook p.24/26]`). The v4 fast path
  dropped them: `prefill_context.py` cites reference files only, and rows were written from that.
  New `references/specialist_quotes.json` (26 quotes, each verbatim from a reference file, with
  that file's tags) and `scripts/specialist_quotes.py`, which attaches them by row kind (core pair,
  dust, precursor arithmetic, ammonium absent), by ion (126.0219, 90.0550, 201.1638, 201/211,
  208.0638 at ≥ 30 % in confirmatory rows, 309.2577, 480.2778) or by a row's `quote_ids`.
  Prefill attaches them to its rows; `render_report.py` attaches them again before rendering, so
  rows written by hand get them too (idempotent; an unknown id is a ContextError). The 90 and 480
  masses are formula masses for the references' nominal values. Tests:
  `scripts/tests/test_quotes.py` (9; includes the word-for-word check against the reference files),
  plus one in `test_fast_path.py` (now 15).
- **Not done.** The report template has no Step 0 section; its results go in the existing
  evidence rows.
- **TODO (open after v5):**
  - Other 5 % floors were left as published: the C27 core ion (`C27 - Monohydroxy` …
    `Pentahydroxy`) and `Dihydroxy_stage2`. The tree's stage-1 queries use 2 %, so a C24 pair between
    1 % and 2 % passes the screen but cannot enter the tree. Decide whether these follow the 1 %.
  - Measure the false-positive rate of the 1 % floor on a non-bile-acid set ([Benchmark201] gap list).
  - `[M+NH4]+` core loss: the ladder looks only at precursor − L, but an ammonium adduct usually
    loses NH3 first, so add a precursor − NH3 − L rung. Orbitrap library scan 121 (m/z 529.2944)
    is still "not consistent" for this reason.
  - ¹³C isotope precursors: when the precursor picked is the ¹³C peak, Step 0 chooses a wrong form
    (library scans 69 and 287 → `[M+H-2H2O]+`); detect the isotope precursor before ranking forms.
  - Re-run [Benchmark201] once its spectra and scoring scripts are in the repository; the v5
    numbers could not be re-checked here.
  - MGF `RETENTION_TIME=` (minutes, as in the bundled Orbitrap library) is not read — only
    `RTINSECONDS=` — so those entries report "RT not recorded".
- **Tests.** `scripts/tests/test_step0.py` (13), `scripts/tests/test_mass_diff_table.py` (7).

## v4 — 2026-10-13 (fast path; annotation logic unchanged)

Speed and fewer retries, plus one figure change. No annotation rule, reference file, citation,
confidence tier, report section or section number changed; the pre-pass JSON for scan 5499 of
`20240909_Erin_CirMiceBApos_771_StomachConts_618_T8__1_.mzML` is identical to v3.1's.

- **Setup.** `scripts/setup_env.sh` installs only missing packages. `render_report.py` also finds a
  Playwright Chromium (`/opt/pw-browsers`, `$PLAYWRIGHT_BROWSERS_PATH`, `~/.cache/ms-playwright`)
  before falling back to WeasyPrint.
- **One mzML read.** `spectrum_io.IndexedMzml` fetches the target by id and only the nearest MS1
  and the ±10 s MS2. `extract_context.py` writes `context_<scan>.json/.npz` (peaks, whole-run
  ±5 ppm XICs with picked peaks, run facts, same-precursor MS2); every later script reads it.
  `annotate_spectrum.py --context`, `--json-out` + `--md-out` in one run; massql progress output
  silenced; `--engine pure` default, `both` only for borderline ratios.
- **Bundled scripts** for what was improvised: `formula_table.py` (CHNOS formula per peak, sulfur
  near-miss, shared offset, ³⁴S, ¹³C / no-formula flags), `adduct_context.py --summary`,
  `plot_spectrum.py`, `prefill_context.py` (every mechanical report field, `TODO:` for the rest,
  stable C/X ids, `_next_ids`, `_agent_notes`).
- **Renderer.** Refuses any `TODO:`; prints tables/figures wider than the page after the PDF;
  warns when `spectrum_caption` does not match the drawn figure. Template: narrow columns wrap at
  spaces (never inside a number), Source cells may break anywhere, multi-ion rows take lists.
- **Section 2 figure.** Two stacked full-width panels (full range; dust region + core pair on its
  own scale), palette colors only, vertical 4-decimal labels, legend of the roles present.
  Example PNG redrawn for scan 2588 (peaks from MassIVE MSV000097131 via the GNPS2 resolver).
- **SKILL.md.** Fast-path block; read `references/quick_rules.md` first and open full reference
  files only for the section a call depends on; no ad hoc scripts for what the scripts cover;
  never re-read the mzML after `extract_context.py`.
- **Run time in the report.** `extract_context.py --started-at` (default: its own start) records when
  the annotation began; prefill copies it to `annotation_started_at`; the renderer prints
  "Run time: …, start to finish" under the title and in the footer.
- **Skill name** stays `bile-acid-msms-annotation` (no version suffix); versions live in this file.
- **Tests.** `scripts/tests/test_fast_path.py` (14): indexed reads, identical pre-pass, cache
  contents, prefill fields and TODO gate, figure axes/colors/labels, Playwright PDF + overflow.

## v3.1 — 2026-10-12 (in progress, not yet pushed)

### Rule change: ammonium adducts flag a free carboxylic acid — use it to rank candidates

**Source.** `[Specialist heuristic — Revision-2026-10-12]`, feedback on the v3 report for
scan 5499 of `20240909_Erin_CirMiceBApos_771_StomachConts_618_T8.mzML`
(precursor 669.4142 `[M+H]+`, C35H60N2O8S, cholyl-Met-[C6H13NO3]).

**What the v3 report did.** It found no `[M+NH4]+` (expected 686.4408) among the co-eluting
MS1 ions — even though `[M+Na]+` and `[M+K]+` were present in the same scan, so the MS1
could have shown it — and listed this as a tentative exclusionary row (X10). But in
"Unresolved aspects" it still wrote, for the C6H13NO3 unit, that hydroxy-leucine/isoleucine,
hydroxy-norleucine, threonine ethyl ester and serine propyl ester were equally possible —
"none is supported over the others by a tabulated rule".

**Expert reasoning.** The general rule is that **ammonium adducts are seen when a free
carboxylic acid is present**. In this molecule the cholic C-24 COOH and the Met COOH are both
amidated, so the only possible free carboxyl is on the C6H13NO3 unit. With no `[M+NH4]+`
among the co-eluting ions, a free carboxylic acid is unlikely: the free hydroxy-amino acids
(hydroxy-leucine/isoleucine, hydroxy-norleucine) can be ruled out, and an **ester** (e.g.
threonine ethyl ester, serine propyl ester) is favoured.

**New rule (written into the skill).**
1. The specialist's general rule — free carboxylic acid → ammonium adduct seen — is now the
   default reading of the ammonium check; the older "some bile acids don't form ammonium
   salts" note (Notebook p.24) is kept as the competing explanation that caps the tier.
2. Whenever a formula (of the molecule, a cargo or a cargo sub-unit) leaves several candidate
   identities, the ammonium result **must be applied to the candidate list** before the
   candidates are called indistinguishable. Count free acidic groups (free –COOH, –SO3H,
   glucuronide –COOH, phosphate) on each **whole intact candidate**, then:

   | Ammonium state | Mobile phase NH4+ | Free-acid candidates | Blocked candidates (esters, amides, lactones) | Tier |
   |---|---|---|---|---|
   | absent, informative | yes | ruled out | favoured | `probable` (no free COOH) |
   | absent, informative | unknown | disfavoured | favoured | `tentative`; ask the user |
   | absent | no | not affected | not affected | nothing inferred |
   | present | any | favoured (unless a group shared by all candidates explains it) | disfavoured | `tentative` |
   | ambiguous / not assessable | — | not affected | not affected | nothing inferred |

3. The rule ranks candidates but never names the blocking group; choosing among blocked
   candidates (ethyl vs propyl ester, etc.) still needs fragment evidence.
4. Reports must state the ranking — in the new Section 4 cargo-evidence table (below) — instead
   of "none is supported over the others" whenever the ammonium result is informative.

**Expected effect on the scan-5499 report.** The C6H13NO3 row would read: *"an ester (e.g.
threonine ethyl ester or serine propyl ester) is favoured over a free hydroxy-amino acid
(hydroxy-leucine/isoleucine, hydroxy-norleucine) because no `[M+NH4]+` is seen among the
co-eluting ions; which ester is not determined"* — `tentative` with the mobile phase unknown,
`probable` if the mobile phase is confirmed to contain ammonium.

### Report template change: new "Cargo evidence" table in Section 4

**Source.** User review of the scan-5499 report (2026-10-12): cargo possibilities were split
between Section 3 (Proposed annotation) and Section 6 (Unresolved aspects). All of them should
be organised in one dedicated table. Approved from a preview of the scan-5499 report; the
"residue bound to the bile acid" group was then simplified by dropping ruled-out candidates.

**What changes in the report.**
1. Section 4 keeps the confirmatory and exclusionary tables unchanged and adds a third table,
   **Cargo evidence — what is attached to the bile acid**, after the exclusionary table.
2. It is grouped by the question the cargo raises (composition; residue bound to the bile acid;
   bond to the bile acid; bond between units; identity of each unresolved unit). Each group
   header carries the call and tier.
3. One row per candidate, `A1…`: candidate (+ formula / free-acid count), evidence for and
   evidence against (short reason + chips linking to the C/X rows), status (`supported`,
   `favoured`, `possible`, `disfavoured`, `unresolved`) and tier.
4. **Only candidates still in play are listed.** Ruled-out candidates (e.g. MetO-Leu, plain
   cholyl-Met, taurine/glycine/… for scan 5499) stay in the exclusionary table only; the
   renderer rejects `status: ruled_out` in the cargo table.
5. Section 3 gives one call per cargo aspect and points to the A rows; Section 6 lists only what
   stays open and what would settle it. Section 9 tree leaves may cite A ids.

### Rule change: check the diet when a compound is typical of another clade (Section 7)

**Source.** `[User feedback — Revision-2026-10-12 (diet)]`, review of the v3 report for scan 3407
of `20240909_Erin_CirMiceBApos_004_IlealCont_134_T12__1_.mzML` (cholyl-cysteinolic acid,
C27H47NO8S, `[M+NH4]+` 563.3360).

**What the v3 report did.** The annotation was correct, and Section 7 correctly noted that
cysteinolic-acid amides are documented in marine fish `[Hagey-Fishes]`. But it ended with
"whether this conjugate is host-made, microbial or diet-derived cannot be judged from MS/MS".

**Expert reasoning.** The open question was how a fish-type compound gets into mice. The study
fed LabDiet 5010, whose 4th ingredient is **Fish Meal** (verified on the manufacturer's page,
2026-10-12). Fish meal is made from whole fish, so a fish bile acid in mouse gut contents is
expected if it is diet-derived.

**New rule (written into the skill).**
1. When the annotated compound is documented mainly in another clade (fish, sharks, birds,
   reptiles), Section 7 checks the **diet** before calling the origin unknown.
2. Diet is an optional input. If it is missing, the skill **does not ask** — it states in
   Sections 6 and 7 that the diet was not provided and is the first thing to check.
3. Section 7 is written in three parts, always in this order: **host prior**, **expected
   producer** (clade + citation), **plausible route** (diet-derived plausible / diet checked,
   no match / diet not provided / not needed), followed by follow-ups that would test the route:
   run the chow; purified fish-free diet control; stomach → small intestine → faeces gradient;
   co-occurring markers of the same source; germ-free/antibiotic animals.
4. Context only: it never changes a tier and never rescues a weak spectral call.
5. A verified-chow table records checked diets; a chow not in it is *unknown*, not fish-free.
   Seeded with LabDiet 5010 only (Fish Meal 4th, Porcine Animal Fat 10th).
6. The same question is raised for unusual conjugates in **stomach contents** (e.g. scan 5499).

### Rule change: m/z 209.1325 — the A/B/C five-double-bond ion

**Source.** Expert interview, Oct 5 2026, reviewing the v3 report on a white-faced whistling
duck spectrum (precursor 529.2946, `[M+NH4]+` of C26H41NO7S → 512.2648 after NH3 loss),
annotated by the expert as a C24 monohydroxy-diketo taurine.

**What the v3 report did.** It called 209.1322 the largest dust ion and repeated the notebook
p.21 readings ("dominant in Δ1,8 bile acids", "marker for 2 OH groups in ring A", "higher in
12α vs 12β"), then said none was validated for keto bile acids. It drew no structural conclusion.

**Expert reasoning.** C16H17+ (calc. 209.1325; verified) is rings A/B/C with their two methyls
and five conjugated C=C — almost an aromatic three-ring system, hence its size. 211.1481
(C16H19+) is the four-C=C counterpart. For a monohydroxy-diketo bile acid, a prominent 209 means
the OH and both ketones are in rings A/B/C. Otherwise it means two extra ring C=C in A/B/C
(e.g. Δ1,8), which is rarer (~10% vs ~90% oxygen substituents). Its absence rules nothing out.

**New rule.** `hydroxylation_position_rules.md` §D row rewritten and new §D.1 (meaning, the
three-case table with tiers, how to report it, retired claims, duck worked example); §E points
to it; `SKILL.md` Step 5 requires the structural reasoning in the evidence row. The
"2 OH in ring A" and "12α vs 12β" claims are removed; `[Notebook p.21]` is kept only for the
Δ1,8 observation. The published [Mohanty2026-AC] trihydroxy ratios using 209.132 are unchanged.

### Rule change: sulfur near-miss check

**Source.** Expert interview, Oct 5 2026. An unknown cargo fitted a plausible CHO formula
(C5H6O2) but stayed "annoyingly" off; a formula search allowing sulfur (SIRIUS) gave an exact
fit and a new structure. Cargo-retaining fragments were shifted by the same small amount.

**Delta table (computed, monoisotopic; Δ = S side − CHNO side).**

| Swap | Nominal | Δ (Da) | Δ ppm at m/z 100 / 300 / 500 |
|---|---|---|---|
| S + CH4 ↔ O3 (the expert's "sulfur = carbon, oxygen, four hydrogens") | 48 | +0.0186 | 186 / 62 / 37 |
| S ↔ O2 | 32 | −0.0178 | 178 / 59 / 36 |
| S + H2O ↔ C3N | 50 | −0.0204 | 204 / 68 / 41 |
| S ↔ H2NO | 32 | −0.0416 | 416 / 139 / 83 |
| S ↔ CH4O | 32 | −0.0541 | 541 / 180 / 108 |
| S ↔ N2H4 | 32 | −0.0654 | 654 / 218 / 131 |
| SO3 ↔ HPO3 (phosphate look-alike) | 80 | −0.0095 | 95 / 32 / 19 |

The spoken ~0.0194 is replaced by these computed values.

**New rule** (`stereochemistry_and_caveats.md` §2a): search C, H, N, O and S (and SO3) for
cargos, conjugates and unexplained losses; a plausible CHNO formula off by 0.016–0.021 Da
triggers a recompute with S; prefer the S formula when it fits (≤ 0.005 Da, within ±20 ppm);
if the precursor and cargo-retaining ions share the shift while core/dust ions fit, the sulfur
is in the cargo; never accept a CHNO cargo with an unexplained systematic error — downgrade it
and list the S alternative; state errors in Da and ppm. Added on request as a skill-side
corroboration (not from the expert): the ³⁴S A+2 peak at +1.9958 Da, ~4.5% per S, resolved from
¹³C₂ (+2.0067). Existing sulfate guidance (SO3 loss, 97/80 in negative mode) is unchanged and
cross-referenced.

### Refinements from report reviewers (Oct 12 2026)

**Source.** `[Report reviewers, Oct 12 2026]` — readers of the v3 reports.

**1. Dust region at lower collision energy.** Reports had treated HCD 35 (below the NCE ≈ 44–45
at which the dust rules were characterised) as a reason to discount the dust. New rule: always
evaluate the dust region, at every energy. At lower energy expect fewer and weaker ions and some
ratio shift, but still count and read them, report the hints, and state the energy next to every
dust-based call. Lower energy is a caveat, not a tier change; lower a tier only when the dust
evidence itself is thin. A sparse dust region at low energy is not evidence against a bile acid.
The pre-pass now adds this caveat when the collision energy is below 44.

**2. Ammonium adduct as a negative-charge consistency check.**
- Mobile phase not stated → do not ask; assume some ammonium is present (most
  acetonitrile-containing buffers carry some) and say it was assumed. Only a mobile phase known
  to lack ammonium makes an absent adduct uninformative.
- Present `[M+NH4]+` suggests a group that can carry a negative charge: free carboxylate,
  taurine SO3⁻ (or another sulfonate), sulfate, phosphate. Absent suggests a blocked carboxylate
  and no taurine/sulfate/phosphate.
- A trend, used as a consistency check against the annotation: adduct absent but a free COOH,
  sulfate or phosphate in the annotation → flag; adduct present but everything blocked → flag;
  taurine conjugate without an adduct → note only (Notebook p.24), no flag. Flags never change a
  tier.
- §5a candidate ranking keeps its strength: free-acid candidates are ruled out only when ammonium
  is confirmed; with ammonium assumed they are disfavoured.

### Files changed (all of v3.1; full test suite: 141 passed)
- `references/stereochemistry_and_caveats.md` — §4: dust always evaluated at lower collision
  energy (caveat, not a skip or tier change); §5 pitfall updated for the assumed mobile phase.
- `references/hydroxylation_position_rules.md` — collision-energy pointer at the top.
- `references/dust_region_rules.md` — §5 scope (sulfonate, sulfate, phosphate), mobile phase
  assumed when unstated, new item 5 consistency-check table; §5a table rows reworded
  (confirmed vs assumed ammonium; no longer asks).
- `references/conjugate_fragments.md` — §"Ammonium adducts": reviewers' refinement and taurine
  exception.
- `scripts/adduct_context.py` — "unknown" mobile phase reported as assumed present;
  new `ammonium_consistency()`.
- `scripts/annotate_spectrum.py` — low-collision-energy note; CLI help for
  `--mobile-phase-ammonium`.
- `scripts/tests/test_dust_gnps2.py` — 6 new tests (assumed mobile phase, consistency flags,
  taurine note, low collision energy).
- `references/citations.md`, `scripts/README.md`, `SKILL.md` (input handling, Step 3 collision
  energy, pre-pass reading notes, placement table, "When to ask").
- `references/hydroxylation_position_rules.md` — §D 209 row rewritten; new §D.1; §E item 3.
- `references/stereochemistry_and_caveats.md` — new §2a sulfur near-miss check with the delta
  table and the ³⁴S check.
- `references/conjugate_fragments.md` — CHNOS search for novel cargos; non-sulfate sulfur note in
  the sulfate section; sulfur does not change nitrogen parity.
- `scripts/dust_region.py` — `swap_deltas`, `sulfur_near_miss`, `systematic_offset`, `s34_check`.
- `scripts/tests/test_sulfur.py` — **new**, 10 tests.
- `scripts/README.md` — documents the sulfur helpers.
- `references/citations.md` — `[Expert interview, Oct 5 2026]`.
- `SKILL.md` — Step 5 (209 reasoning), Step 3 (CHNOS + sulfur check), Step 7 (sulfur window,
  Da and ppm), reference-file table.
- `references/source_and_diet_context.md` — **new**: when to apply the diet check, diet as an
  optional input, verified-chow table, three-part Section 7, follow-ups, scan-3407 worked example.
- `references/nomenclature_glossary.md` — taxonomic priors point to the diet check.
- `references/citations.md` — new tags `[User feedback — Revision-2026-10-12 (diet)]` and
  `[LabDiet-5010]`.
- `SKILL.md` — reference-file table, input handling (optional diet), Section 7 description,
  placement table and "When to ask the user" (diet is noted, not asked for).
- `scripts/report_template/report_template.html` / `render_report.py` — Section 7 renders
  `species_context_rows` (Host prior / Expected producer / Plausible route, order enforced) and
  `species_context_followups`; the free-text `species_context_text` stays as the lead line.
- `scripts/report_template/example_context.json` (+ regenerated `example_rendered.html/.pdf`) —
  example Section 7 in the three-part form.
- `scripts/tests/test_report.py` — 3 new tests for Section 7.
- `scripts/report_template/report_template.html` — cargo-evidence table markup and styles;
  Section 9 note mentions A chips.
- `scripts/report_template/render_report.py` — validates `cargo_evidence_groups` (required
  fields, allowed statuses, no `ruled_out`, unique ids, cited C/X ids exist), colors the A chips
  from the palette, and lets tree nodes cite A ids.
- `scripts/report_template/example_context.json` (+ regenerated `example_rendered.html/.pdf`) —
  the scan-2588 taurine example now has a two-group cargo table and its Section 3 row points to it.
- `scripts/tests/test_report.py` — 6 new tests for the cargo table.
- `references/dust_region_rules.md` — §5 restates the general rule; new **§5a** "Using the
  ammonium result to rank candidate structures" (procedure, tier table, scan-5499 worked
  example, now pointing to the cargo-evidence table); §5 outcome and supersession wording updated. — §5 restates the general rule; new **§5a** "Using the
  ammonium result to rank candidate structures" (procedure, tier table, scan-5499 worked
  example); §5 outcome and supersession wording updated.
- `references/conjugate_fragments.md` — §"Ammonium adducts": adds the 2026-10-12 general rule
  and the instruction to rank candidates rather than only report absence.
- `references/citations.md` — new source tag `[Specialist heuristic — Revision-2026-10-12]`.
- `SKILL.md` — Step 3 applies the ammonium ranking to unresolved cargo candidates and records
  them in the cargo-evidence table; Output-format Sections 3, 4 and 6 describe the new table;
  pre-pass reading notes, placement table and "When to ask the user" updated; reference-file
  table points Step 3 to §5a.
- `scripts/adduct_context.py` — new `free_acid_candidates` field
  (`ruled_out` / `disfavoured` / `favoured` / `not_affected`) and inference text naming the
  free carboxylic acid and the ranking.
- `scripts/annotate_spectrum.py` — Markdown pre-pass output prints `free_acid_candidates`.
- `scripts/README.md` — documents the new field.
- `SKILL.md` frontmatter — `description` is now quoted; unquoted, its `: ` made the YAML invalid and the skill failed packaging validation.
- `scripts/tests/test_dust_gnps2.py` — 4 new tests for the ranking states.

## v3 — baseline

State of `master` at commit `1dd37bd` (dust-region test, ammonium-adduct inference
`[Specialist heuristic — Revision-2026-09-21]`, GNPS2 context, RT-order corroboration, PDF
report template).
