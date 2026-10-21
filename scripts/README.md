# Bile-acid MassQL annotation scripts

Deterministic execution of the bile-acid MassQL rule sets against a spectrum, so
the same input always produces the same putative isomer call.

Logic ported from [`wilhan-nunes/streamlit-Multi-Step-MassQL`](https://github.com/wilhan-nunes/streamlit-Multi-Step-MassQL)
(the stage1 → stage2 → isomer workflow, `bile_acid_tree.yaml`, and the
longest-satisfied-path classifier). Added here: mzML + scan-number input, MS1
ion-form assignment, co-eluting MS2 context, and a transparent evaluator that
reports the evidence behind every match.

## Install

```bash
bash setup_env.sh      # checks pyteomics massql pyyaml numpy pandas jinja2 matplotlib rdkit; installs only what is missing
```

Python 3.9: the newest `pyteomics` releases use 3.10+ syntax and fail on import; `pip install pyteomics==4.7.5` works (this is how the tests were run). The GNPS2 and dust modules need only the standard library and numpy.

## Rule sources

The skill owns its rules — all three files live inside it, and there is no other
copy anywhere:

| Source | Loaded by | Contents |
|---|---|---|
| `scripts/rules/massql_queries.yaml` | `query_catalog.load_isomer_queries()` | 25 stage1 / stage2 / isomer-discriminating queries (C24 mono/di/trihydroxy) |
| `scripts/rules/BA track sheet - PostMN MassQL table.tsv` | `query_catalog.load_core_screen_queries()` | 25 core-class screening queries (C23/C24/C27/aceto/C24-alkylamine/C28-alcohol) |
| `scripts/bile_acid_tree.yaml` | `query_catalog.load_tree()` | the classification hierarchy |

Paths resolve relative to the scripts directory, so the CLIs run from any
working directory and behave identically whether the skill sits in this
repository or is unpacked somewhere else. Editing the YAML or the TSV changes
the behaviour — no code change needed.

## Bundling

```bash
./scripts/bundle_skill.sh [output.zip]
```

Runs the tests and refuses to build if they fail, so a bundle can never ship a
broken evaluator. Excludes `.git`, `__pycache__` and previous bundles. The
result is self-contained: unpack it anywhere and the CLIs work.

## Fast path (v4)

One mzML read per scan, then everything works from the cache:

| Script | Reads | Writes |
|---|---|---|
| `setup_env.sh` | — | missing packages only; reports the PDF engine (used only with `--pdf`) |
| `extract_context.py --mzml F --scan N --out-dir OUT [--started-at UTC]` (or `--mgf F --scan N`, or `--peaks P [--precursor X] [--polarity …] [--scan LABEL]`) | the mzML (index lookup + one sequential pass), or the MGF / peak list; an input without MS1 gets the same cache with the MS1, XICs and run facts marked unavailable | `OUT/context_N.json` + `.npz`: target MS2, nearest MS1(s), ±10 s MS2, whole-run ±5 ppm XICs for [M+H]+/[M+NH4]+/[M+Na]+/[M+K]+/[M+H−H2O]+ with picked peaks, run length, instrument, isolation window, filter string, same-precursor MS2 |
| `annotate_spectrum.py --context OUT/context_N.json --json-out … --md-out …` | cache | pre-pass JSON + Markdown in one run (identical to the `--mzml` result), including the Step 0 screen (`core_loss_screen`) |
| `formula_table.py --context …` | cache | `formula_table.tsv/.json`: C/H/N≤3/O/S≤2 (+ Na/K ≤ 1 when the precursor carries the metal) formula per peak, either polarity (calc m/z, ppm, RDBE, parity, N/S, metal, runner-up within 5 ppm), sulfur near-miss, shared offset, ³⁴S, ¹³C and no-formula flags |
| `core_loss_screen.py --context …` (or `--mgf F --scan N`, `--peaks … --precursor …`) | cache or peak list | Step 0 on its own: ranked ion forms (incl. Na/K, dimers, negative mode), core neutral-loss ladder with residual-ion formulas, cargo anions, small losses named from `references/nash_dunn_2024_mass_differences.tsv` |
| `build_mass_diff_table.py --xlsx … --out …` | the [NashDunn2024] SI workbook | rebuilds `references/nash_dunn_2024_mass_differences.tsv` |
| `adduct_context.py --context … --summary` | cache | ammonium state + Section 4 row + Section 8 XIC rows (stdout) |
| `plot_spectrum.py --context … --evidence prepass.json\|ctx.json [--zoom LO HI]` | cache | `spectrum_N.png` (two stacked panels) + `.json` sidecar with labels and caption |
| `prefill_context.py --prepass … --formula … --context … --out ctx.json` | the three above | report context with every mechanical field filled, `TODO:` elsewhere, `_next_ids`, `_agent_notes` |
| `specialist_quotes.py --context ctx.json` | context | lists the specialist quote + tags each Section 4 row gets (prefill and the renderer attach them) |
| `report_template/render_report.py --context ctx.json --out stem [--pdf]` | context | HTML (PDF with `--pdf`); attaches specialist quotes; refuses any `TODO:`; prints overflow warnings (with `--pdf`) |

`spectrum_io.IndexedMzml` gives random access through pyteomics' byte-offset index;
`annotate_spectrum.py --mzml` uses it too, so even without the cache only the target scan, the
nearest MS1 and the MS2 scans inside the co-elution window are parsed.

## CLIs

### Single spectrum

```bash
# mzML + scan: the only mode that can determine the ion form
python annotate_spectrum.py --mzml run.mzML --scan 1234 --markdown

# GNPS/FBMN consensus spectra
python annotate_spectrum.py --mgf specs_ms.mgf --scan 12

# bare peak list (TSV, CSV, or whitespace; PEPMASS=/precursor: lines honoured)
python annotate_spectrum.py --peaks spectrum.tsv --precursor 409.2949

# cross-check the pure evaluator against the real massql engine
python annotate_spectrum.py --mzml run.mzML --scan 1234 --engine both
```

`--json out.json` writes the full report. Exit code `3` means the two engines
disagreed — treat those calls as unverified.

### GNPS2 context (optional)

```bash
python annotate_spectrum.py --mgf feature.mgf --scan 122 \
    --quant aligned_features.csv --library-hits libraryhits.tsv --graphml network.graphml \
    --mobile-phase-ammonium unknown --markdown
```

| Flag | Input | Notes |
|---|---|---|
| `--quant` | MZmine/IIMN feature table (`row ID`, `row m/z`, `row retention time`, `… Peak area`) or the aligned-features CSV | RT is in **minutes**. Optional columns used when present: `best ion`/`adduct`, `neutral M mass`/`parent_mass`, `correlation group ID`, `is_isf`, `isf_parent_id` |
| `--library-hits` | GNPS2 library-search TSV/CSV (`query_scan`, `NAME`, `cosine`, `matched_peaks`, `ADDUCT`, …) or the older `#Scan#`/`Compound_Name`/`MQScore` layout | a hypothesis, never the annotation |
| `--graphml` | GNPS2, classic GNPS or Cytoscape-re-exported network | streamed (a real 72 MB file loads in <1 s); with a known feature only its component's edges are kept. Attribute names are read by alias (`mass_difference`/`DeltaMZ`/`deltamz`, `cosine_score`/`EdgeScore`/`score`, `Compound_Name`/`library_compound_name`, `Smiles`/`library_SMILES`, …) and recorded in `fields_used`; a feature id kept in `name`/`shared name` (Cytoscape SUID node ids) is found too |
| `--feature-id` | the spectrum's feature/row ID | otherwise matched on MGF scan number (verified against the precursor m/z), then precursor m/z + RT; ambiguity is reported, not resolved |
| `--mobile-phase-ammonium yes\|no\|unknown` | whether the mobile phase supplies ammonium: `yes` confirmed; `unknown` (default) = not stated, **assumed present** and reported as assumed; `no` = known to lack it | an absent adduct is uninformative only with `no`; free-acid candidates are `ruled_out` with `yes`, only `disfavoured` with `unknown` |
| `--dust-min-ions`, `--dust-min-intensity` | dust-test parameters | defaults 7 and 0.01 (fraction of base peak) — working defaults, see `references/citations.md` |

Join key (checked on one real GNPS2 job): graphml node id = quant `row ID` = library-hit `query_scan`. Adduct labels are normalised (`[M+NH3+H]1+` → `[M+NH4]+`).

### Network analogs (graphml only) and delta lookup

With `--graphml`, the pre-pass adds `gnps2.network.analogs` to `prepass.json` and a "Network
analogs" section to `prepass.md` (`network_analogs.py`). It lists every node of the query's
component with:
- the shortest path, and the cosine (direct edge, or the path minimum);
- **Δ = query m/z − node m/z** from the graphml node values, with each hop named separately;
- the candidates from the delta tables, the candidate query formula (library SMILES + Δ formula,
  when RDKit is present), and an ion-form flag.

Stored edge deltas are a check only. Their sign is not consistent between exports (40 of 84 edges
had the opposite sign on one real Cytoscape file), so the counts of disagreeing and flipped edges
are reported.

```bash
python3 network_analogs.py --graphml network.graphml --feature-id 1234 --markdown   # standalone
python3 delta_lookup.py 79.957 -14.016                                              # name deltas (Da)
python3 delta_lookup.py --hypothesis sulfation --prepass OUT/prepass.json           # vs the analogs
```

`delta_lookup.py` searches four sources in this order:
1. `references/bile_acid_deltas.tsv` (the skill's own bile-acid shifts);
2. `[NashDunn2024]`;
3. `[Bittremieux2023]` observed suspect deltas (`references/suspect_library_deltas/delta_masses.tsv`);
4. `[Bittremieux2023]` curated modifications.

A negative Δ matches the addition tables as `reverse`. `--hypothesis` reads only the analog table
and says so explicitly when nothing matches. Rebuild the suspect tables with
`build_suspect_delta_tables.py MOESM4.csv MOESM5.csv MOESM6.csv ../references/suspect_library_deltas`.

`prefill_context.py` copies the table into `network_analogs` (Section 11; rows `N1…`, numbers
locked; `reading` is the one `TODO:`). `render_report.py` (`network_check.py`) refuses the report
when:
- the block is missing;
- an `N` id does not exist;
- an `N` row no longer matches the graphml, which is read again (`--graphml` if it moved);
- network prose carries a number that was not extracted.

Without a graphml the analog table and `--hypothesis` do not run, and Step 0 D is unchanged; `delta_lookup.py <mass>` works on any input (Step 3 uses it to name a cargo mass).

### Batch screen

```bash
python batch_screen.py --mzml run.mzML --out results.tsv
python batch_screen.py --mzml run.mzML --rt-min 300 --rt-max 900 --json-dir reports/
```

Two passes: the core-class queries run through the **real massql engine** as a
broad "is this a bile acid at all" filter, then only the survivors get the full
isomer catalog, tree classification and ion-form assignment. One TSV row per
surviving scan.

## What the ion-form step actually does

With an mzML it takes the MS1 scan acquired immediately before the MS2, collects
the isotope envelope around the precursor, reads the charge off the isotope
spacing (`1.00335 / z`), and then scores candidate adducts by whether *other*
adducts of the same neutral mass are present in that same MS1 scan — seeing
`[M+H]+` and `[M+Na]+` 21.98 Da apart is real evidence; a lone ion is not.

It returns `unresolved` rather than a guess when the envelope is too sparse to
assign a charge, or when several adducts remain equally consistent. The table now
includes `[2M+H]+`, `[2M+Na]+`, `[2M-H]-` and `[2M-2H+Na]-`; a dimer reading scores
only when its monomer ion is also in the MS1 (its carrier partners alone mirror the
monomer's exactly).

When the MS1 does not settle the form (or there is no MS1), the Step 0 screen
(`core_loss_screen.rank_ion_forms`) ranks the forms by whether the neutral mass fits a
bile acid or conjugate within 8 ppm, by companion ions in the MS2 (Na⁺, K⁺, NH3 loss,
monomer ion) and by MS1 support. `extract_context.py` uses its choice when it is the
single fitting form, or clearly ahead of the others; otherwise `[M+H]+` (`[M-H]-`) is the
fallback, and `xic_basis.source` says it was assumed. Every Step 0 call is `tentative` at most.

## Query semantics

The pure-Python evaluator in `msql_eval.py` reproduces `massql`'s semantics
faithfully, including its quirks, so that it can report per-ion evidence the
engine does not expose:

- m/z windows are **exclusive**: `target - tol < peak < target + tol`
- tolerance: `TOLERANCEPPM` → `ppm × target / 1e6`, else `TOLERANCEMZ` (Da), else 0.1 Da
- `INTENSITYPERCENT=n` → peak intensity ≥ `n%` of the **base peak**
- several peaks inside one window have their intensities **summed** before any test
- `INTENSITYMATCHREFERENCE` binds that summed intensity to a variable; a later
  `INTENSITYMATCH=Y*k:INTENSITYMATCHPERCENT=p` requires the summed intensity to
  fall **strictly inside** `Y·k × (1 ∓ p/100)`
- reference conditions are evaluated first, whatever order they appear in
- if the reference ion was never found, every dependent condition fails
- `MS2PREC=X` binds `X` to the spectrum's precursor m/z; `MS2PROD=X-Δ` resolves against it

Anything outside that set raises `UnsupportedQueryError`. It never silently
ignores a clause — a dropped condition would turn into a confident wrong call.

`massql` remains the authority: `tests/test_all.py::test_engine_agreement`
asserts both engines agree on every query in both catalogs.

## Bile-acid consistency, dust region and ammonium adduct

Runs before any count/class/isomer call (rules: `references/dust_region_rules.md`):

| Module | Does |
|---|---|
| `dust_region.py` | assigns C/H/N/O/S formulas to peaks in m/z 100–250 (¹³C peaks set aside first; odd-mass C/H/O ions = ring-derived; even-mass N/S ions = cargo-like; no-formula peaks = outliers); classifies the precursor free/conjugated by mass arithmetic against the cargo rows of `references/bile_acid_deltas.tsv` (a `core_hint` from the core pair / Step 0 ladder allows `conjugated_unlisted` with `residual_candidates` for a cargo not in it; C/H/O cargos are flagged `isobaric_with_free_acid`); applies the leak-vs-cargo outlier policy; **sulfur near-miss helpers** (`swap_deltas`, `sulfur_near_miss`, `systematic_offset`, `s34_check` — `stereochemistry_and_caveats.md` §2a) |
| `adduct_context.py` | ammonium adduct among co-eluting ions: present / absent / ambiguous / not_assessable / not_applicable (negative mode), with mobile-phase caveat, plus `free_acid_candidates` (ruled_out / disfavoured / favoured / not_affected) for ranking candidate structures, `dust_region_rules.md` §5a; `ammonium_consistency()` compares the result with the annotation's acidic groups (flag / note for taurine / consistent), §5 item 5 |
| `verdict.py` | the pair × dust decision matrix (`decide_verdict`) and the negative-mode / not-assessable gates |
| `gnps2_io.py`, `gnps2_context.py` | parse the quant table, library hits, graphml; tie the spectrum to a feature; reconcile library hits against the verdict |

The formula check is necessary, not sufficient: about 0.5–1% of random peaks in 100–250 fit a ring formula by chance at 10 ppm (asserted in the tests), and a bile alcohol or other steroid also passes. So a dust-only call is capped at `tentative`. Isotope peaks and free-vs-conjugated coincidences are documented in the reference file §2, §4 and §7.

## RT-order corroboration (optional, run separately from the pre-pass)

`rt_order_context.py` is **not** part of `annotate_spectrum.py`'s automatic pipeline — run it by hand once Steps 1–5 have already produced a candidate identity, if the query spectrum's FILENAME matches a run in the bundled Orbitrap library:

```bash
python3 rt_order_context.py --filename BAXplate23_A8.mzML --rt 6.14
```

Looks up `../references/rt_order_reference.json` (a per-FILENAME, RT-sorted list of already-identified bile acids, distilled from `../assets/orbitrap-library/Bile_Acid_Orbitrap_Reference_Library_BileAcidsOnly.mgf`) and reports whether the query RT is bracketed by two known compounds in that same run, is near/at an existing entry's RT (check this isn't the same feature before using it as bracketing), or falls outside the run's known range. See `references/stereochemistry_and_caveats.md` §1b for how to weigh the result — corroboration only, never a standalone call, and never across different FILENAMEs.

## Scope

**Covered** (deterministic): bile-acid consistency (pair + dust), hydroxylation count, core
carbon class, hydroxylation/ketone position to the extent the published rules
reach, ion form, ammonium adduct, co-elution context, GNPS2 context.

**Not covered** — these remain literature reasoning in `SKILL.md`: conjugate /
cargo identification (taurine, glycine, sulfate, …), stereochemistry beyond the
ratio rules already in the catalog, and the final structural description. The
upstream Streamlit app has no conjugate logic either.

Terminal bins containing `|` (e.g. `Di-3,12b-OH|Di-7,12b-OH`) are **ambiguity
bins**, not compounds: the evidence narrows to that set and does not
discriminate within it. The reports say so explicitly.

## Tests

```bash
python3 tests/test_all.py         # or: pytest tests/
python3 tests/test_dust_gnps2.py  # dust, ammonium, GNPS2 inputs, reconciliation
python3 tests/test_fast_path.py   # v4 fast path end to end on a synthetic mzML (indexed reads, prefill, figure, report)
python3 tests/test_step0.py       # Step 0 screen, Na/K/dimer ion forms, metal-bearing fragment formulas, verdict rows
python3 tests/test_any_input.py   # MGF, unlabelled peak list and pasted text each reach the report through the fast path
python3 tests/test_pair_floor.py   # the adapted 1 % C24 core-pair floor and the relaxed-gate cap
python3 tests/test_mass_diff_table.py  # the bundled [NashDunn2024] table
python3 tests/test_delta_lookup.py     # delta tables, four-source lookup, reverse/mirror, --hypothesis
python3 tests/test_network_analogs.py  # graphml aliases, signed deltas, component paths, analog table, render-time checks
```

`test_all.py` (26 tests): catalog integrity, one pass/fail pair per query directive at its
boundary, tree classification, I/O round-trips, MS1 ion form, and the
engine-agreement check. `test_dust_gnps2.py` (68 tests): dust window/count/floor boundaries, parity,
isotope peaks, outlier policy, precursor classification, every ammonium state, parser errors, feature
joining, library reconciliation, negative-mode gating, and the CLI. Four of them
(`test_verdict_matrix_*`) are the acceptance spec for `verdict.decide_verdict` and fail until it is
implemented.

**Caveat:** no real bile-acid data ships with this repo, so the tests use
synthetic spectra, a synthetic mzML and small hand-built GNPS2 files in the real column layouts. (The dust/GNPS2 code was also smoke-run by hand on three real spectra from a GNPS2 job — cholic acid `[M+NH4]+`, glycocholic acid, a 12-keto dihydroxy acid — see `references/dust_region_rules.md` §7; that is a check, not validation.) They validate the query semantics, the
plumbing, and scan-number mapping — they do **not** validate that the rules
themselves make the right biological call. Validation against a real acquisition
with known standards is still outstanding.

## Reports (HTML by default, PDF on request)

Every annotation report is rendered from `report_template/report_template.html`:

```bash
python3 report_template/render_report.py --context <ctx.json> --out <report-stem>
```

writes `<report-stem>.html`, the deliverable. Add `--pdf` only when a PDF is asked for: it also
writes `<report-stem>.pdf`, rendered from a fully expanded copy of the HTML, and adds a "Download
this report as PDF" link to the HTML.
`report_template/example_context.json` is a complete worked context; its rendered
outputs (`example_rendered.pdf` / `.html`) are checked in for reference.

- **PDF engine** (`--pdf` only): headless Chrome/Chromium/Edge (found via `$BILE_ACID_CHROME`, `PATH`,
  the macOS app bundles, or a Playwright Chromium under `/opt/pw-browsers`,
  `$PLAYWRIGHT_BROWSERS_PATH` or `~/.cache/ms-playwright`), else WeasyPrint. With neither, the command exits 2, keeps the
  HTML, and says no PDF was produced. `--html-only` is still accepted and does nothing.
- **Colors** come from `report_template/spectrum_palette.json` (role -> hex). The annotated
  spectrum, the `Ref` chips in the Section 4 evidence tables, and the Section 9 decision-tree
  nodes all use it, so they cannot drift apart. Contexts name roles, never hex codes.
- **Traceability checks** (exit 1 before anything is written): every evidence row has a unique
  `id` and a known `role`; every decision-tree node has a `role`; every id a node cites exists
  in the confirmatory or exclusionary table; the verdict `tier` is one of confirmed / probable /
  tentative / unresolved. `tree_evidence_warnings()` in `render_report.py` is the hook for softer,
  judgement-based checks (printed as warnings, never blocking).
- **Run time**: printed under the title and in the footer — from `annotation_started_at` (set by
  `extract_context.py --started-at`, copied by prefill) to the moment of rendering; "not recorded"
  when the context has no start time.
- **TODO gate**: any string containing `TODO:` (outside `_`-prefixed keys) stops the render with the
  list of fields still to fill.
- **Sections**: each is a collapsible `<details>`; 1, 2, 3, 9 and 10 open by default, 4–8 and 11
  closed. Section 8 is chromatography only; Section 11 (network analogs) exists only with a
  graphml. Browser printing and the PDF expand every section.
- **Evidence-id links**: each C/X/A/N row carries an `ev-<id>` anchor; tree and cargo chips and
  `[#C3]`-style citations in prose link to it (an unknown `[#…]` id is a `ContextError`). Clicking
  opens the row's section, scrolls to and flashes the row, and adds a ↩ that returns to the chip
  that was clicked (hidden in print).
- **Overflow check** (with `--pdf`): after the PDF, the HTML is laid out at the PDF's content
  width (print CSS applied) in headless Chrome and every table/figure wider than the page is printed
  (`--no-overflow-check` to skip). Multi-ion rows pass lists for `mz`/`pct_base`/`assignment`/
  `calc`/`ppm`; the template stacks them in one cell.
- Tests: `python3 tests/test_report.py` (needs only jinja2).

## Section 10: proposed final structures (optional)

`final_structures.py --context OUT/ctx.json [--cache OUT/context_<N>.json] [--no-pubchem]` draws
each entry of the context's `final_structures` with RDKit (ABCD core pinned to the standard
bile-acid orientation) and standardizes its name with the vendored `metabolite_annotation_cleanup/`
(cleaning cascade, PubChem lookup by structure, display chain). It runs after the reasoning and
before `render_report.py`, feeds nothing back into any earlier step, and never changes a tier.
The vendored folder is a byte-for-byte copy of the cleanup skill's Python code: do not edit it
here; replace it from a new release of that skill and rerun its tests
(`metabolite_annotation_cleanup/test_*.py`).
