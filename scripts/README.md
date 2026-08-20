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
pip install massql pyteomics pyyaml numpy pandas
```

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
assign a charge, or when several adducts remain equally consistent. Without an
mzML there is no MS1, so this step reports "not determined" and the skill's
documented `[M+H]+` assumption applies instead — stated as an assumption.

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

## Scope

**Covered** (deterministic): bile-acid core check, hydroxylation count, core
carbon class, hydroxylation/ketone position to the extent the published rules
reach, ion form, co-elution context.

**Not covered** — these remain literature reasoning in `SKILL.md`: conjugate /
cargo identification (taurine, glycine, sulfate, …), stereochemistry beyond the
ratio rules already in the catalog, and the final structural description. The
upstream Streamlit app has no conjugate logic either.

Terminal bins containing `|` (e.g. `Di-3,12b-OH|Di-7,12b-OH`) are **ambiguity
bins**, not compounds: the evidence narrows to that set and does not
discriminate within it. The reports say so explicitly.

## Tests

```bash
python3 tests/test_all.py     # or: pytest tests/
```

26 tests: catalog integrity, one pass/fail pair per query directive at its
boundary, tree classification, I/O round-trips, MS1 ion form, and the
engine-agreement check.

**Caveat:** no real bile-acid data ships with this repo, so the tests use
synthetic spectra and a synthetic mzML. They validate the query semantics, the
plumbing, and scan-number mapping — they do **not** validate that the rules
themselves make the right biological call. Validation against a real acquisition
with known standards is still outstanding.
