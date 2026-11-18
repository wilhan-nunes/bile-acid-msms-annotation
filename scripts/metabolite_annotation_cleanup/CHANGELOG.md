# Changelog

Label changes alter already-generated figures and tables. Each entry says which
labels moved and how they were checked.

## 2026-10-15b

No label changes: the cleaning cascade, the field parser and their fixtures are
byte-identical to 2026-10-15a.

Input, so no instructions are needed:

- **A hits table is kept whole.** `pubchem_enrich.py --file` on a CSV, TSV,
  XLSX (openpyxl, `--sheet`), or a .txt whose first line is a tab-separated
  header with a compound-name column, keeps every original column and the row
  order and appends the new columns; output defaults to `<file>_cleaned.csv`.
  Before, `--file` on a table returned only the results for the name column,
  while SKILL.md said the table was kept.
- **Columns found automatically.** The name column is guessed (an empty
  candidate is passed over for one with names; no candidate → first column with
  a WARNING). InChIKey and SMILES columns are found and used as lookup keys
  (`--inchikey-column` / `--smiles-column auto|<column>|none`; R
  `enrich_column(inchikey_col, smiles_col)`). GNPS `InChIKey-Planar` and
  `INCHI` are not keys. Cells such as "N/A", blanks, planar half-keys and text
  with spaces count as missing.
- New columns whose names the table already has, in any letter case, get a
  `pc_` prefix (GNPS: `pc_adduct`, `pc_smiles`, `pc_inchikey`,
  `pc_molecular_formula`).
- A table whose name column is empty in every row stops with `NOTHING TO CLEAN`
  and writes nothing (R: a message).
- The command line prints the file, the columns and keys it chose, and a summary
  after the run.

Lookup:

- **CID 0 is a miss.** PubChem answers a SMILES it does not know with a record
  of CID 0 and empty fields; it was reported as a SMILES match (12 of 153 rows
  in a GNPS test subset). HTTP 400 (unparseable SMILES) is cached as a miss,
  like 404.
- **A failed request is not "no record".** No network, a blocked domain or a
  timeout now leaves the row `match_via = pending` with the reason in `note`,
  instead of `none` / "no PubChem record found". After three failures in a row
  the run stops asking. The run ends with `PUBCHEM NOT REACHABLE` or
  `LOOKUP NOT FINISHED` instead of `lookup complete`. R reads only the status
  from `url()` messages; the old check matched 400/404 anywhere, URL included.
- **`parent_only`:** a Candidate matched through the library's own InChIKey or
  SMILES is no longer flagged (that structure is the library's proposal for the
  candidate); conjugates and Candidates found by name still are.
- The cache is saved every 25 lookups. `--max-minutes N` (Python) stops new
  requests after N minutes and writes the full output; rerunning continues.

SKILL.md: decides from the input (names in the message → `names.txt` → script;
attached file → script on the file), what to do with each printout, and what to
tell the user when PubChem cannot be reached. Description updated in both
packages.

Docs corrected: the kynurenine example said the name search lost the
stereochemistry and that L-kynurenine is CID 846. Rechecked against PubChem:
CID 161166 is L-kynurenine (InChIKey `…-QMMMGPOBSA-N`) under the title
"Kynurenine"; CID 846 is the DL record. The carnitine example stands (CID 288
is DL-carnitine; L-carnitine is CID 10917).

Tests: `table_fixture.tsv` (9 real rows of a GNPS library-hits export) with
`test_table_mode.py` / `.R`: key cleaning, column choice, header, row order and
values, command-line output, .txt list vs .txt table, an empty name column, and
PubChem unreachable.

Checked: all six suites pass. Live on 153 rows of a GNPS library-hits export
(46 columns → 68): R and Python identical in every cell. The full export (4,871
rows) and a 995-row GNPS file with no compound names behave as described.

## 2026-10-15a

Labels (`modified_annotation`):

- **Trailing adducts are removed from the label** and kept in the `adduct`
  column: `Trp-CDCA M-H2O+H` → `Trp-CDCA`, `3-hydroxylauroyl alanine [M+H]+` →
  `3-hydroxylauroyl alanine`. Known spellings only. This closes the old
  "bare `[M+H]+` survives" gap.
- **Negative delta masses keep their sign.** `delta mass -36.0211` used to become
  `(Δm = 36.0211 Da)`, which reads as a gain; it is now `(Δm = -36.0211 Da)`.
- **Putative explanation used as the label only for whole-compound shorthand**
  (`CAR C7:1`). Moiety-only explanations (`tyrosine` on a candidate bile acid)
  keep the Candidate label and go to the new `putative_explanation` column.

Fields (`annotation_fields`, `pubchem_enrich` output):

- New columns: `putative_explanation`, `matched_spectrum_id`, `match_name`
  (from `spectral library match to CCMSLIB…, <name>`; the name is cleaned).
- Removed: `formula_agreement` (the skill reports what the library says; it
  does not compare tools), and the `strip_adduct` argument of `parse_fields`
  (the label now drops adducts itself).
- Adduct parsing: `M-2(H2O)+H` recognised; `M-2H2O+H`, `M-3H2O+H`, `M+H-H2O`,
  `M+H-2H2O`, `2M-2H+Na` canonicalised.

Tests: 115 label fixtures (14 new, 3 updated), new `fields_fixtures.tsv` with
`test_annotation_fields.R/.py` (16 cases, 144 checks).

Checked by replaying 29,459 real strings (2,902 MATCH library hits,
BILELIB19, GNPS-BILE-ACID-MODIFICATIONS): R and Python identical on every string
and every column. Against the 2026-09-02 build, labels changed only as intended:

| Set | Strings | Unchanged | Sign restored | Adduct removed | Explanation → Candidate |
|---|---|---|---|---|---|
| MATCH library hits | 2,902 | 2,867 | 30 | 5 | 0 |
| GNPS-BILE-ACID-MODIFICATIONS | 21,549 | 8,281 | 13,157 | 66 | 45 |
| BILELIB19 | 5,008 | 0 | 0 | 5,008 | 0 |

Packaged in two variants with identical scripts: a Claude Code version (script
paths through `${CLAUDE_SKILL_DIR}`) and an upload version for the Claude app
(relative paths, description within the 200-character upload limit).

## 2026-09-02

- Added `annotation_fields` (R + Python): `adduct`, `delta_mass`,
  `delta_formula`, `sirius_formula`, `buddy_formula`, `literature_formula`,
  `formula_agreement`, recovered from the raw string as separate columns.
- SKILL.md tells Claude to run the scripts rather than apply the rules by hand.

## 2026-08-27

- First release: the cleaning cascade (R + Python, 101 real fixtures, reproduces
  a 2,902-string project reference exactly), `resolve_display_label()`,
  `strip_feature_id()`, and optional cached PubChem enrichment.
