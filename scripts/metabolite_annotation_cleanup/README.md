---
name: metabolite-annotation-cleanup
description: "Cleans messy spectral-library compound names, pasted or in a GNPS library-hits file (CSV/TSV/XLSX), into short labels; splits adduct, delta mass and formulas into columns; PubChem lookup."
---

# Metabolite annotation cleanup

Spectral libraries do not store compound names. They store compound names with
the acquisition metadata still attached:

```
Spectral Match to L-Kynurenine from NIST14
MassbankEU:SM818403 Cotinine|1-methyl-5-pyridin-3-ylpyrrolidin-2-one
ferulic acid CollisionEnergy:205060
Trp-CDCA M-H2O+H
Conjugate of Piperic acid (delta mass: 71.037 Da; putative annotation: N/A; putative formula: C3H5NO)
"Candidate Tetrahydroxylated bile acid (delta mass -36.0211; sirius atomic difference: -4H, -2O)" M+H
```

Put those on a heatmap axis and the figure is unreadable. This skill turns them
into `L-Kynurenine`, `Cotinine`, `ferulic acid`, `Trp-CDCA`,
`Piperic acid_conjugated (Δm = 71.037 Da)` and
`Candidate Tetrahydroxylated bile acid (Δm = -36.0211 Da)`, and puts everything
the label leaves out (adduct, delta mass, predicted formulas, library match)
into columns of its own.

## Start here: let the input decide

The user should not have to name a column, a flag or an output file. Look at
what they gave you and take one of the two paths below. Script paths below are
relative to this skill's folder.

### Names in the message

One name or a pasted list, e.g. bile-acid library names or `Levoglucosan [M+Na]+`.

1. Save the names to `names.txt`, one per line, exactly as given. Keep quotes,
   brackets and adduct tails: they carry information the script splits out.
   (A file, not command-line arguments: library names are full of quotes,
   brackets and `|`, and shell quoting mangles them without any error.)
2. Run:

   ```bash
   python3 scripts/pubchem_enrich.py --file names.txt --out names_cleaned.csv
   ```

3. Read `names_cleaned.csv` back and answer with one row per name: cleaned
   label, adduct, delta mass, PubChem name and CID, `match_via`. Flag
   `parent_only` rows and name-search matches (see *Reading the PubChem
   columns*). Up to about 20 names, put that table in the reply; beyond that,
   give the counts. Hand over the CSV either way.

### An attached file

A GNPS library-search result (the merged library-hits TSV), an MZmine or MS-DIAL
export, any CSV, TSV or XLSX with a compound-name column, or a .txt list of
names.

1. Run on the file as it is, with no column name and no other flags:

   ```bash
   python3 scripts/pubchem_enrich.py --file <the file> --max-minutes 1.5
   ```

   The script works out what the file is. A CSV, TSV or XLSX is a table, and so
   is a .txt whose first line is a tab-separated header with a compound-name
   column (a GNPS export saved as .txt); any other .txt is a list, one name per
   line. For a table the script finds the compound-name column (`Compound_Name`, `compound_name`, `annotation`,
   `Metabolite name`, `LibraryID`, `NAME`, ...), uses an InChIKey column and a
   SMILES column as lookup keys when the table has them (GNPS does; its
   `InChIKey-Planar` and `INCHI` columns are not keys), keeps every original
   column and the row order, and adds the new columns on the right. It writes
   `<file name>_cleaned.csv` in the folder you ran it from; `--out` puts it
   elsewhere.

2. Read the printout before going further:
   - `names: column 'X' (guessed)`: check that X holds compound names. If the
     script printed a WARNING (no usual name column, first column used) or X is
     the wrong column, rerun with `--column <right column>`.
   - `NOTHING TO CLEAN`: the name column is empty in every row (a GNPS search
     against the user's own spectra looks like this). Say so and stop, unless
     another column clearly holds compound names; then rerun with `--column`.
   - `lookup keys: ...`: which structure columns were used, and how many rows
     had a usable value. "N/A", blanks and planar half-keys count as missing.
   - `already in the table, so prefixed pc_: ...`: new columns whose names the
     table already had (GNPS has its own `Adduct`, `Smiles`, `InChIKey` and
     `molecular_formula`), so the skill's versions are `pc_adduct`,
     `pc_smiles`, ... and nothing the library supplied is overwritten.
   - `LOOKUP NOT FINISHED`: run the same command again, from the same folder,
     until it prints `lookup complete`. Finished lookups are cached in
     `pubchem_cache.json` in that folder, so each run continues where the last
     one stopped, and every run writes the complete file. PubChem allows five
     requests a second, so about 1,500 distinct lookups (a typical GNPS hits
     file) take 15–20 minutes in total. `--max-minutes 1.5` keeps each run
     inside a shell time limit; if your shell tool takes a longer timeout, you
     can raise it to stay just under that.
   - `PUBCHEM NOT REACHABLE`: see *When PubChem cannot be reached*.

3. Report in a few lines: rows and columns in and out, the name column and keys
   used, labels changed, the `match_via` counts and the `parent_only` count.
   Hand over the file; do not paste a large table into the reply.

Put the output where the user can download it (in the Claude app, the outputs
folder) and share it.

### Either way: run the script, do not do this by hand

This skill is bundled code, not a set of rules for you to apply yourself.
Transcribing cleaned names into a reply fails in two ways that look like bugs in
the skill:

- **The output gets cut off.** A hand-written reply stops when the reply stops.
  The script writes every row, whether that is 12 names or 12,000.
- **Nothing is ever looked up.** The PubChem columns come from an HTTP call that
  only happens when the script runs.

**If you cannot execute code in this session, say so plainly** and offer the two
honest options: clean a short list by hand from `references/rule_catalog.md`,
clearly labelled as hand-applied with no PubChem data, or have the user run the
script themselves. Do not quietly hand-apply the rules and present the result as
if the skill ran.

### From R

```r
source("scripts/annotation_rules.R")
source("scripts/annotation_fields.R")
source("scripts/pubchem_enrich.R")

enrich_annotations(messy_names)                    # clean + look up
enrich_annotations(messy_names, inchikeys = keys)  # keys make the lookup exact
enrich_annotations(messy_names, lookup = FALSE)    # clean only, no network
enrich_column(hits)                                # a table: columns found as above
```

Read a GNPS export with `read.delim(file, check.names = FALSE, colClasses =
"character", na.strings = character(0), quote = "\"")` so column names, "N/A"
cells and GNPS's quoting come through unchanged.

## When PubChem cannot be reached

The lookup needs `pubchem.ncbi.nlm.nih.gov`. Code sandboxes often cannot reach
it: the Claude app's sandbox allows package registries (PyPI, npm, GitHub) by
default, not other sites. The script then stops asking after three failed
requests, finishes the cleaning, marks the unanswered rows `match_via = pending`
with the reason in `note`, and ends with `PUBCHEM NOT REACHABLE (reason)`
instead of `lookup complete`.

Tell the user exactly that: the cleaned labels and every column taken from the
names are complete; the PubChem columns are empty because the lookup could not
run here, not because PubChem has no record. Then give the two ways to fill
them: allow the domain for code execution (network access is set under Settings
→ Capabilities; on Team and Enterprise plans the organization owner can add
`pubchem.ncbi.nlm.nih.gov` as an allowed domain), or run the same command on a
computer with internet access. The cleaning is deterministic, so the labels come
out identical there.

## What comes back

From names: one row per name, starting with `input`, the raw string exactly as
given. From a table: every original column in its original order, then the new
columns; there is no `input` column, because the raw name stays in its own
column, and a new column whose name the table already uses (in any letter case)
gets a `pc_` prefix.

```
modified_annotation   cleaned label

adduct                trailing adduct, canonicalised   [M+H]+, [2M-H]-, [M+H-H2O]+
delta_mass            mass shift from the parent compound, Da (sign kept)
delta_formula         the library's own "putative formula" for that shift
sirius_formula        SIRIUS predicted delta formula, Hill notation
buddy_formula         BUDDY predicted delta formula, Hill notation
literature_formula    literature-derived delta formula, Hill notation
putative_explanation  the library's explanation of the shift   tyrosine, CAR C7:1
matched_spectrum_id   library spectrum it was matched to       CCMSLIB00006124685
match_name            that spectrum's compound name, cleaned   3a,7a-Dihydroxycholanoic acid

query                 what was actually sent to PubChem
match_via             inchikey | smiles | name | none | pending   <- read this one
pubchem_cid, pubchem_title, molecular_formula, monoisotopic_mass,
inchikey, smiles, synonyms
pubchem_n_records     >1 means the query matched several records
parent_only           TRUE when the record describes only the PARENT compound
note                  short human-readable status
```

The middle group is information the *library already supplied* and the cleaned
label leaves out. They belong in columns because a formula buried in a name
cannot be sorted, filtered, or joined on, and the name is long enough already.
Values are reported as the library wrote them: when SIRIUS and BUDDY give
different formulas, both are kept side by side. The skill cleans; it does not
reconcile.

Atom counts are Hill-normalised and keep their sign: `6C, 14H, -1O, 1Si` becomes
`C6H14O-1Si`. Dropping the minus would turn a dehydroxylation into a
hydroxylation. The same holds for the label: `delta mass -36.0211` becomes
`(Δm = -36.0211 Da)`, a loss of two waters, not a gain.

**The adduct leaves the label and keeps its own column.** `Trp-CDCA M-H2O+H`
becomes `Trp-CDCA` with `adduct = [M+H-H2O]+`; `3-hydroxylauroyl alanine [M+H]+`
becomes `3-hydroxylauroyl alanine`. A name describes the compound, an adduct
describes the ion. Only known adduct spellings are removed, so a name that
merely ends in something adduct-shaped is left alone. A monomer and its dimer
(`[M+H]+`, `[2M+H]+`) share a label; the `adduct` column keeps them apart.

**A putative explanation becomes the label only when it names the whole
compound.** `putative explanation: CAR C7:1` is lipid-style shorthand for the
full acylcarnitine, so the label is `CAR C7:1`. In the bile-acid libraries the
explanation names only the moiety behind the delta mass: a candidate
trihydroxylated bile acid with `putative explanation: tyrosine` is labelled
`Candidate Trihydroxylated bile acid (Δm = 163.0664 Da)`, and `tyrosine` goes to
`putative_explanation`. Labelling it `tyrosine` would drop the bile acid.

**A library match is split out, not deleted.** `spectral library match to
CCMSLIB00006124685, 3a,7a-Dihydroxycholanoic acid - 40.0 eV` gives
`matched_spectrum_id = CCMSLIB00006124685` and
`match_name = 3a,7a-Dihydroxycholanoic acid`. The label itself does not change.

## Reading the PubChem columns

`match_via` is the column that matters. Lookups are tried strongest evidence
first: InChIKey, then SMILES, then the cleaned name. A name route is **a text
search**: PubChem returns a plausible compound for an ambiguous or partial name,
and it can be the wrong molecule with a formula and exact mass that look
entirely convincing. A name search for `Candidate Carnitine` returns
*DL-Carnitine* (CID 288), not L-carnitine (CID 10917), and since a racemate
shares its enantiomer's formula and exact mass, nothing in the numbers gives it
away. Titles mislead the other way too: `L-Kynurenine` resolves to the
L-enantiomer (CID 161166) under the plain title *Kynurenine*. Judge
stereochemistry from the InChIKey, not the title. Structure keys turn the guess into
an exact match, which is why the script uses a table's InChIKey and SMILES
columns whenever they exist; from R or Python, pass `inchikeys=` / `smiles=`.

`parent_only = TRUE` is the other one to watch. For `Piperic acid_conjugated
(Δm = 71.037 Da)` PubChem resolves piperic acid, so the returned formula and
mass describe the *parent*, wrong by exactly the delta mass in the label. Every
conjugate is flagged, and so is a `Candidate` found by name, since the name
query drops the modification. A `Candidate` found through the library's own
InChIKey or SMILES is not flagged: that structure is the library's proposal for
the candidate itself, and its note says so. Use a parent record for a readable
name or a structure, never as the feature's mass.

`match_via = pending` means the row was not looked up yet: the `--max-minutes`
budget ran out first (rerun to continue) or PubChem did not answer (the note
says why). It never means PubChem has no record; that is `none`.

Details, endpoints, caching and rate limits: `references/pubchem_enrichment.md`.

## Don't rewrite the cleaning rules

The cascade in `scripts/` ships 115 curated fixtures spanning 20 distinct string
shapes, plus 16 field fixtures. It has been replayed over 2,902 unique library
strings from one project's annotation corpus and the 26,557 names of the two GNPS
bile-acid libraries (BILELIB19, GNPS-BILE-ACID-MODIFICATIONS), and R and Python
give identical output on every one of them. The cases that look like edge cases
(a conjugate whose parent name itself contains a MassBank prefix; an NCGC
accession with no compound name after it; a `putative explanation` that itself
contains a semicolon; an IUPAC library-match name full of parentheses and quotes)
are exactly the ones an ad-hoc regex gets wrong. Hand-rolling it produces labels
that look fine on the twenty rows someone eyeballs and are wrong on the other two
thousand.

```
scripts/annotation_rules.R          cleaning cascade, R (base R only)
scripts/annotation_rules.py         cleaning cascade, Python (stdlib only)
scripts/annotation_fields.R         adduct / delta / formula / explanation / match columns, R
scripts/annotation_fields.py        the same, Python
scripts/pubchem_enrich.R            cleaning + fields + PubChem, names or a table, R (base R only)
scripts/pubchem_enrich.py           the same, Python + command line (stdlib; openpyxl for .xlsx)
scripts/fixtures.tsv                115 real raw -> expected label pairs
scripts/fields_fixtures.tsv         16 real raw strings with every expected field
scripts/table_fixture.tsv           9 real rows of a GNPS library-hits export
scripts/test_annotation_rules.R     label regression test (Rscript)
scripts/test_annotation_rules.py    label regression test (python3)
scripts/test_annotation_fields.R    field regression test (Rscript)
scripts/test_annotation_fields.py   field regression test (python3)
scripts/test_table_mode.R           table and no-network test (Rscript)
scripts/test_table_mode.py          table, command-line and no-network test (python3)
```

Before trusting the cascade in a new project, run the tests once. They take a few
seconds, need no network, and confirm the fixtures still reproduce in that
environment:

```bash
Rscript scripts/test_annotation_rules.R
Rscript scripts/test_annotation_fields.R
Rscript scripts/test_table_mode.R
python3 scripts/test_annotation_rules.py
python3 scripts/test_annotation_fields.py
python3 scripts/test_table_mode.py
```

## What the cleaning does and does not do

Four properties downstream code is entitled to rely on. Preserve them in any
change.

**Deterministic.** Same input, same output. No RNG, no network, no time, no
locale dependence. This is what makes a figure regenerable a year later.

**Additive to the raw string, never destructive.** Keep the original
`compound_name` in its own column alongside the cleaned one. Without it you
cannot tell whether an odd label came from the library or from a rule, and you
cannot re-derive labels after a rule change.

**Falls back to the input, not to NA.** An unrecognised string is passed through
trimmed. A dropped label silently removes a feature from a heatmap and nobody
notices; an ugly label is visible and gets fixed. The only inputs that become
`NA` are empty strings and recognised junk (citation URLs and method notes
sitting in the compound-name field).

**Never changes identification confidence.** Every rule is string surgery on
text the library already supplied. Nothing resolves a formula, chooses between
isomers, or promotes an MSI level. A level-2 putative annotation is still level
2 after cleaning, however clean the label reads. Keep confidence in its own
column and report it separately — a tidy label is the single easiest way to make
a tentative annotation read as a confirmed identification, and that is a
reviewer's first target.

Related: the cascade keeps hedge words. `Candidate Glutamine-C8:1 (Δm = 96.0576 Da)`
stays `Candidate`; `Putative Lys-C9:1` stays `Putative`. If someone asks to drop
those words to tidy the axis, say what it costs — the figure then asserts an
identification the data does not support.

## Two outputs, not one

`modified_annotation` is the cleaned string. `display_name` is the one label you
actually print, chosen per row by walking a priority chain and taking the first
non-empty value:

```
pubchem_common_name > modified_annotation > annotation > feature
```

Each column fails differently: a curated common name is the most readable but is
missing for conjugates and `Candidate` features; `modified_annotation` always
exists for a library hit; `feature` is never readable but is always present and
keeps the row traceable. The chain ends at `feature` deliberately — a plotted
point with no label is a point nobody can look up.

One case needs care. For a conjugate, `modified_annotation` is
`<parent>_conjugated (Δm = X Da)` but PubChem resolves only the *parent*, so a
naive chain prints the parent compound and silently drops both the conjugation
and the mass shift. `resolve_display_label()` transplants the
`_conjugated (Δm = ...)` suffix onto whichever label wins. Leave
`conjugate_carry = TRUE` unless you want the parent on purpose.

## Joining annotations to a feature matrix

Feature IDs pick up an `X` prefix whenever a numeric column name goes through an
R data frame (`X1234`), while long tables keep the bare number. Join the two
without normalising and you get zero matches — which reads as "these datasets
don't overlap", not as a bug. Run `strip_feature_id()` on both sides first. It
only strips `X` when the rest is all digits, so `Xanthine` survives.

## Changing the rules

The rules are a cascade: most-specific first, first match wins, unmatched
strings fall through to the end. **Order is the logic.** Moving a broad rule
earlier quietly swallows strings that a narrower rule downstream was written to
handle, and since the fallback never errors you get wrong labels rather than a
crash.

When adding a rule:

1. Add the real raw string and the label you want to `scripts/fixtures.tsv`
   first (or the expected fields to `scripts/fields_fixtures.tsv`), and watch
   the test fail. A rule with no fixture cannot be safely modified by anyone
   later.
2. Place it by specificity. Ask what the string matches *today* — that tells you
   which rule you must sit in front of.
3. Change the R and Python files together. They are matched pairs; a silent
   divergence gives two different labels for one feature in two figures of the
   same paper, with no error anywhere.
4. Rerun all six test scripts. A new rule that breaks an old fixture is
   mis-ordered, not mis-written.
5. Note the change in `CHANGELOG.md` and wherever the project records
   analytical decisions. New rules change labels in already-generated figures.

## One definition, sourced everywhere

Copy the implementation into the project once and `source()` / `import` it from
every module that needs it. Never paste the function body into a second file.

Annotation cleaning gets needed in more places than anyone plans for — the
reference table, the heatmaps, a cross-matching module, a one-off comparison
script — and every one of those is a chance to paste it. Copies do not announce
themselves when they drift. You find out when two figures label the same feature
differently and you can no longer tell which copy produced which figure. A
project that scrapes the function out of another script's source text at runtime
has the same problem wearing a disguise.

## Reference files

- `references/rule_catalog.md` — every rule with real input/output examples, why
  the ordering is what it is, the field extraction, display-label resolution in
  detail, and two documented known gaps (case is not normalised; cleaning never
  changes confidence). Read this before touching a rule.
- `references/pubchem_enrichment.md` — the two normalisations (label vs query),
  resolution order and what `match_via` means, why enrichment never raises
  identification confidence, the `parent_only` and `pubchem_n_records` traps,
  endpoints, caching, rate limits and failed requests.
- `references/integration.md` — wiring into R and Python pipelines, building an
  annotation reference table, feature-ID joins, and how to retire duplicated
  copies of the cleaning function safely.
- `CHANGELOG.md` — what changed in each version, including which labels moved.
