# PubChem enrichment

How `scripts/pubchem_enrich.R` and `scripts/pubchem_enrich.py` turn a cleaned
label into a PubChem record, and what that record does and does not mean.

## Contents

- [Two normalisations, not one](#two-normalisations-not-one)
- [Resolution order and `match_via`](#resolution-order-and-match_via)
- [What enrichment does not buy you](#what-enrichment-does-not-buy-you)
- [Conjugates and Candidates: `parent_only`](#conjugates-and-candidates-parent_only)
- [Ambiguity: `pubchem_n_records`](#ambiguity-pubchem_n_records)
- [Endpoints, caching, rate limits](#endpoints-caching-rate-limits)
- [Output columns](#output-columns)

---

## Two normalisations, not one

Cleaning and searching want different strings, and conflating them is why naive
lookups return nothing.

| Purpose | Function | Example output |
|---|---|---|
| Label for a figure | `make_modified_annotation()` | `Piperic acid_conjugated (Δm = 71.037 Da)` |
| Query for PubChem | `search_normalize()` | `Piperic acid` |

`search_normalize()` runs *after* cleaning and does four things the display
label must not do: spells Greek letters back out (PubChem indexes
`beta-carotene`, not the glyph), drops a leading `Candidate` or `Putative`,
strips the `_conjugated (Δm = ...)` suffix, and strips a trailing `(Δm = ...)`
block.

It returns nothing when nothing searchable survives. `Candidate Carnitine
(Δm = 98.0911 Da)` normalises to `Carnitine`; `Putative Lys-C9:1` normalises to
`Lys-C9:1` and finds no record; a label whose only content is a mass shift
yields no query at all and is reported as
`nothing searchable (mass-shift label with no compound name)` rather than being
sent off as a guess.

---

## Resolution order and `match_via`

Three routes are tried, strongest evidence first, and the one that succeeded is
recorded:

| Order | Route | `match_via` | Strength |
|---|---|---|---|
| 1 | InChIKey | `inchikey` | Structure key. Exact. |
| 2 | SMILES | `smiles` | Structure string. Near-exact; stereochemistry and salt/parent handling can shift the record. |
| 3 | Cleaned name | `name` | **A text search.** PubChem returns a plausible compound for an ambiguous or partial name. |
| — | PubChem answered, nothing matched | `none` | |
| — | not looked up yet | `pending` | time budget spent, or PubChem did not answer; the note says which |

Pass `inchikeys=` and/or `smiles=` whenever the library gave you them. It is the
single biggest quality difference available here — it converts a text guess into
an exact structural match, and GNPS library hits often carry an InChIKey (in
one MATCH urine export, about 40% of the distinct hits). Given a table (`--file hits.tsv`, `enrich_column()`), the scripts find
the key columns themselves: any column whose name reduces to `inchikey`, or to
`smiles` / `canonicalsmiles` / `isomericsmiles`, once case and punctuation are
dropped. GNPS's `InChIKey-Planar` (a 14-character half key) and `INCHI` (a full
InChI) do not qualify. Cells that are not a usable key ("N/A", blanks, half
keys, text with spaces) count as missing, so that row falls through to the next
route instead of failing on it.

A structure match on a `Candidate` is the library's proposed structure for that
candidate, so it is not flagged `parent_only`; its note says so. A PubChem
record with CID 0 (what PubChem returns for a SMILES it does not know) is a
miss, not a match.

---

## What enrichment does not buy you

**A PubChem record is a database entry, not evidence about your sample.**

Attaching a CID, a formula, and a monoisotopic mass to a row makes it *look*
identified. It is not. The identification confidence still comes entirely from
your spectral evidence — precursor accuracy, MS2 match, retention time, whether
you ran an authentic standard. A feature annotated at MSI level 2 or 3 is still
level 2 or 3 after enrichment.

This matters most for `match_via = "name"`. A text search on a partial or
ambiguous name will return *something*, and that something can be the wrong
molecule with a formula and exact mass that look entirely convincing sitting
next to it in a table.

Practical rule: **keep `match_via` beside any enriched field you publish or hand
to a collaborator.** If a formula or mass is going into a manuscript table,
either it came from `match_via = "inchikey"`, or it needs a caveat.

### It is not a hypothetical — here is a ten-row test

A ten-name smoke test run against live PubChem, eight of which resolved by name:

| Cleaned label | PubChem returned | |
|---|---|---|
| `L-Kynurenine` | CID 161166, **Kynurenine** | right enantiomer (InChIKey `…-QMMMGPOBSA-N`), but the title has no "L-"; CID 846 is the DL record |
| `Candidate Carnitine (Δm = 98.0911 Da)` | CID 288, **DL-Carnitine** | the racemate; L-carnitine is CID 10917 |
| `Quercetin-3-O-glucuronide` | CID 5274585, **Querciturone** | right compound, unfamiliar preferred name |
| `O-acetyl-mandelic-acid` (InChIKey supplied) | CID 225215, O-Acetylmandelic acid | exact, `match_via = "inchikey"` |

(CIDs and titles rechecked against PubChem on 2026-10-15.)

The carnitine query carries no stereodescriptor, and PubChem's best text match
is the racemate record, not the L-carnitine record. Nothing
errored, and the returned formula and mass were internally consistent — a
racemate has the same formula and monoisotopic mass as its enantiomer, so there
is no numerical tell. The kynurenine row is the opposite trap: the record *is*
the L-enantiomer, but a reader going by the title would think the
stereochemistry was lost. Judge stereochemistry from the InChIKey, not the
title: a second block of `UHFFFAOYSA` means no stereo layer at all. And keep
`match_via` beside the record.

The row that supplied an InChIKey landed on the exact record. That is the whole
argument for passing structure keys whenever the library gave you them.

---

## Conjugates and Candidates: `parent_only`

For `Piperic acid_conjugated (Δm = 71.037 Da)`, `search_normalize()` sends
`Piperic acid` and PubChem resolves **piperic acid** — the parent, not the
conjugate you actually detected.

Those rows come back with `parent_only = TRUE` and a note saying so: every
conjugate, and every `Candidate` resolved by name (the query drops the
modification). The returned `molecular_formula` and `monoisotopic_mass` describe
the *unmodified parent*. Reporting them as the feature's formula or mass is wrong by exactly the
delta mass in the label, and it is an easy mistake to make because the columns
are populated and look fine.

Use the parent record for what it is good for — a readable name, a structure to
draw, a class assignment — and take the feature's own mass from your peak table.

---

## Ambiguity: `pubchem_n_records`

A structure query can legitimately match several PubChem records. Looking up
L-phenylalanine by InChIKey returns two: the neutral form (CID 6140) and the
zwitterion (CID 6925665).

The first row is taken, because PubChem orders by CID and the lowest CID is
almost always the canonical parent record. The count is carried through as
`pubchem_n_records` so the ambiguity is visible in the output rather than
discovered later. Anything greater than 1 means a choice was made for you —
worth a glance if that row is going into a figure or a table.

---

## Endpoints, caching, rate limits

PUG-REST is asked for **CSV**, not JSON, so neither implementation needs a JSON
parser — base R's `read.csv` and Python's `csv` module are enough. Parsing is
driven by the header row PubChem returns, so a renamed or reordered property
degrades to an empty value instead of shifting every column by one. (PubChem has
renamed SMILES properties before; the code checks `SMILES`, then
`CanonicalSMILES`, then `ConnectivitySMILES`.)

```
{PUG}/compound/name/{query}/property/{props}/CSV
{PUG}/compound/inchikey/{key}/property/{props}/CSV
{PUG}/compound/smiles/{smiles}/property/{props}/CSV
{PUG}/compound/cid/{cid}/synonyms/TXT
```

Default properties: `Title, MolecularFormula, MonoisotopicMass, InChIKey, SMILES`.

**Caching is not optional in practice.** PubChem asks for no more than 5
requests per second, so a few thousand features is roughly a quarter-hour of
wall clock. Without a cache every pipeline rerun pays that again, which is
enough friction that people start commenting the enrichment step out. Results
are keyed by URL — a pure function of the query — and stored in
`pubchem_cache.rds` / `pubchem_cache.json` next to wherever you run it.

Misses are cached too. A 404 means "no such compound", which is a real answer
and the majority answer for conjugates and Candidate features; re-querying
misses on every run is most of the cost. PubChem answers an unparseable SMILES
with 400, which is just as final and cached the same way. Note base R surfaces
an HTTP 404 from `url()` as a **warning**, not an error, so both handlers check
for it, and they read only the status (`status was '404 Not Found'`), never the
URL in front of it, which can contain any digits.

The cache is saved every 25 new lookups as well as at the end, so a run that is
cut off loses little. `--max-minutes N` (Python) stops new requests after N
minutes, writes the full output with the remaining rows `pending`, and the next
run continues from the cache.

**A failed request is not "no record".** Anything other than an answer about
the compound (no network, a domain the sandbox blocks, a timeout, PubChem busy)
is *not* cached, leaves the row `match_via = "pending"` with the reason in the
note (`not looked up - PubChem did not answer (...)`), and a rerun retries it.
After three failures in a row the rest of the run is answered from the cache
only, so a sandbox without access to `pubchem.ncbi.nlm.nih.gov` costs seconds,
not one timeout per row. The run then ends with `PUBCHEM NOT REACHABLE (...)`
instead of `lookup complete` (R: a message). No lookup ever aborts the run, and
the cleaning and the columns read from the names are unaffected. Set
`lookup = FALSE` / `--no-lookup` to clean with no network access at all.

**Synonyms are off by default** (`n_synonyms = 0`). PubChem's synonym list is
not ranked by usefulness — the first entries are often registry codes like
`SCHEMBL12436335` — so turn it on only when you intend to filter it yourself.

---

## Output columns

| Column | Meaning |
|---|---|
| `input` | the raw string exactly as given (names only; a table keeps its own name column) |
| `modified_annotation` | cleaned label from the rule cascade |
| `adduct`, `delta_mass`, `delta_formula`, `sirius_formula`, `buddy_formula`, `literature_formula`, `putative_explanation`, `matched_spectrum_id`, `match_name` | fields recovered from the raw string; see Field extraction in `rule_catalog.md` |
| `query` | what was actually sent to PubChem |
| `match_via` | `inchikey` / `smiles` / `name` / `none` / `pending` — **read this one** |
| `pubchem_cid` | |
| `pubchem_title` | PubChem's curated common name |
| `molecular_formula` | |
| `monoisotopic_mass` | |
| `inchikey`, `smiles` | as recorded by PubChem |
| `synonyms` | up to `n_synonyms`, `; ` separated |
| `pubchem_n_records` | `>1` means the query matched several records |
| `parent_only` | `TRUE` when the record describes only the parent (conjugates; Candidates found by name) |
| `note` | short human-readable status |

From a table, every original column comes first in its original order, then
these columns without `input`. A new column whose name the table already has,
in any letter case, gets a `pc_` prefix: a GNPS export has its own `Adduct`,
`Smiles`, `InChIKey` and `molecular_formula`, so the lookup's versions arrive as
`pc_adduct`, `pc_smiles`, `pc_inchikey` and `pc_molecular_formula`.
