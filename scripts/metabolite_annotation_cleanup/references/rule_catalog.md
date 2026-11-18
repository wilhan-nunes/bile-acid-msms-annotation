# Rule catalog

Rule-by-rule specification of the cleaning cascade in `scripts/annotation_rules.R`
and `scripts/annotation_rules.py`. Read this before adding, reordering, or
removing anything.

## Contents

- [How the cascade works](#how-the-cascade-works)
- [Pre-pass: normalisation and junk rejection](#pre-pass-normalisation-and-junk-rejection)
- [Rules 1-14](#rules)
- [Fallback](#fallback)
- [Field extraction](#field-extraction)
- [Display-label resolution](#display-label-resolution)
- [Known gaps](#known-gaps)
- [Adding a rule](#adding-a-rule)

---

## How the cascade works

One function, one string, one pass:

1. A **pre-pass** removes a known trailing adduct, normalises the string
   (quotes, Greek escapes) and rejects recognised junk outright.
2. Then up to sixteen **rules** are tried in order. Each one asks "does this
   string look like *my* pattern?" and, if so, returns immediately.
3. If nothing matches, the string is returned trimmed and otherwise untouched.

**First match wins, and the order is ordered by specificity, not by rule
number.** Rule 1 catches the narrowest pattern; the fallback catches everything.
Moving a broad rule earlier will quietly swallow strings that a narrower rule
downstream was written to handle, and because the fallback never errors you get
wrong labels rather than a crash. This is the single most important thing to
understand before editing.

Two concrete examples of order carrying meaning:

- **Rule 1 before Rule 2.** Both fire on `Candidate Carnitine (delta mass ...)`
  strings. When SIRIUS/BUDDY managed to explain the delta mass, the string also
  carries `putative explanation: CAR C7:1`, and that explanation is a far better
  label than `Candidate Carnitine (Δm = 110.0725 Da)`. Rule 1 grabs it first;
  Rule 2 handles only the unexplained remainder. Rule 1 takes only explanations
  that name the whole compound (`CAR C7:1`); one that names just the delta
  moiety (`tyrosine` on a candidate bile acid) is left to Rule 2.
- **Rule 3 before Rules 4, 5, 7, 8.** A conjugate string can *contain* a
  `Massbank:` prefix, a `Spectral Match to ... from ...` wrapper, or a
  `CollisionEnergy:` tail inside its parent-compound name. Rule 3 owns the whole
  string and cleans those inner fragments itself (see its steps below). If Rule 5
  ran first it would strip the Massbank prefix but lose the conjugation and the
  mass shift.

---

## Pre-pass: normalisation and junk rejection

Applied to every string before any rule is tried.

| Step | What it does | Why |
|---|---|---|
| Remove a known trailing adduct | `Trp-CDCA M-H2O+H` → `Trp-CDCA`; `"<name>" M+H` → `<name>` | The adduct describes the ion, not the compound; `annotation_fields` keeps it in the `adduct` column. Runs first, so a quote that closed before the adduct ends up at the end of the string for the next step. Known spellings only (listed in `annotation_rules`), so a name that merely ends in something adduct-shaped is untouched. |
| Strip leading/trailing `"` repeatedly | `"""X"""` → `X` | GNPS TSV exports double-quote fields, and re-export doubles them again. Nesting depth varies, so this loops until stable. |
| `trimws` | | Library strings routinely carry trailing spaces. |
| Remove runs of 2+ internal `"` | `A""B` → `AB` | Same export artefact, mid-string. |
| Remove `putative_` word prefix | `putative_hippurate` → `hippurate` | Confidence belongs in a confidence column, not glued to the label. |
| `.beta.` → `β`, `.alpha.` → `α` | `.beta.-Ecdysone` → `β-Ecdysone` | NIST-era ASCII escape for Greek letters. |
| **Reject** `^\d+\s+TMAP\b` or anything containing `http://` / `https://` | → `NA` | These are method notes and citation URLs sitting in the compound-name field, not compound names. |

Rejection returns `NA`, not the empty string, so downstream code can tell
"no usable label" apart from "label is blank".

Real example:

```
raw      : 229 TMAP based onhttps://pubs.acs.org/doi/abs/10.1021/acs.analchem.1c04378
expected : NA
```

---

## Rules

### Rule 1 — `putative explanation:`

Pull the explanation text out of a delta-mass annotation string. Stops at the
first `)` or `"`. Discards the explanation if it is literally `N/A`
(case-insensitive) and falls through to Rule 2.

```
raw      : "Candidate Carnitine (delta mass 110.0725; sirius atomic difference: 7C, 10H, 1O; buddy atomic difference: 7C, 10H, 1O; literature atomic difference: 7C, 10H, 1O; putative explanation: CAR C7:1)"
expected : CAR C7:1
```

Note `CAR C11:2;O` — the explanation may itself contain a semicolon. That is
why the capture stops at `)` and `"`, not at `;`.

Rule 1 fires only when the explanation is lipid-style shorthand for the whole
compound: a class abbreviation, a space, then `C<carbons>:<double bonds>`
(`CAR C7:1`, `CAR C11:2;O`). In the GNPS bile-acid libraries the explanation
names only the moiety behind the delta mass, and using it as the label would
drop the bile acid itself. Those strings fall through to Rule 2, and the
explanation goes to the `putative_explanation` column:

```
raw      : "Candidate Trihydroxylated bile acid (delta mass 163.0664; …; putative explanation: tyrosine)" M+H
expected : Candidate Trihydroxylated bile acid (Δm = 163.0664 Da)
```

### Rule 2 — `Candidate ... (delta mass ...)`

For delta-mass features with no usable explanation. Emits a fixed template:
`Candidate <type> (Δm = <mass> Da)`. Handles both punctuation variants seen in
the wild (`delta mass:124.0887` and `delta mass 181.1103`).

```
raw      : Candidate Glutamine-C8:1 (delta mass:124.0887)
expected : Candidate Glutamine-C8:1 (Δm = 124.0887 Da)

raw      : "Candidate Carnitine (delta mass 98.0911; sirius atomic difference: 6C, 14H, -1O, 1Si)"
expected : Candidate Carnitine (Δm = 98.0911 Da)
```

The word `Candidate` is kept deliberately. This is an unconfirmed
modification-mass assignment, and the label should say so on the axis rather
than reading as an identification.

The sign of the delta mass is kept. A negative delta is a loss, and in the
bile-acid libraries it is usually water:

```
raw      : ""Candidate Tetrahydroxylated bile acid (delta mass -36.0211; sirius atomic difference: -4H, -2O; …)""
expected : Candidate Tetrahydroxylated bile acid (Δm = -36.0211 Da)
```

Before 2026-10-15 the minus was dropped, so every negative shift read as a
gain (see `CHANGELOG.md`).

### Rule 3 — `Conjugate of ... (delta mass: ... Da)`

Reverse-metabolomics conjugate hits. Emits `<parent>_conjugated (Δm = <mass> Da)`.
The parent name is itself dirty, so Rule 3 cleans it in place, in this order:
strip `Massbank:<id>` prefix → unwrap `Spectral Match to ... from ...` →
drop `CollisionEnergy:` → drop ` - NN.N eV` → truncate at the first `|` →
`.beta.`/`.alpha.` → Greek. Empty parent becomes `Unknown`.

```
raw      : Conjugate of Massbank:RP018202 Homovanillic acid|2-(4-hydroxy-3-methoxyphenyl)acetic acid (delta mass: 94.0789 Da; putative annotation: N/A; putative formula: C7H10)
expected : Homovanillic acid_conjugated (Δm = 94.0789 Da)
```

The `_conjugated (Δm = ...)` suffix is load-bearing downstream — see
[Display-label resolution](#display-label-resolution).

No conjugate string with a negative delta mass has been seen in any corpus
replayed so far. If one turns up it will not match Rule 3 and will pass
through unchanged; add it as a fixture before extending the rule.

### Rule 4 — `Spectral Match to X from Y`

Unwrap the NIST-style wrapper, keep `X`, drop the source library. Guarded with
`not starts-with "Candidate "` so a Candidate string that happens to contain the
wrapper stays with Rule 2.

```
raw      : Spectral Match to Phenol, 4-(2-aminoethyl)- from NIST14
expected : Phenol, 4-(2-aminoethyl)-
```

### Rule 5 — `Massbank:` / `MassbankEU:` prefix

Drop the accession, then truncate at the first `|`. MassBank packs synonyms into
one field, pipe-separated, ordered common-name-first — so the first field is the
one to keep.

```
raw      : MassbankEU:SM818403 Cotinine|1-methyl-5-pyridin-3-ylpyrrolidin-2-one
expected : Cotinine
```

### Rule 6 — `NCGC` prefix (MassIVE / NCATS)

Two layouts:

- `NCGC<id>!<name>` → keep everything after `!`, then drop a trailing
  `[...]` block (e.g. `[IIN-based: Match]`).
- `NCGC<id>_<formula>_<name>` → split on `_`, drop the `NCGC*` and formula
  (`C\d+H\d+*`) parts, rejoin with `_`.

Returns `NA` when nothing survives — `NCGC00385261-01!` is a real string with no
name at all.

```
raw      : NCGC00169702-02!(5R)-5-hydroxy-1-(4-hydroxy-3-methoxyphenyl)decan-3-one [IIN-based: Match]
expected : (5R)-5-hydroxy-1-(4-hydroxy-3-methoxyphenyl)decan-3-one

raw      : NCGC00169905-02_C15H24O3_2-Pentenoic acid, 5-(3-hydroxy-2,3-dimethylbicyclo[2.2.1]hept-2-yl)-2-methyl-, (2E)-
expected : 2-Pentenoic acid, 5-(3-hydroxy-2,3-dimethylbicyclo[2.2.1]hept-2-yl)-2-methyl-, (2E)-
```

### Rule 7 — `CollisionEnergy:` suffix

```
raw      : ferulic acid CollisionEnergy:205060
expected : ferulic acid
```

Acquisition metadata. The same compound appears once per collision energy, so
leaving this in produces duplicate-looking rows that are actually one compound.

### Rule 8 — ` - NN.N eV` suffix

```
raw      : N-ACETYL-L-CYSTEINE - 40.0 eV
expected : N-ACETYL-L-CYSTEINE
```

### Rule 8b — `_NNNeV` suffix

```
raw      : Quercetin-3-O-glucuronide_20EV
expected : Quercetin-3-O-glucuronide
```

Separate from Rule 8 because the delimiter differs and the eV block is not
space-separated. Kept as `8b` so existing rule numbers in older notes still line
up.

### Rule 9 — `(known isomers: ...)` / `(known structural isomers: ...)`

```
raw      : Cinnamic acid (known structural isomers: 0; isobaric peaks in run: 3)
expected : Cinnamic acid
```

Run-specific ambiguity counts. Real information, but it belongs in its own
column — it changes between runs while the compound does not.

### Rule 10 — `synonym; synonym_CE<N>`

Truncate at the first `;` when the string also ends in `_CE<digits>`.

```
raw      : Paracetamol; Acetaminophen_CE15
expected : Paracetamol
```

### Rule 11 — adduct and CCS suffixes

Two independent removals:

- `[M+...]+ C<formula>...` → removed **only when a molecular formula follows**.
- `[CCS=...]` at end of string → removed.

```
raw      : PC(18:2/0:0); [M+H]+ C26H51N1O7P1
expected : PC(18:2/0:0)

raw      : cinchonine [CCS=171.91067504882812]
expected : cinchonine
```

A bare trailing adduct never reaches Rule 11: the pre-pass removes it. Rule 11
still handles an adduct followed by a formula, which is not a trailing adduct.

### Rule 12 — `PC(` lipid shorthand

Drops `; [M...` and a trailing ` C<formula>` tail, keeping the shorthand intact.
Present because lipid shorthand must not be re-parsed as a compound name.

### Rule 13 — bare CAS numbers

`^\d+-\d+-\d+$` is returned unchanged.

```
raw      : 29741-09-1
expected : 29741-09-1
```

A CAS number is a valid identifier and the only label available for that
feature. Blanking it would drop the feature from figures entirely.

### Rule 14 — `Putative <something>`

Returned unchanged, with the word `Putative` kept.

```
raw      : Putative Lys-C8:1 + O (hydroxylated tatty acid)
expected : Putative Lys-C8:1 + O (hydroxylated tatty acid)
```

Explicit rather than left to the fallback, so the intent — *do not strip the
hedge word* — is visible in the code. (The typo `tatty acid` is in the source
library, and is preserved. Cleaning does not silently correct library content.)

---

## Fallback

Anything unmatched is returned trimmed. Most already-clean names land here:
`Glutamine`, `kynurenic acid`, `INDOXYL SULFATE`.

Falling back to the input rather than to `NA` is deliberate. A missing label
removes a feature from a heatmap or volcano plot without any error, and nobody
notices; an ugly label is visible and gets fixed.

---

## Field extraction

`annotation_fields` reads the raw string (not the label) and returns one value
per column. Empty means the library did not supply it.

| Column | Taken from | Notes |
|---|---|---|
| `adduct` | a trailing adduct | Canonicalised: `M-2(H2O)+H` → `[M+H-2H2O]+`, `2M-2H+Na` → `[2M-2H+Na]-`. An adduct followed by a formula (`PC(18:2/0:0); [M+H]+ C26H51N1O7P1`) is not trailing and is not taken. |
| `delta_mass` | `delta mass: X` or `delta mass X` | Sign kept. |
| `delta_formula` | `putative formula: X` | `N/A` → empty. |
| `sirius_formula`, `buddy_formula`, `literature_formula` | `<tool> atomic difference: 9C, 9H, 1N, 2O` | Hill order, negative counts kept (`1C, -3H, 5N, -5O` → `CH-3N5O-5`). An empty list gives an empty value. |
| `putative_explanation` | `putative explanation: X` | As the library wrote it, shorthand or moiety. |
| `matched_spectrum_id`, `match_name` | `spectral library match to CCMSLIB…, <name>` | The name runs to the next known key or to the closing `)`, and is cleaned with the label cascade (`- 40.0 eV` tails and doubled quotes around IUPAC names go). |

When two tools give different formulas both are kept; nothing is reconciled.
Fixtures for every column are in `scripts/fields_fixtures.tsv`.

---

## Display-label resolution

`resolve_display_label()` picks the one string to print, walking a priority
chain and taking the first non-empty value per row:

```
pubchem_common_name > modified_annotation > annotation > feature
```

The columns fail in different ways, which is why it is a chain and not a single
choice:

| Column | Strength | Fails when |
|---|---|---|
| `pubchem_common_name` | Curated, consistent capitalisation | Absent for conjugates, `Candidate ...` features, and anything PubChem can't resolve |
| `modified_annotation` | Always present for a library hit | Inherits the library's capitalisation and phrasing |
| `annotation` | Raw truth | Unreadable on an axis |
| `feature` | Always present | Not human-readable, but keeps the row traceable |

The chain is anchored at `feature` on purpose: a plotted point with no label is
a point nobody can look up.

**`conjugate_carry`.** Conjugates are the one case where the chain alone gives a
scientifically wrong answer. `modified_annotation` for a conjugate is
`<parent>_conjugated (Δm = X Da)`, but PubChem resolves only the *parent*. A
naive chain would therefore print the parent compound and silently drop both the
conjugation and the mass shift — turning a modified metabolite into an entirely
different claim. With `conjugate_carry = TRUE` (the default) the
`_conjugated (Δm = ...)` suffix is transplanted onto whichever label wins:

```
modified_annotation : 3-Hydroxy-2-methylbenzoic acid_conjugated (Δm = 18.0104 Da)
pubchem_common_name : 3-Hydroxy-2-methylbenzoic Acid
display_name        : 3-Hydroxy-2-methylbenzoic Acid_conjugated (Δm = 18.0104 Da)
```

Set it to `FALSE` only when you want the parent compound deliberately.

---

## Known gaps

Documented, not fixed. Each one is a real behaviour of the current cascade;
changing any of them changes existing published labels, so treat it as a
decision rather than a bug fix.

**1. Case is preserved, not normalised.** `glycocholic acid`,
`Glycocholic acid`, and `GLYCOCHOLIC ACID` are three different library strings
and come out as three different labels, so one compound can appear three times
in a figure legend. Case-folding is not in the cascade because there is no safe
general rule — `pH`, `cAMP`, `L-DOPA`, and `N2_N2-Dimethylguanosine` all break
naive title-casing. The workable fix is a curated synonym map applied *after*
cleaning, keyed on InChIKey where available rather than on the string.

**2. Cleaning never changes identification confidence.** Every rule is string
surgery on text the library already supplied. Nothing here resolves a formula,
chooses between isomers, or promotes an MSI level. A feature that was a level-2
putative annotation before cleaning is still level 2 after, no matter how clean
the label reads. Keep confidence in its own column and report it separately.

---

## Adding a rule

1. **Add the fixture first.** Put the real raw string and the label you want
   into `scripts/fixtures.tsv` with a new rule class. Run the tests and watch it
   fail. A rule with no fixture cannot be safely modified by anyone later,
   including you in six months.
2. **Place it by specificity, not at the end.** Ask what the string would match
   today if you did nothing — that tells you which rule you have to sit in front
   of.
3. **Write it in both files.** `annotation_rules.R` and `annotation_rules.py`
   are a matched pair. Watch two porting traps: R's `[^]]` must be written
   `[^\]]` in Python, and R's `sub()` replaces once while `gsub()` replaces all
   (Python's `re.sub` defaults to all — pass `count=1` for `sub` semantics).
4. **Run both test scripts.** All prior fixtures must still pass. A new rule
   that breaks an old fixture is mis-ordered, not mis-written.
5. **Say what changed.** New rules change labels in already-generated figures
   and tables. Note the change wherever the project records analytical decisions
   so a figure regenerated later doesn't quietly disagree with the manuscript.
