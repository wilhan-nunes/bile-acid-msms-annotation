# Nomenclature, Vocabulary, and Taxonomic Priors

## Book shorthand system [Hagey-Intro]

The Hagey book defines a compact notation used throughout its tables: **`CnHoic(OH)k-conjugate`**

- `Cn` = core carbon count (C23, C24, C27, etc.)
- `oic` = the terminal side-chain group is a carboxylic acid (vs. `ol` = terminal alcohol, i.e. a bile **alcohol**, not acid)
- `(OH)k` = number of ring/side-chain hydroxyls
- `-conjugate` suffix: `-tau` (taurine), `-gly` (glycine), `-SO4` (sulfate), `-gluc` (glucuronide)

Examples: taurocholic acid = `C24oic(OH)3-tau`; scymnol sulfate = `C27ol(OH)6-SO4`. C27 side-chain stereoisomers get a bracketed prefix, e.g. `[25R]-C27oic(OH)4-tau`.

Common trivial names retained alongside the shorthand: **lithocholic acid** (3α-OH only), **chenodeoxycholic acid / CDCA** (3α,7α), **cholic acid / CA** (3α,7α,12α), **deoxycholic acid / DCA** (3α,12α); plus the C27 acids **VA** (varanic acid, 3α,7α,12α,24-OH) and **DVA** (dihydroxy varanic acid, 3α,12α,24-OH).

## Steroid ring/stereochemistry conventions

- Four fused rings labeled **A, B, C, D** (A nearest the 3-position, D nearest the 17-position/side chain) — "truck" (steroid core) vs. "cargo" (conjugated group) is the specialist's informal version of the same A-D/side-chain split.
- Ring-junction stereochemistry: **5α** ("allo," flat ring fusion) vs. **5β** (bent ring fusion) — 5β is the default configuration for most vertebrate bile salts.
- Hydroxyl orientation: **α** (below the ring plane, dotted-line bond) vs. **β** (above the ring plane, wedge bond).
- Side-chain stereocenters noted as **25R/25S** where relevant (C27 acids especially).

## "Garden variety" reference compounds (the specialist's constant touchstones)

- **"Keno" / CDCA** — chenodeoxycholic acid, 3α,7α-dihydroxy.
- **"Deoxy" / DCA** — deoxycholic acid, 3α,12α-dihydroxy.
- **"Colic" / "Cholate" / CA** — cholic acid, 3α,7α,12α-trihydroxy.
These three, and their standard taurine conjugates, are the base models the specialist compares every unknown spectrum against; ~70% of "garden variety mammal" bile acids are trihydroxy, ~20% dihydroxy, ~10% other, though this varies by species/phylogeny. **[Specialist heuristic]**

## Notebook and lab conventions (confidence-grading vocabulary)

The specialist's physical notebooks use color/ink conventions worth mirroring in this skill's confidence tiers (see `citations.md` §Confidence tiers):
- **Green** ink/highlight = confirmed/observed (real spectrum match).
- **Black** = calculated but not yet observed in a real spectrum.
- **Red ink** = "home free" — fully confirmed identity, typically via an authentic co-injected standard.
- **Pencil** = tentative guess/hypothesis in progress, subject to revision.
- Even numbers are sometimes circled green specifically to flag "something fishy" (i.e. a nitrogen-containing fragment) for follow-up.

Other vocabulary: **"12-minute gradient"** = the specialist's standardized LC method, the basis for his retention-time master index (do not apply his RT heuristics to data acquired on a different gradient without adjustment). **"Magic numbers"** = his personal term for cataloged diagnostic/reference m/z values (both observed and calculated), organized by core carbon count and hydroxylation state. **"Dust"** = the low-intensity, low-mass (~m/z 80–300; **100–250** is the window used to count ions in the bile-acid-consistency test, `dust_region_rules.md`) fingerprint region encoding substitution-position information, as opposed to the large diagnostic/precursor-adjacent "big numbers."

## Non-bile-acid contaminant classes commonly co-eluting in bile samples

Useful for ruling OUT a bile-acid annotation:
- **Phosphatidylcholine (PC) / lysoPC**: head-group ions 86, 125 (or 104/107), 184 — invariant regardless of acyl tail. LysoPC (one tail) vs. PC (two tails) distinguished by tail presence. **SN1 vs. SN2 positional isomer**: presence of m/z 104 indicates SN1 (1,3-linkage); its absence indicates SN2 (1,2-linkage).
- **PEGs** (polyethylene glycol): repeating CH2CH2O unit, typically seen as ammonium adducts.
- **Phthalates**: 149, 167 (plasticizer contamination).
- **Long-chain acylcarnitines**: distinct fragment family, not bile-acid-related.
If a query spectrum's dominant fragments match one of these families rather than the bile-acid-specific ions in `diagnostic_core_ions.md`/`conjugate_fragments.md`, report it as "not a bile acid — consistent with [class]" rather than forcing a bile-acid annotation.

## Taxonomic/phylogenetic priors [Hagey book + specialist heuristics]

Use these only as **priors** to weight candidate structures when species context is known — never as a substitute for actual diagnostic-ion evidence, and always state explicitly when a call relies on a taxonomic prior rather than direct fragment evidence.

- **Birds**: expected to retain 16-hydroxylation (16α) as an evolutionary relic even when 12-hydroxylation dominates in a given species — correspondingly, expect a notable m/z 208.0635 D-ring marker (`hydroxylation_position_rules.md` §C). **[Specialist heuristic — Transcript-UCSD6/7]**
- **Reptiles / older lineages**: favor **C27** bile acids over C24. **[Specialist heuristic — Transcript-UCSD9]**
- **Side-chain hydroxylation position (23R vs. 12)**: 23R-type side-chain hydroxylation is more common in "newer"/actively-evolving lineages (birds, snakes, rodents); 12-position hydroxylation is more associated with "older"/more evolutionarily static lineages (e.g., primates). **[Specialist heuristic — Transcript-UCSD9]**
- **Primates/humans**: glycine conjugation common (evolutionarily prior to taurine conjugation in the lineage) — weight glycine (76/158) over taurine (126.0225) as a first guess for primate-context samples, but always confirm from the actual spectrum. **[Specialist heuristic]**
- **Mice**: 3,6,7-trihydroxy (muricholic-acid-type) core common as a secondary bile acid — see the cholic-vs-muricholic MassQL branch in `hydroxylation_position_rules.md` §B.
- **Carnivores/felines**: elevated polyamine-conjugated bile amidates (cholyl-putrescine, -cadaverine, -N-acetylputrescine) — see `conjugate_fragments.md` and `[Mohanty2024-Cell]` (`mmc4.xlsx` "Polyamines_in_felines" sheet). Deoxycholyl-N-acetyl-putrescine was specifically found elevated in carnivores in a fecal-metabolomics reanalysis.
- **Sharks/elasmobranchs**: scymnol (a C27 hexahydroxy bile alcohol, 3α,7α,12α,24,26,27-hexol) and its sulfate are characteristic — a bile-alcohol, not bile-acid, example (see `diagnostic_core_ions.md` §3).
- **Compound typical of another clade in this host** (e.g. a fish-type cysteinolic conjugate in mice): before calling the origin unknown, check the **diet** — laboratory chows can contain fish meal or other animal material. Procedure, the verified-chow table (LabDiet 5010: Fish Meal, 4th ingredient) and the three-part Section 7 are in `source_and_diet_context.md`. **[User feedback — Revision-2026-10-12 (diet)]**
- For species/taxa not covered by the above, the Hagey book taxon volumes (`Mammals`, `Fishes`, `Birds`, `Reptiles`, `Amphibians` — in `The great book from Lee Hagey (July 20, 2026)/`) carry species-level priors. **These volumes are external to this skill and are not bundled with it** (~300 MB), so they are frequently unavailable. Consult them only if you can confirm they are present; do not infer their contents. When they are unavailable, or the taxon isn't covered there either, state explicitly that no taxonomic prior is available and rely solely on direct spectral evidence — never guess a prior.

## Bile acid vs. bile alcohol (terminology)

**Bile acid**: terminal C24 (or C27, etc.) group is a carboxylic acid. **Bile alcohol**: terminal group is instead an alcohol (commonly further sulfated). "For every bile acid, there's a corresponding bile alcohol" in principle (parallel biosynthetic pathways), though this pairing is imperfect in practice across species. See `diagnostic_core_ions.md` §3 for the MS/MS-level distinction.
