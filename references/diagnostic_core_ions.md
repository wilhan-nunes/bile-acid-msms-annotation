# Diagnostic Core Ions — Hydroxylation Count and Carbon-Count Class

All values are positive-mode ESI, `[M+H]+`-derived product ions unless noted (negative mode: see `stereochemistry_and_caveats.md` §6 — these pairs are not validated there). These are the **first-pass** ions to check: they identify (a) whether a spectrum is a bile-acid core at all, (b) how many hydroxyl-equivalents are on the core, and (c) the core carbon count (C23–C29). Apply Step 1–2 of the workflow in `SKILL.md` using this file.

## 1. The dehydrated-core ion pair (C24 series) — confirms bile-acid core + hydroxylation count

The steroid A/B/C/D ring system is unusually stable; under CID every hydroxyl is lost (each loss removing one H2O and leaving one new double bond) and the side chain/conjugate is cleaved, converging on a small set of "garden variety" dehydrated-core ion pairs. Two ions ~18 Da apart (loss of one more H2O) always co-occur; use both to confirm. **[Specialist heuristic, cross-validated as literal MassQL queries in Mohanty2026-AC and TrackSheet]**

| Hydroxylation count (C24 core) | Ion pair (m/z) | Source |
|---|---|---|
| Nonhydroxy | 343.30 / 325.29 | [TrackSheet] |
| Monohydroxy | 341.28 / 323.27 | [TrackSheet], [Mohanty2024-Cell] |
| Dihydroxy | 339.27 / 321.26 | [TrackSheet], [Mohanty2026-AC], [Transcript-UCSD9] |
| Trihydroxy | 337.25 / 319.24 | [TrackSheet], [Mohanty2026-AC], [Transcript-STE004], [Transcript-UCSD9] |
| Tetrahydroxy | 335.24 / 317.23 | [TrackSheet], [Transcript-UCSD9] |
| Pentahydroxy | 333.22 / 315.21 | [TrackSheet] |

Rule of thumb from the specialist: "the more hydroxyls, the smaller the number" — each added hydroxylation shifts the pair down 2 Da. **[Specialist heuristic — Transcript-UCSD9]**

MassQL query pattern (C24 trihydroxy example, from [Mohanty2026-AC]/[TrackSheet]):
```
QUERY scaninfo(MS2DATA) WHERE MS2PROD=337.25:TOLERANCEMZ=0.01:INTENSITYPERCENT=5 AND MS2PROD=319.24:TOLERANCEMZ=0.01:INTENSITYPERCENT=5
```
As published. The pre-pass runs the six C24 pair queries with `INTENSITYPERCENT=1` **[Adaptation-2026-10-18]**; a pair that passes only below 5 % is a relaxed-gate pass, `tentative` at most.

**Confound — ketones mimic +1 apparent hydroxylation:** losing a ketone (as part of the ring-stripping cascade) removes **two** double bonds' worth of unsaturation capacity vs. one for a hydroxyl, so a dihydroxy-monoketone bile acid gives the trihydroxy-pattern ion pair (337/319), a trihydroxy-monoketone gives the tetrahydroxy pattern (335/317), etc. **Disambiguate using the precursor/intact mass**: a ketone-bearing compound will be 2 Da lighter than a true higher-hydroxylation compound at the same apparent core-pair reading, because ketone formation costs 4 H relative to two hydroxyls, vs. a genuine extra OH costing 2 H. Always cross-check with `hydroxylation_position_rules.md` §"Ketone vs. hydroxyl disambiguation" before finalizing hydroxylation count. **[Specialist heuristic, corroborated by Mohanty2026-AC's monoketone-vs-dihydroxy 161.132 filtering step]**

Default prior if ambiguous and no further evidence available: **default to ketone**, since bile acids rarely carry extra ring double bonds (~90% of such ambiguities resolve to ketone per specialist experience). State this as a prior, not a conclusion, in the report. **[Specialist heuristic — Transcript-STE008]**

## 2. Core-carbon-count ions (C24 vs. C23/C25.../C29) — side-chain-still-attached ion

Independent of hydroxylation count, the ion retaining the intact side chain (before full ring-stripping) tells you the carbon count of the core.

- C24, trihydroxy-taurine conjugate: side-chain-intact ion **462.26** (dehydrated once); dihydroxy-taurine: **464** (2 Da higher = one fewer double bond). **[Specialist heuristic — Transcript-UCSD9; consistent with Notebook p.24 "462.2665/462.2673" and p.26 "480" entries]**
- **Homolog shift rule**: the entire fragment ladder for a Cn core is reproduced exactly, shifted by **−14.0201 Da (one CH2)**, for each carbon fewer (C23 = C24 pattern − 14.0201; C22 = C24 pattern − 28.0402; etc.), and by **+14.0201 Da** per carbon more (C25, C26, C27...C29). This pairing is exact to 4 decimal places and holds regardless of hydroxylation count. **[Specialist heuristic — Transcript-UCSD8/9; used as a worked example: an unidentified compound recognized as dihydroxy-C23 purely from a uniform −14.0201 Da shift of the whole C24 pattern]**
- Full literal MassQL queries for every core-carbon-count × hydroxylation-count combination (C23–C29, nonhydroxy through pentahydroxy) are transcribed in `carbon_count_massql_table.md` — use those exact tolerances/ions rather than re-deriving from the shift rule when a query for the specific carbon count already exists.
- C24 is the dominant core (~90% of bile acids encountered); C27 is the second most common (notably in reptiles and other older lineages — see `nomenclature_glossary.md` for taxonomic priors); C28, C29, C23 are comparatively rare. **[Specialist heuristic — Transcript-UCSD9]**

## 3. Bile alcohol vs. bile acid — critical confound

Bile **alcohols** (terminal side-chain CH2OH instead of a C24/C27 carboxylic acid, often additionally sulfated) share the *same* low-mass ring-fragment ladder (e.g., 119, 131, 159 region — see `hydroxylation_position_rules.md`) as bile acids, because that ladder comes from the ring system, not the side chain. **They do NOT show the classic C24/C27 dehydrated-core pairs above, nor the conjugate cargo ions (126.0225 taurine, 76/158 glycine — see `conjugate_fragments.md`)**, even when sulfated. Seeing the generic ring ladder without the specific core-pair + cargo combination is a red flag for "bile alcohol, not bile acid" (or, more rarely, a non-bile-acid steroid/triterpenoid sharing the same tetracyclic ring system — see `stereochemistry_and_caveats.md` pitfalls). **This is exactly the confound that the dust-only path (`dust_region_rules.md` §3, "pair absent, dust passes") cannot rule out on its own**: a passing dust with no core pair is reported as *bile-acid-like, tentative* and this section's checks must be run before it is reported.

Worked example: cyprinol sulfate, a 3,7,12,26,27-pentahydroxy C27 bile alcohol sulfated at C27 — shows the generic ring ladder but lacks C24-type core numbers and lacks 126/76-type cargo ions; correctly reclassified as a bile alcohol rather than a bile acid. **[Specialist heuristic — Transcript-UCSD7/8]**

`[Notebook p.40]` gives a mechanistic McLafferty-rearrangement pathway specific to C27 bile alcohol side chains (γ-hydroxy-ketone → 6-membered TS → alkene loss), producing a distinctive **133.1105** ion (distinct from the ordinary aromatic/allylic 133.06-region ion seen in bile acid ring fragments) — useful as a positive marker for bile-alcohol side-chain chemistry when present. **[Notebook-verified, mechanism only — not independently mass-confirmed against a real spectrum in the source]**

## 4. Nonhydroxy / conjugated-only edge case

A "nonhydroxy" core pair (343.30/325.29) implies no ring hydroxyls at all — verify this is not simply a case of a fully-dehydrated higher-hydroxy compound before concluding nonhydroxy; nonhydroxy bile acids are rare and should prompt extra scrutiny of the precursor mass and other conjugate/cargo evidence.
