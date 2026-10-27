# Carbon-Count × Hydroxylation-Count MassQL Query Table

The query strings are transcribed verbatim from `BA track sheet - PostMN MassQL table.tsv` **[TrackSheet]**, which lives at `scripts/rules/` inside this skill and is executed directly by the deterministic pre-pass (`scripts/annotate_spectrum.py`) — prefer running that over matching these ions by hand. The C24 alkamine class labels use the skill's standardized nomenclature. These are literal, executable MassQL query strings extending the [Mohanty2026-AC] C24 hydroxylation-count queries to the full observed core-carbon-count range (C23, C24, C27), plus C24-alkamine (alkamine-linked) and C28-alcohol (bile alcohol) families. Use this table for Step 4 of the workflow (core carbon count) — when a query exists here for the specific carbon count in question, prefer its exact ions/tolerances over re-deriving from the general −14.0201 Da homolog-shift rule in `diagnostic_core_ions.md`.

Confidence: **[TrackSheet]**, an internal lab query table without a published FDR (unlike the [Mohanty2026-AC] C24 queries it extends) — treat matches as good supporting evidence, not a standalone confirmed identification.

## C24 series (standard cholanic-acid core)

The pre-pass executes these six queries with a **1 %** floor on both ions, not the 5 % written below
(**[Adaptation-2026-10-18]**, applied in `scripts/query_catalog.py`; the rule file is unchanged). A pair
that passes only between 1 % and 5 % is a relaxed-gate pass: `tentative` at most, and the published
FDR/FNR, measured at 5 %, do not apply to it.

| Class | Product ion 1 | Product ion 2 | Tolerance / intensity |
|---|---|---|---|
| Nonhydroxy | 343.30 | 325.29 | ±0.01 Da, ≥5% intensity each |
| Monohydroxy | 341.28 | 323.27 | ±0.01 Da, ≥5% |
| Dihydroxy | 339.27 | 321.26 | ±0.01 Da, ≥5% |
| Trihydroxy | 337.25 | 319.24 | ±0.01 Da, ≥5% |
| Tetrahydroxy | 335.24 | 317.23 | ±0.01 Da, ≥5% |
| Pentahydroxy | 333.22 | 315.21 | ±0.01 Da, ≥5% |

## C23 series (one carbon shorter than C24 — no extra CH2 in side chain)

C23 queries add a second, intensity-*ratio* condition (not just presence) referencing a third ion — a stricter test than the simple C24 two-ion-pair check, since C23 is rarer and more prone to false positives.

| Class | Product ions (≥2% intensity) | Intensity-ratio condition |
|---|---|---|
| Monohydroxy | 327.27, 309.26 | ref ion 309.26; second ion 285.25 must be ≥ ref×1.9, ≥40% intensity |
| Dihydroxy | 325.25, 307.24 | ref ion 307.24; second ion 283.24 ≥ ref×1.9, ≥40% |
| Trihydroxy | 323.24, 305.23 | ref ion 305.23; second ion 281.23 ≥ ref×1.9, ≥40% |
| Tetrahydroxy | 321.22, 303.21 | ref ion 303.21; second ion 279.22 ≥ ref×1.9, ≥40% |
| Pentahydroxy | 319.21, 301.19 | ref ion 301.19; second ion 277.19 ≥ ref×1.9, ≥40% |

(Consistent with the `[Notebook p.42]` C23oic trihydroxy example: precursor 520.3406·NH3, parent-minus-NH3 503.3141, bare-nucleus dehydro-acylium 341.2457.)

## C27 series (cholestanoic-acid-type — 3-carbon-longer side chain; common in reptiles/older lineages, see `nomenclature_glossary.md`)

C27 queries pair the hydroxylation-count ion with the shared **159.12** core ring-fragment ion (the same A/B-ring core cation family described in `hydroxylation_position_rules.md` §A) rather than a second dehydration-series ion.

| Class | Product ion 1 | Product ion 2 |
|---|---|---|
| Monohydroxy | 383.33 | 159.12 (≥2%) |
| Dihydroxy | 381.32 | 159.12 (≥2%) |
| Trihydroxy | 379.29 | 159.12 (≥2%) |
| Tetrahydroxy | 377.28 | 159.12 (≥2%) |
| Pentahydroxy | 375.27 | 159.12 (≥2%) |

(Consistent with the extensive C27oic fragment series in `[Notebook p.32–39, 43]`: e.g., trihydroxy C27oic-taurine 573.3555·NH3 family with sequential −H2O losses 556→538→520→502; tetrahydroxy 591.3673·NH3 family 574→556→538→520→502; pentahydroxy 607.3623·NH3 family 590→572→554→536→518→500.)

## 3-Aceto dihydroxy (C26, acetyl-substituted core)

`Aceto dihydroxy`: product ions **347.294** and **329.284** (≥2% each). Consistent with `[Notebook p.19]`'s 3-aceto-bile-acid series (435.3105 → 347.2945 via loss of ~88 Da [acetyl+CO2H] → 329.2839 via further dehydration) and `[Structures]`'s "3-aceto C24 dihydroxy bile acid core (C26)" skeleton diagram.

## C24 alkamine (alkamine-conjugated core — amide-linked cargo drawn as `RHN-` in `[Structures]`)

These queries use a **relative-intensity-match** condition: the smaller (dehydrated) ion must be present at ≥ a large multiple (×15) of the larger ion's reference intensity and reach ≥88% intensity match — a much stricter ratio test than the simple two-ion presence check, appropriate for a rarer/more specific conjugate class.

| Class | Product ion 1 (≥4%) | Product ion 2 (≥2%, ratio reference) | Ratio condition |
|---|---|---|---|
| Monohydroxy | 359.2945 | 341.2839 | second ion (359.2945) ≥ ref×15, ≥88% intensity match |
| Dihydroxy | 357.2788 | 339.2682 | same pattern, ref = 339.2682 |
| Trihydroxy | 355.2632 | 337.2526 | same pattern, ref = 337.2526 |
| Tetrahydroxy | 353.2475 | 335.2369 | same pattern, ref = 335.2369 |
| Pentahydroxy | 351.2319 | 333.2213 | same pattern, ref = 333.2213 |

Cross-check against `[Notebook p.29/31]`'s independently verified 335.2369 (C24H31O+) and 337.2526 formulas for the trihydroxy/tetrahydroxy dehydro-acylium series — the [TrackSheet] alkamine ions are 18.0106 Da (one H2O) apart within each pair, consistent with a further dehydration step of that same core-fragment family.

## C28 bile alcohol (side-chain hydroxylation count, not ring hydroxylation)

Distinct query family for C28 bile alcohols, keyed to **side-chain** hydroxyl count (1, 2, or 3 OH groups on the terminal isopropyl-derived side chain — see `[Structures]`'s three C28 side-chain diagrams), using low-mass side-chain-only fragment pairs:

| Side-chain OH count | Product ion 1 | Product ion 2 |
|---|---|---|
| 1-OH | 125.13 | 143.14 (both ≥10%, ±20 ppm) |
| 2-OH | 123.12 | 141.13 (both ≥10%, ±30 ppm) |
| 3-OH | 121.10 | 139.11 (both ≥10%, ±20 ppm) |

Consistent with `[Notebook p.44]`'s C28 pentahydroxy bile alcohol (2 OH in side chain) fragments 123.1168/141.1274. Note these are **side-chain** hydroxyl counts, separate from ring hydroxylation — a full bile-alcohol annotation needs both this table (side chain) and the ring-position rules in `hydroxylation_position_rules.md` (ring), plus confirmation via the bile-alcohol-vs-acid check in `diagnostic_core_ions.md` §3.
