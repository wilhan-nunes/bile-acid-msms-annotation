# Quick rules — every decision rule on one page

Read this first. Each line is a rule the workflow applies, with its threshold and the file and
section it comes from. Open the full reference file **only for the section a call depends on**
(the right-hand column). This page restates; it adds nothing. If it ever disagrees with the
reference file, the reference file wins — fix this page.

Tiers: `confirmed` (paper-validated FDR or exact-mass-verified) › `probable` › `tentative` ›
`unresolved` (`SKILL.md` §Output format). Mass errors are always stated in Da **and** ppm.

## Step 0 — ion form and core neutral loss (run inside the pre-pass: `core_loss_screen`)

| Rule | Threshold / action | Source |
|---|---|---|
| Ion forms tried | [M+H]+, [M+H−H2O]+, [M+H−2H2O]+, [M+NH4]+, [M+Na]+, [M+K]+, [2M+H]+, [2M+Na]+; negative [M−H]−, [2M−H]−, [2M−2H+Na]− | `SKILL.md` Step 0 A |
| Form fits | neutral mass = free bile acid or known conjugate within **8 ppm**; companions Na⁺ **22.9892**, K⁺ **38.9632**, NH3 loss **17.0265**; a dimer counts only with its monomer ion seen | `SKILL.md` Step 0 A |
| No silent [M+H]+ | MS1 unresolved → use the Step 0 form only if it is the single fitting form or ahead on companions/MS1; else report the ranked list and say [M+H]+ is the fallback | `SKILL.md` Step 0 A; Input handling 2 |
| Core loss ladder | fragment at precursor − L, L = C(c)H(40+2(c−24))O(2+n) − H2O, c 23–28, n 1–5; C24: **358.2872 / 374.2821 / 390.2770 / 406.2719** (1–4 OH); hit ≥ **2%** base within **0.01 Da** (lower than the pair's 5% — deliberate) | `SKILL.md` Step 0 B |
| Residual ion | cargo-retaining; unrestricted C/H/N/O/S (+Na/K) formula under [X+H]+ / [X+NH4]+ / [X+Na]+ / [X+K]+ / [X−H]−; strongest rung first, others as alternatives | `SKILL.md` Step 0 B |
| Negative mode | core loss and cargo anions taurine **124.0074**, glycine **74.0248** still apply; "not consistent" only if both fail | `SKILL.md` Step 0 C |
| Mass differences | name a difference from `nash_dunn_2024_mass_differences.tsv` (`keep` = 1) within **5 ppm** of the larger mass; list every row in tolerance; isobaric rows together | `SKILL.md` §Mass difference reference; `citations.md` [NashDunn2024] |
| Cap | every call resting on Step 0 (form, ladder, anion, mass difference) **≤ tentative** | `SKILL.md` §Calibration; `citations.md` [Benchmark201] |

## Network analogs and deltas (only when a graphml is supplied; pre-pass `gnps2.network.analogs`)

| Rule | Threshold / action | Source |
|---|---|---|
| Δ from the file | Δ = query m/z − node m/z, **both from the graphml nodes**; the edge's stored delta is a check only (its sign is unreliable); never compute or type a network Δ by hand | `SKILL.md` §Delta mass reference and network analogs |
| Scope | every node of the query's component, shortest path, each hop named; PDF shows library-annotated nodes + direct neighbours (`N1…`), the rest in `prepass.md` | same |
| Naming a Δ | `delta_lookup.py`: bile-acid layer › [NashDunn2024] › [Bittremieux2023] observed › curated, within **0.005 Da**; a negative Δ matches additions as `reverse`; residue swaps are peptides only; a count is frequency, not proof | same; `citations.md` [Bittremieux2023] |
| Hypothesis check | before any call implying a mass shift (sulfate, glucuronide, conjugate, OH, keto, CH2): `delta_lookup.py --hypothesis <x> --prepass OUT/prepass.json`; a match is context, a miss goes to Section 6 | same |
| Cap | network rows are context: **≤ tentative**, never raise a tier; tree nodes cite `N` ids only as `neutral` | same |
| Enforced | the renderer refuses a missing analog block, an unknown `N` id, an `N` row that differs from the graphml, or a non-extracted number in network prose | `scripts/network_check.py` |

## Step 1 — is there any bile-acid evidence?

| Rule | Threshold / action | Source |
|---|---|---|
| Core pair present | a core-class query fires (pair ±0.01 Da, ≥**1%** base for the C24 pairs — adapted from the published ≥5%) | `diagnostic_core_ions.md` §1; `citations.md` [Adaptation-2026-10-18] |
| Relaxed-gate pass | a C24 pair that passes at 1% but not at the published 5% (`pair_gate: relaxed`) → core call and overall tier **≤ tentative** (`cap_scope: core_call`); state each ion's intensity; the published FDR/FNR do not apply. Nothing stops: Steps 2–10 continue, each claim graded on its own evidence; no tree path at 1–2 % → Step 5 fingerprint / dust-ratio fallback | `citations.md` [Adaptation-2026-10-18]; `SKILL.md` §Calibration |
| Dust passes | ≥ **7** odd-mass C/H/O ring ions in m/z **100–250**, ≥1% base (¹³C peaks set aside first) | `dust_region_rules.md` §1–2 |
| ¹³C isotope peak | +1.0034 above a stronger ion, ≤0.6× its intensity → not a fragment | `dust_region_rules.md` §2 step 0 |
| Even-mass dust ion | fits only with N (±S) → cargo-like, not counted, → Step 3 | `dust_region_rules.md` §2 |
| Pair + dust | bile acid, normal tiers | `dust_region_rules.md` §3 |
| Pair, no dust | still a bile acid; dust-ratio position calls `unresolved` | `dust_region_rules.md` §3 |
| No pair, dust passes | bile-acid-like, **≤ tentative**; run bile-alcohol + non-BA-steroid checks first | `dust_region_rules.md` §3; `diagnostic_core_ions.md` §3 |
| No pair, no dust, Step 0 core loss | bile-acid-like from the neutral loss (`bile_acid_like_step0`), **≤ tentative** | `SKILL.md` Step 1; `dust_region_rules.md` §3 |
| No pair, no dust, no core loss | say exactly: "The data are not consistent with anything we know about bile acids at the moment." No structure | `dust_region_rules.md` §3 |
| Dust alone | ring ions are not bile-acid-specific — a lead to test, not a call | `SKILL.md` Step 1 |
| Mass-defect outlier | no C/H/N/O/S formula → leak if precursor unconjugated; candidate cargo ion if conjugated (listed cargo or `conjugated_unlisted`); unresolved if unknown/ambiguous | `dust_region_rules.md` §4 |
| Contaminant classes | PC/lysoPC 86/104/125/184; phthalate 149/167; PEG 44.026 series; acylcarnitine 85 | `nomenclature_glossary.md` §Non-bile-acid contaminants |
| Bile alcohol | ring ladder without core pair + cargo; 133.1105 McLafferty ion is a bile-alcohol marker | `diagnostic_core_ions.md` §3; `hydroxylation_position_rules.md` §D |

## Step 2 — hydroxylation count, Step 4 — carbon count

| Rule | Threshold / action | Source |
|---|---|---|
| C24 pairs | 343/325 non · 341/323 mono · 339/321 di · 337/319 tri · 335/317 tetra · 333/315 penta | `diagnostic_core_ions.md` §1 |
| Ketone mimicry | each ketone reads as +1 OH; precursor 2 Da lighter than the true higher-OH compound; default prior **ketone (~90%)** — state as a prior | `diagnostic_core_ions.md` §1; `hydroxylation_position_rules.md` §E |
| Homolog shift | whole ladder shifts **∓14.0201 Da** per carbon (C23 = C24 − 14.0201) | `diagnostic_core_ions.md` §2 |
| Exact carbon-count queries | use the literal rows before the shift rule | `carbon_count_massql_table.md` |
| Nonhydroxy pair | rare — rule out a fully dehydrated higher-OH compound first | `diagnostic_core_ions.md` §4 |

## Step 3 — cargo

| Rule | Threshold / action | Source |
|---|---|---|
| Cargo ions | taurine **126.0225**; glycine 76.04 / 158; alanine 90; lysine 84/130; putrescine 172/128/154 — one input, not the boundary | `conjugate_fragments.md` §Amino-acid |
| Cargo list | `references/bile_acid_deltas.tsv` cargo rows (39) = the known cargos, every report; a cargo mass in no row is reasoned about openly (peptides, amines, sugars, acyl/esters, multi-unit, adducts/in-source losses) with formula, parity, fragments, `delta_lookup.py <mass>`, [NashDunn2024] | `SKILL.md` Step 3 "Cargos beyond the table"; `conjugate_fragments.md` §Cargos not in this table |
| `conjugated_unlisted` | no listed match; precursor − a core agreeing with the core pair / Step 0 ladder leaves ≥ 40 Da in no row with a C/H/N/O/S formula (≤ 3 mDa, RDBE ≥ 0) → `residual_candidates`; no hint → listed, class `unknown` | `dust_region_rules.md` §4 |
| `isobaric_with_free_acid` | a C/H/O cargo (acyl, hexose, glucuronide) = a free-acid composition; `ambiguous` when that acid is on the ladder; `preferred` is a record, not a call | `dust_region_rules.md` §4 |
| Amidate confirmation | fragment = precursor − free bile-acid mass | `conjugate_fragments.md` §Amino-acid |
| Parity | 0 or 2 N → odd nominal mass; 1 or 3 N → even; S does not change parity | `conjugate_fragments.md` §Parity |
| Sulfate / glucuronide | SO3H loss −79.96; glucuronide 113 ion; confirm by precursor arithmetic | `conjugate_fragments.md` §Sulfate |
| Free acid | no cargo ions → lower confidence by default; tri 355, di 357.2788 side-chain ions | `conjugate_fragments.md` §Free |
| Element set | fit unknown cargo with **C, H, N, O and S** (+ Na/K when the precursor carries the metal) | `stereochemistry_and_caveats.md` §2a; `SKILL.md` Step 0 B |
| Naming a cargo | needs **≥ 2 independent ions** (listed or not); one weak ion or a ladder residual alone → report the formula, identity `unresolved`; absent expected cargo ions count against the call | `SKILL.md` Step 3 cargo rules (b)–(c) |
| Oxygen on core or cargo | isobaric pairs (e.g. tetra-OH + Phe vs tri-OH + Tyr): a cargo ion carrying the extra O places it; otherwise state both | `SKILL.md` Step 2 |
| Sulfur near-miss | best CHNO off by **0.016–0.021 Da** → try S + CH4↔O3 (+0.0186), S↔O2 (−0.0178), S + H2O↔C3N (−0.0204); accept S if ≤0.005 Da and ≤20 ppm; never accept a CHNO cargo with a systematic error | `stereochemistry_and_caveats.md` §2a |
| Where is the S | precursor + cargo-retaining ions share the offset, cargo-free ions fit → S in cargo | `stereochemistry_and_caveats.md` §2a item 3 |
| ³⁴S | A+2 at **+1.9958**, ~4.5% per S, 0.011 Da below ¹³C₂ — corroboration only | `stereochemistry_and_caveats.md` §2a |
| Ammonium states | present / absent (informative?) / ambiguous / not assessable; NH₄⁺ partner at **+17.0265** | `dust_region_rules.md` §5 |
| Mobile phase | unstated → assume ammonium present, say so, do not ask; `no` → absence uninformative | `dust_region_rules.md` §5 item 4 |
| Rank candidates by ammonium | count free acidic groups on the whole molecule; absent + `unknown` → free-acid candidates **disfavoured**, blocked favoured (`tentative`); absent + `yes` → free acids **ruled out** (`probable` for "no free COOH"); present → reverse unless a shared group explains it | `dust_region_rules.md` §5a |
| Never name the blocking group from ammonium | pick among blocked candidates only with fragment evidence | `dust_region_rules.md` §5a item 5 |
| Consistency flags | absent + free COOH/sulfate/phosphate → flag; present + all blocked → flag; taurine without adduct → note only; never a tier change | `dust_region_rules.md` §5 item 5 |
| Isobaric cargos | e.g. C24 + Gly vs C23 + Ala — report together | `dust_region_rules.md` §4 |

## Step 5 — positions

| Rule | Threshold / action | Source |
|---|---|---|
| Tree | report the terminal bin; a `|` bin is an ambiguity set; cite FDR only if the bin was reached | `hydroxylation_position_rules.md` §B |
| Di tree | 339/321; monoketone if **161.132 > 95%**; 201.163 vs 211.147 branch | `hydroxylation_position_rules.md` §B |
| 201/211 | TCDCA (7α) ≈ 4:1; TDCA (12α) ≈ 1:2 | `hydroxylation_position_rules.md` §B |
| Tri tree | 105.07/107.086 and 199.148/209.132 separate monoketone; cholic (3,7α,12α) vs muricholic (3,6,7) split | `hydroxylation_position_rules.md` §B Trihydroxy |
| Unresolvable | C3 epimers; 3,12,16-(OH)3 vs monoketone (formula only) | `stereochemistry_and_caveats.md` §1b |
| 157/159/161 shape | 3α,7α: 159 ≈ 161; cholic: cluster 2 Da lower; 3α,12α: 161 dominates — heuristic, provisional | `hydroxylation_position_rules.md` §A |
| Fingerprint library | shape match **≤ tentative**; never above the tree; conflicts → Unresolved | `fragment_pattern_fingerprints.md` |
| 208.0635 | **> 30%** of base → unstable D-ring (15/16) | `hydroxylation_position_rules.md` §C |
| 213 vs 215 | 213 instead of 215 (201 weak, 199 present) → extra D-ring unsaturation | `hydroxylation_position_rules.md` §C–D |
| 209.1325 prominent | monohydroxy-diketo → OH + both ketones in A/B/C (`probable`); otherwise two extra A/B/C C=C (`tentative`); absent rules nothing out | `hydroxylation_position_rules.md` §D.1 |
| 309 big | 12-ketone | `hydroxylation_position_rules.md` §D |
| 145 + 309 both huge | Δ5 | `hydroxylation_position_rules.md` §D |
| 97/109/123 | 3-keto-Δ4 steroid A ring (not a bile acid check) | `hydroxylation_position_rules.md` §D |

## Steps 6–9 — stereo, validation, structure, library

| Rule | Threshold / action | Source |
|---|---|---|
| α/β | not resolvable by MS/MS except validated ratios; say so | `stereochemistry_and_caveats.md` §1 |
| RT order | same FILENAME only; corroboration only, never raises a tier | `stereochemistry_and_caveats.md` §1b |
| Evidence tolerance | within the rule's tolerance (typically **±0.01 Da / ±20 ppm**); 0.02–0.05 Da off = "possible, not confirmed" | `stereochemistry_and_caveats.md` §2 |
| Collision energy | dust always read; below NCE **44–45** add a caveat; lower a tier only if the dust evidence itself is thin | `stereochemistry_and_caveats.md` §4 |
| Negative mode | every positive-derived rule unvalidated; cap `tentative`; Step 0 core loss / cargo anion → `bile_acid_like_step0`; neither → `unresolved`, ask for positive-mode data | `stereochemistry_and_caveats.md` §6; `SKILL.md` Step 0 C |
| Library matches | hypotheses; compare after Steps 1–8; cosine never raises a tier; conflicts → Unresolved | `SKILL.md` Step 9 |
| Section 7 | host prior / expected producer / plausible route; diet missing for an atypical compound → say so, don't ask | `source_and_diet_context.md` §2–3 |
| Borderline tree ratio | within 10% of a bound → run `--engine both`, state the margin | `SKILL.md` §Fast path |
