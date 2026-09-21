# Stereochemistry, Validation Techniques, and Pitfalls

Read this file before finalizing any annotation — it covers what MS/MS **cannot** tell you, how to sanity-check evidence before using it, and documented failure modes. The single hardest constraint for this skill: **never present a stereochemical or positional call as confirmed when the evidence only supports "tentative."**

## 1. Alpha/beta stereochemistry — largely unresolved by MS/MS alone

Explicit admission from the specialist: "the dust tells you where the things are attached. It doesn't tell you... if it was alpha or beta." Full stereochemical resolution (e.g., 3α,7α,12α vs. 3β,7α,12α vs. 3α,7β,12α) generally requires paired reference standards for each epimer, most of which are unavailable. **[Specialist heuristic — Transcript-UCSDxx]**

Two weak, non-definitive clues exist:
- **Retention-time heuristic (chromatographic, not MS/MS)**: on the specialist's fixed 12-minute gradient method, β-epimers elute **faster** than the corresponding α-epimer; ketones also elute faster than the corresponding alcohol. "Beta is faster than alpha... not a guaranteed clue" — usable only as weak supporting evidence, and only if the query spectrum's acquisition used a comparable/known gradient. Do not apply this heuristic if the LC method is unknown or different.
- **Intensity-shift heuristic** (see `hydroxylation_position_rules.md` §A, e.g. "3β,12α shows the 161 peak slightly enhanced relative to 3α,12α") — explicitly labeled by the specialist as still being validated: "these are where I'm still learning. I don't have enough standards to prove all these things."

**NMR, not MS/MS, is the stated gold standard** for unambiguous alpha/beta assignment. If a user needs definitive stereochemistry and only MS/MS data is available, say so plainly: MS/MS alone generally cannot resolve full stereochemistry, only the [Mohanty2026-AC] paper's specific validated ion-pair ratios (e.g., the 201/211 ratio separating 7α from 12α — see `hydroxylation_position_rules.md` §B) can distinguish *some* named regio/stereoisomer pairs, with a stated FDR.

**Known unresolvable cases** (state as "cannot determine" if a spectrum lands here, per [Mohanty2026-AC]):
- C3 epimers in both the cholic-acid and muricholic-acid trihydroxy branches.
- 3,12,16-(OH)3 vs. a trihydroxy-monoketone-with-one-OH — isobaric/co-eluting in fragmentation; only resolvable by exact molecular formula (2 Da neutral-loss difference), not by MS/MS fragment pattern.

## 2. Mass-defect / proton-counting validation (use before accepting ANY fragment as evidence)

The decimal portion of an exact mass is governed almost entirely by hydrogen count (H = 1.00785; C = 12.0000 exactly; O costs slightly less than a full integer, ≈15.9949). Along a homologous fragment series (e.g., the A-B-C-D ring ladder), the decimal should increase smoothly and roughly monotonically (~0.01–0.013 per added carbon/H2 step). **[Specialist heuristic — Transcript-UCSD8]**

- A fragment whose decimal is wildly inconsistent with its integer mass (implausible H count for its carbon count) should be flagged as **likely noise/instrument artifact** (column bleed — e.g. polydimethylsiloxane series, doubly-charged species, or simply off-target) — do not use it as annotation evidence.
- A fragment with **anomalously few protons relative to its mass** signals heteroatoms (S, N, multiple O) — this is how taurine (126.0225, few H for its mass) and glycine (76.04) are recognized as cargo fragments even before matching them to a specific table entry.
- **Outliers in the dust window** (a peak whose decimal fits no plausible formula, e.g. a fragment near ".6") are handled by `dust_region_rules.md` §4: excluded as a co-eluting leak when the precursor is an unconjugated bile acid, kept as a candidate cargo ion when the precursor is a conjugate.
- **Practical rule for this skill**: any candidate fragment assignment used as annotation evidence must match the observed m/z to within the tolerance stated for that rule (typically ±0.01 Da / ±20 ppm per the MassQL queries in `hydroxylation_position_rules.md` and `carbon_count_massql_table.md`) — "close is not close enough... it has to be exact." If a peak in the query spectrum is within ~0.02–0.05 Da of a candidate diagnostic ion but not within the stated tolerance, report it as "possible but not confirmed," not as a match.

## 3. Odd/even mass-parity check

See `conjugate_fragments.md` §"Odd/even mass-parity nitrogen check" — apply this as an early screening step, and combine with the mass-defect check above before interpreting any even-mass peak as a real nitrogen-bearing conjugate signal rather than noise.

## 4. Collision-energy dependence

Diagnostic ions in this skill's reference files were characterized primarily at **NCE ~44–45 (ramped/stepped 20–60 eV)** on Orbitrap instruments [Mohanty2026-AC tested NCE 10–60; specialist's lab uses a ramp]. Too little collision energy under-fragments (loses "dust" detail entirely); too much destroys structural information ("if you went to 80, you would just get dust" — i.e., only the smallest, least-informative fragments survive). **Before applying position-level rules (`hydroxylation_position_rules.md`), check whether the query spectrum's acquisition collision energy is known and roughly comparable to this range; if it is very different (e.g., a single low fixed CE, or in-source CID), treat position-level calls as lower confidence and say so.**

## 5. Other documented pitfalls — do not assume any of the following

- **A peak "looking like a bile acid" (generic ring-fragment ladder present) does not guarantee it IS a bile acid** — other tetracyclic terpenoids (plant triterpenes) and non-bile-acid steroids (see the phenolic-A-ring estrogen markers 133.065/157.065/159.020 and the 3-keto-Δ4 markers 97.065/109.065/123.080 in `hydroxylation_position_rules.md` §D) share ring-derived fragment families. A confident bile-acid call still wants the specific core-pair (± cargo) combination (`diagnostic_core_ions.md`, `conjugate_fragments.md`). **Refinement ([Specialist heuristic — Revision-2026-09-21]):** when the core pair is missing, a dust region with ≥7 odd-mass ring ions can still support a *tentative* bile-acid-like call (`dust_region_rules.md` §3) — but never above `tentative`, and only after the bile-alcohol and non-bile-acid-steroid checks.
- **Bile alcohols mimic bile acids in the ring-ladder region but lack core-pair + cargo ions** — see `diagnostic_core_ions.md` §3.
- **Retention time alone never identifies a compound** — it is a supporting/orienting clue specific to a fixed gradient method, not proof, and large/overloaded peaks can visibly skew observed RT.
- **Closely-eluting near-identical peaks are not automatically in-source fragments of one another** — verify against a library and check reproducibility across multiple samples/replicates before concluding they are separate real compounds vs. artifacts.
- **Not every small/odd low-intensity peak is structurally meaningful** — some recurring low-intensity peaks are unexplained background/system artifacts and should not be over-interpreted, though they are rarely intense enough to affect the core diagnostic calls.
- **A missing expected diagnostic ion does not necessarily mean "not a bile acid"** without first checking the dust region (`dust_region_rules.md` §3) and the bile-alcohol and other adjacent-class reference tables (`diagnostic_core_ions.md` §3, `carbon_count_massql_table.md`'s C28-alcohol rows) — an unusual case in the transcripts was eventually matched to the bile-alcohol series after not fitting standard bile-acid tables. Only when the core pair *and* the dust both fail is the verdict "not consistent with anything we know about bile acids at the moment."
- **What is *not* seen can be informative** (absent ammonium adduct among co-eluting ions; absent dust ions when the pair is present) — but only when the data could have shown it. If there was no MS1/feature table to search, or the mobile phase may lack ammonium, record "not assessable" and infer nothing (`dust_region_rules.md` §5).
- **Rules are built from specific species/samples and may not generalize** — reference libraries here are built predominantly from mammalian (and some avian/reptilian) samples; unusual/deep-branching taxa (frogs, ancient reptiles, cetaceans) have distinct, poorly characterized bile chemistries. "Frogs are a very different world from everybody else" — flag low confidence explicitly for such taxa if species context is known or suspected.
- **Substituents can suppress or redirect fragmentation energy**, so the *absence* or unexpected weakness of an expected diagnostic ion does not necessarily mean absence of that structural feature — e.g., polyamine conjugates or extra ring double bonds can steal energy from the core fragmentation pathway, weakening an otherwise-expected taurine 126 signal. Note this as a possible explanation before concluding a conjugate/motif is absent.
- **Grade every annotation by confidence, don't force a single answer.** The specialist's own notebook convention (see `nomenclature_glossary.md`) distinguishes confirmed-by-standard calls from tentative guesses — mirror that distinction in the output report (see `SKILL.md` §Output format) rather than presenting a best guess as definitive.

## 6. Polarity scope — most of these rules are positive-mode rules

**[Specialist heuristic — Revision-2026-09-21]:** most of the expert information behind this skill was gathered in **positive mode**. The remainder of the specialist's statement on negative mode was not recorded, so the safe reading is the narrow one: *the rules below were not derived or validated in negative mode.*

| Reference / rule family | Polarity it was built in | In negative mode |
|---|---|---|
| Dehydrated-core ion pairs (`diagnostic_core_ions.md` §1), carbon-count table, MassQL trees (`hydroxylation_position_rules.md` §B) | Positive (`[M+H]+`-derived; Orbitrap NCE ~45) | **Not applicable as written.** Do not apply silently. |
| 157/159/161 cluster, D-ring markers, other dust markers (`hydroxylation_position_rules.md` §A, C, D) | Positive | Not applicable as written. |
| Cargo ions (taurine 126.0225, glycine 76.04, …) (`conjugate_fragments.md`) | Positive | Different ions expected; only nominal-mass pointers exist (glycine 74, taurocholate 124 — `primary_literature_ms_data.md` §4). |
| Ammonium-adduct inference (`dust_region_rules.md` §5) | Positive | **Positive-only.** Negative analogue would be `[M−H]⁻` / formate / acetate adducts; no rule written. |
| Odd-mass rule for ring-derived ions (`dust_region_rules.md` §2) | Positive | Parity itself holds for even-electron ions of either charge (nitrogen rule) — *skill-side inference, not a sourced rule*. **Which** dust ions to expect in negative mode is unknown. |
| Session-note excerpts on negative mode (`assets/session-transcripts/*/curated_notes.md`) | Mixed | Unverified ASR/OCR excerpts (e.g. a "176 loss", "loss of 62"); pointers only, **not** promoted to rules. |

**Consequence for annotation:** when the input polarity is negative, the pre-pass still runs and reports what it finds, but (i) every positive-derived rule that fires is labelled "unvalidated in negative mode", (ii) the overall confidence is capped at `tentative`, and (iii) a bile-acid-consistency verdict of "not consistent" is worded as "no *positive-mode-derived* rule applies", not as a statement about the compound. If polarity is unknown and cannot be inferred, ask (`SKILL.md`, "When to ask the user").

