# Stereochemistry, Validation Techniques, and Pitfalls

Read this file before finalizing any annotation — it covers what MS/MS **cannot** tell you, how to sanity-check evidence before using it, and documented failure modes. The single hardest constraint for this skill: **never present a stereochemical or positional call as confirmed when the evidence only supports "tentative."**

## 1. Alpha/beta stereochemistry — largely unresolved by MS/MS alone

Explicit admission from the specialist: "the dust tells you where the things are attached. It doesn't tell you... if it was alpha or beta." Full stereochemical resolution (e.g., 3α,7α,12α vs. 3β,7α,12α vs. 3α,7β,12α) generally requires paired reference standards for each epimer, most of which are unavailable. **[Specialist heuristic — Transcript-UCSDxx]**

Two weak, non-definitive clues exist:
- **Retention-time heuristic (chromatographic, not MS/MS)**: on the specialist's fixed 12-minute gradient method, β-epimers elute **faster** than the corresponding α-epimer; ketones also elute faster than the corresponding alcohol. "Beta is faster than alpha... not a guaranteed clue" — usable only as weak supporting evidence, and only if the query spectrum's acquisition used a comparable/known gradient. Do not apply this heuristic if the LC method is unknown or different.
- **Intensity-shift heuristic** (see `hydroxylation_position_rules.md` §A, e.g. "3β,12α shows the 161 peak slightly enhanced relative to 3α,12α") — explicitly labeled by the specialist as still being validated: "these are where I'm still learning. I don't have enough standards to prove all these things." A more granular, peak-by-peak version of this same heuristic — ranked fingerprint patterns per position/stereo combination — is in `references/fragment_pattern_fingerprints.md`; it carries the same "still learning" caveat and is capped at `tentative`.

**NMR, not MS/MS, is the stated gold standard** for unambiguous alpha/beta assignment. If a user needs definitive stereochemistry and only MS/MS data is available, say so plainly: MS/MS alone generally cannot resolve full stereochemistry, only the [Mohanty2026-AC] paper's specific validated ion-pair ratios (e.g., the 201/211 ratio separating 7α from 12α — see `hydroxylation_position_rules.md` §B) can distinguish *some* named regio/stereoisomer pairs, with a stated FDR.

## 1b. RT-order corroboration against the internal Orbitrap library — confirmatory only

This is a **different, narrower** use of retention time than the elution-speed heuristic above, and it does not relax the standing caveat in §5 ("retention time alone never identifies a compound"). It uses **[OrbitrapLibrary-RTOrder]** (`references/rt_order_reference.json`, looked up with `scripts/rt_order_context.py --filename <FILENAME> --rt <query_rt_min>`): a per-run (per-FILENAME), RT-sorted list of bile acids already identified in that same LC-MS run.

**The idea:** within one run, on one fixed gradient, already-identified compounds elute in a fixed order. If Steps 1–5's fragment evidence already points to a specific candidate identity for the query spectrum, and that candidate's expected position relative to two RT-neighbouring, already-identified library compounds from the *same run* is consistent with where the query spectrum's RT actually falls — e.g. the fragment evidence says "this looks like compound B", and compound B is chromatographically expected to elute between the run's compound A and compound C, and the query RT does fall between A's and C's RT in that same run — that consistency is **corroborating** evidence for the candidate. If it falls somewhere the candidate would not be expected (e.g., the fragment evidence's candidate should elute later in a homologous/hydroxylation series but the query RT is earlier than a less-hydroxylated neighbour), that is a **conflict** to surface, not to silently resolve either way.

**Hard limits — read before using this:**
- **Only within the same FILENAME/run.** RT is specific to one acquisition's gradient; comparing across different files/runs/methods is not valid (same restriction as §1's elution-speed heuristic). `rt_order_context.py` returns `run_not_in_library` for any FILENAME it has no entries for — do not substitute a different run's table as a stand-in.
- **Never the primary basis for an identity call.** This step runs *after* Steps 1–5 have already produced a candidate from fragment evidence, exactly like the library-reconciliation step (`SKILL.md` Step 9) never anchors on a name before the independent evidence is in. RT-order bracketing with no supporting fragment evidence is not reported as an identification.
- **Caps at the tier the fragment evidence already earned** — this step can keep a `tentative`/`probable` call at that tier by adding corroboration, or flag a conflict for the Unresolved section; it never raises a call to `confirmed`, and it never manufactures a tier on its own.
- **A near/exact RT match to a library entry is a *different* thing than bracketing** — `rt_order_context.py` reports this separately (`exact_or_near_match`) precisely so it isn't misread as an "in-between" case. Check first whether it is the *same feature* re-encountered (a real match, handled by Step 9's library-reconciliation logic) before treating it as RT-order corroboration.
- **The library entries themselves carry the specialist's own confidence flags** (`confirmed` vs `putative`, per `[OrbitrapLibrary-RTOrder]`) — a bracketing pair built from two `putative`, hedge-carrying entries is much weaker corroboration than one built from two `confirmed` entries, and this must be said explicitly when citing it.
- Report a bracketing result exactly the way `rt_order_context.py`'s `note` field frames it — as an observation about ordering, not as a verdict — and let the Section 9 decision-tree node's `verdict` (`pass`/`fail`/`neutral`) reflect whether it supported or conflicted with the fragment-based candidate.

**Known unresolvable cases** (state as "cannot determine" if a spectrum lands here, per [Mohanty2026-AC]):
- C3 epimers in both the cholic-acid and muricholic-acid trihydroxy branches.
- 3,12,16-(OH)3 vs. a trihydroxy-monoketone-with-one-OH — isobaric/co-eluting in fragmentation; only resolvable by exact molecular formula (2 Da neutral-loss difference), not by MS/MS fragment pattern.

## 2. Mass-defect / proton-counting validation (use before accepting ANY fragment as evidence)

The decimal portion of an exact mass is governed almost entirely by hydrogen count (H = 1.00785; C = 12.0000 exactly; O costs slightly less than a full integer, ≈15.9949). Along a homologous fragment series (e.g., the A-B-C-D ring ladder), the decimal should increase smoothly and roughly monotonically (~0.01–0.013 per added carbon/H2 step). **[Specialist heuristic — Transcript-UCSD8]**

- A fragment whose decimal is wildly inconsistent with its integer mass (implausible H count for its carbon count) should be flagged as **likely noise/instrument artifact** (column bleed — e.g. polydimethylsiloxane series, doubly-charged species, or simply off-target) — do not use it as annotation evidence.
- A fragment with **anomalously few protons relative to its mass** signals heteroatoms (S, N, multiple O) — this is how taurine (126.0225, few H for its mass) and glycine (76.04) are recognized as cargo fragments even before matching them to a specific table entry.
- **Outliers in the dust window** (a peak whose decimal fits no plausible formula, e.g. a fragment near ".6") are handled by `dust_region_rules.md` §4: excluded as a co-eluting leak when the precursor is an unconjugated bile acid, kept as a candidate cargo ion when the precursor is a conjugate.
- **Practical rule for this skill**: any candidate fragment assignment used as annotation evidence must match the observed m/z to within the tolerance stated for that rule (typically ±0.01 Da / ±20 ppm per the MassQL queries in `hydroxylation_position_rules.md` and `carbon_count_massql_table.md`) — "close is not close enough... it has to be exact." If a peak in the query spectrum is within ~0.02–0.05 Da of a candidate diagnostic ion but not within the stated tolerance, report it as "possible but not confirmed," not as a match.

## 2a. Sulfur near-miss check — a plausible CHNO formula that is "annoyingly off" *(expert interview, Oct 5 2026)*

**Why.** A sulfur atom can be mimicked by carbon, hydrogen and oxygen at the same nominal mass, but never exactly: "no matter how you juggle carbon, hydrogen, oxygen, you're not going to make this tiny difference up". In the case the expert described, an unknown cargo fitted a very plausible CHO formula (C5H6O2) but stayed off by a small, stubborn amount; the formula was rightly not accepted. A formula search that allowed sulfur (SIRIUS) gave an exact fit and a new structure, and the sulfur was in the cargo.

**Element set.** When assigning a formula to a cargo, a conjugate, an unexplained neutral loss, or a whole unknown precursor, search **C, H, N, O and S** (at least one S; consider SO3 / sulfate as a unit). A CHNO-only search is not enough. Existing sulfate guidance (SO3 loss −79.9568, negative-mode HSO4⁻ 97 / SO3⁻• 80) is unchanged — see `conjugate_fragments.md` §"Sulfate and glucuronide conjugates" and `literature_msms_rules.md` §2.4.

**The signature deltas** (monoisotopic masses: S 31.972071, O 15.994915, C 12, H 1.007825, N 14.003074; Δ = S-containing side − CHNO side):

| Swap at the same nominal mass | Nominal | Δ (Da) | Δ (ppm) at m/z 100 / 300 / 500 |
|---|---|---|---|
| **S + CH4 ↔ O3** — the swap the expert described ("sulfur = carbon, oxygen, four hydrogens") | 48 | **+0.0186** | 186 / 62 / 37 |
| **S ↔ O2** — the simplest swap | 32 | **−0.0178** | 178 / 59 / 36 |
| S + H2O ↔ C3N | 50 | −0.0204 | 204 / 68 / 41 |
| S ↔ H2NO | 32 | −0.0416 | 416 / 139 / 83 |
| S ↔ CH4O | 32 | −0.0541 | 541 / 180 / 108 |
| S ↔ N2H4 | 32 | −0.0654 | 654 / 218 / 131 |
| *SO3 ↔ HPO3 (phosphate — not CHNO, but a known sulfate look-alike)* | 80 | −0.0095 | 95 / 32 / 19 |

The expert's spoken figure (~0.0194) was a quick calculator estimate; use the computed values above. The delta is **fixed in Da**, so its ppm value falls as mass rises — always state the error in **both Da and ppm** (a 0.019 Da miss is 250 ppm at m/z 75 but 38 ppm at m/z 500).

**The check (apply in Step 3 and again in the Step-7 validation pass):**

1. **Trigger.** The best CHNO formula is chemically plausible but misses the measured mass by **0.016–0.021 Da** — too large for the rule tolerance (±0.01 Da / ±20 ppm), too small to be a different nominal formula. Do not call this "close enough".
2. **Recompute with sulfur**: apply S + CH4 ↔ O3 and S ↔ O2 (and S + H2O ↔ C3N) to the CHNO candidate, or rerun the formula search with S allowed. Prefer the S-containing formula when it fits within normal tolerance (≤ 0.005 Da, and well inside ±20 ppm) and is chemically sensible. `scripts/dust_region.py: sulfur_near_miss()` does this arithmetic.
3. **Consistency across ions — where is the sulfur?** If the precursor **and the larger cargo-retaining fragments** (side-chain-intact ions, [M+H−nH2O]+ series) are all shifted by the same small delta from their CHO values, while **cargo-free ions** (the dehydrated-core pair, dust-region ring ions) match normally, the sulfur is in the **cargo**. Report it that way. ("The bigger fragment numbers were off by the same small difference, because the cargo was still attached.") `scripts/dust_region.py: systematic_offset()` sorts ions into the two groups and reports the shared offset.
4. **Do not accept a plausible CHNO cargo that carries an unexplained systematic mass error.** Downgrade it (to `tentative` at most) and state the sulfur alternative explicitly, with both errors in Da and ppm, in the Section 4 cargo-evidence table (one row for the S formula, one for the CHNO formula).
5. **Parity is unaffected**: sulfur does not change the nitrogen odd/even rule (§3), so an S-bearing cargo can sit on an odd-mass fragment.

**³⁴S isotope corroboration** *(skill-side addition, not from the expert — grade as corroboration only)*. When MS1 is available, a sulfur atom gives an A+2 peak at **+1.9958 Da** (³⁴S − ³²S = 1.995796) at about **4.5% of the monoisotopic peak per S**. That sits **0.011 Da below** the ¹³C₂ peak (+2.0067) and 0.0085 Da below an ¹⁸O peak (+2.0042), so at Orbitrap resolution the ³⁴S line is a separate, nameable peak; its intensity alone is not diagnostic for large molecules, where ¹³C₂ is also several percent. Present at the right mass and roughly the right intensity → supports S; absent where the data could have shown it → weighs against S; no MS1 or insufficient resolution → not assessable. `scripts/dust_region.py: s34_check()` looks for it.

## 3. Odd/even mass-parity check

See `conjugate_fragments.md` §"Odd/even mass-parity nitrogen check" — apply this as an early screening step, and combine with the mass-defect check above before interpreting any even-mass peak as a real nitrogen-bearing conjugate signal rather than noise.

## 4. Collision-energy dependence

Diagnostic ions in this skill's reference files were characterized primarily at **NCE ~44–45 (ramped/stepped 20–60 eV)** on Orbitrap instruments [Mohanty2026-AC tested NCE 10–60; specialist's lab uses a ramp]. Too little collision energy under-fragments (loses "dust" detail entirely); too much destroys structural information ("if you went to 80, you would just get dust" — i.e., only the smallest, least-informative fragments survive). **Before applying position-level rules (`hydroxylation_position_rules.md`), check whether the query spectrum's acquisition collision energy is known and roughly comparable to this range; if it is very different (e.g., a single low fixed CE, or in-source CID), treat position-level calls as lower confidence and say so.**

**Lower collision energy never switches the dust region off** *(report reviewers, Oct 12 2026)*. Always evaluate the dust region (m/z 100–250), whatever the energy — including HCD 35 or any value below the NCE ≈ 44–45 at which the dust rules were characterised. Never skip it or mark it "not applicable" for that reason. At lower energy expect fewer and weaker dust ions and some shift in the intensity ratios; still count the ring ions, read the cluster shapes and report what is there, because it often still gives useful hints. State the collision energy next to every dust-based call. Lower energy is a **caveat, not a tier change**: lower a tier only when the dust evidence itself is thin (ion count close to the ≥ 7 threshold, a ratio close to its boundary, a key ion barely above noise). A sparse dust region at low energy is not, by itself, evidence that the molecule is not a bile acid.

## 5. Other documented pitfalls — do not assume any of the following

- **A peak "looking like a bile acid" (generic ring-fragment ladder present) does not guarantee it IS a bile acid** — other tetracyclic terpenoids (plant triterpenes) and non-bile-acid steroids (see the phenolic-A-ring estrogen markers 133.065/157.065/159.020 and the 3-keto-Δ4 markers 97.065/109.065/123.080 in `hydroxylation_position_rules.md` §D) share ring-derived fragment families. A confident bile-acid call still wants the specific core-pair (± cargo) combination (`diagnostic_core_ions.md`, `conjugate_fragments.md`). **Refinement ([Specialist heuristic — Revision-2026-09-21]):** when the core pair is missing, a dust region with ≥7 odd-mass ring ions can still support a *tentative* bile-acid-like call (`dust_region_rules.md` §3) — but never above `tentative`, and only after the bile-alcohol and non-bile-acid-steroid checks.
- **Bile alcohols mimic bile acids in the ring-ladder region but lack core-pair + cargo ions** — see `diagnostic_core_ions.md` §3.
- **Retention time alone never identifies a compound** — it is a supporting/orienting clue specific to a fixed gradient method, not proof, and large/overloaded peaks can visibly skew observed RT.
- **Closely-eluting near-identical peaks are not automatically in-source fragments of one another** — verify against a library and check reproducibility across multiple samples/replicates before concluding they are separate real compounds vs. artifacts.
- **Not every small/odd low-intensity peak is structurally meaningful** — some recurring low-intensity peaks are unexplained background/system artifacts and should not be over-interpreted, though they are rarely intense enough to affect the core diagnostic calls.
- **A missing expected diagnostic ion does not necessarily mean "not a bile acid"** without first checking the dust region (`dust_region_rules.md` §3) and the bile-alcohol and other adjacent-class reference tables (`diagnostic_core_ions.md` §3, `carbon_count_massql_table.md`'s C28-alcohol rows) — an unusual case in the transcripts was eventually matched to the bile-alcohol series after not fitting standard bile-acid tables. Only when the core pair *and* the dust both fail is the verdict "not consistent with anything we know about bile acids at the moment."
- **What is *not* seen can be informative** (absent ammonium adduct among co-eluting ions; absent dust ions when the pair is present) — but only when the data could have shown it. If there was no MS1/feature table to search, record "not assessable" and infer nothing. An unstated mobile phase is assumed to contain some ammonium (say so); only a mobile phase known to lack ammonium makes the absence meaningless (`dust_region_rules.md` §5).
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

**Step 0 exception (`SKILL.md` Step 0 C, [Benchmark201]):** two checks do not depend on the positive-mode rules and are run in negative mode by `scripts/core_loss_screen.py`: the dehydrated-core neutral loss (the loss is neutral, so it is adduct-agnostic) and the cargo anions taurine 124.0074 / glycine 74.0248. With either, the verdict is `bile_acid_like_step0`, `tentative` at most. With neither, it stays `unresolved`, and the user is asked whether positive-mode data exist.

