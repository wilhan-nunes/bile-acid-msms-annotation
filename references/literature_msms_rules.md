# Literature MS/MS Rules for Bile Acid Annotation

Rules taken from the peer-reviewed papers and the Hagey book in `Papers/`: diagnostic product ions, characteristic intensities and ratios, conjugate ("cargo") fragments and intact masses, and the differences between positive- and negative-mode acquisition. Every rule carries a source tag (defined in §9) and the acquisition context it was measured under (ionization, polarity, instrument, collision energy). **A rule is only valid under conditions comparable to its source.**

This file is **standalone**. It does not replace `diagnostic_core_ions.md` or `conjugate_fragments.md`, which are built mainly on the specialist notebook and transcripts. Where the two disagree, see §8.2. Report the disagreement; do not silently pick one.

**Scope decisions (set by the skill owner):**
- GC-MS/EI data on derivatized (TMS ether / methyl ester / acetonide) bile acids is **excluded**. It appears in the Hagey volumes, the manatee paper, and the 5-FU paper, but those fragments do not carry over to LC-MS/MS.
- Intensity information is recorded as **rules plus reported ratios** (base peak, dominant ion, isomer-discriminating ratios), with CE and instrument. Full per-compound intensity tables are not reproduced.

**Conventions.**
- "calc." = monoisotopic m/z computed for this file from the stated formula (electron mass included). It is an arithmetic cross-check, **not** a measured value.
- Values without "calc." are quoted exactly as the source reports them. Nominal values stay nominal where the source was unit resolution.
- "(−)" = negative-ion mode, "(+)" = positive-ion mode.
- n(OH) = number of hydroxyls on the core. Δ = loss of 2 H (a ketone **or** a C=C bond; MS cannot tell them apart [Hagey-Mammals]).

---

## 1. Choosing and reading the polarity

| Question | Negative mode (−) | Positive mode (+) | Source |
|---|---|---|---|
| Dominant precursor ion | [M−H]⁻ for free, glycine, taurine, sulfate and glucuronide conjugates; **[M−2H]²⁻** for double conjugates GBA-S and TBA-S | [M+H−nH₂O]⁺ (n = number of OH) for free/G/T; **[M+H−nH₂O−SO₃]⁺** for sulfates; **[M+H−nH₂O−GlcA]⁺** (= −176) for glucuronides; [M+H]⁺ or [M+NH₄]⁺ dominant less often, especially for oxidized (keto) BAs | [Ma2022-AC] (QE HF-X) |
| Ionization efficiency | Generally higher | Generally lower but acceptable, especially for conjugates. Amino-acid conjugates of Arg, His and Lys give stronger [M+H]⁺ than [M−H]⁻ | [Ma2022-AC], [Ma2023-Analyst] |
| Information content | **Conjugates:** the spectrum is dominated by cargo ions (74; 80/107/124; 97; [AA−H]⁻) and says little about the nucleus. **Free BAs:** only H₂O loss unless a 12-OH is present (§2.1) | Rich core (ring) fragmentation for free and conjugated BAs. Conjugate spectra ≈ free-BA spectrum plus cargo ion (§3.4) | [Mano2006-JPBA], [Lan2016-AC], [Ma2022-AC], [Qiao2012-Steroids] |
| Isomer (OH position/stereo) discrimination | Possible for **unconjugated** BAs (12-OH pathway, CA stereoisomers, 3,6,7-triOH dehydrogenation). **Not** possible for conjugates by MS/MS alone | Possible for **amidated** BAs via low-intensity ion ratios (145/159; 201/211; MassQL tree). Not developed for unconjugated BAs | [Lan2016-AC], [Ma2022-AC], [Mohanty2026-AC] |
| Fragment variety vs intensity (DCA, IT-MS) | (−)ESI gives the **highest fragment intensity** | (+)APCI gives the **greatest variety** of fragments. Order of variety: (+)APCI > (+)ESI > (−)APCI > (−)ESI. Order of intensity: (−)ESI > (+)APCI > (−)APCI > (+)ESI | [Qiao2012-Steroids] |
| Repository mining | — | >90% of GNPS/MassIVE data is (+). The Mohanty MassQL resources were built from (+) Orbitrap data only | [Mohanty2024-Cell] |

**Recommended practice.** Acquire both polarities when possible and use them together. BAFinder confidence levels: L1 = library match in both polarities; L2 = (+) library match plus (−) diagnostic ions; L3 = G/T conjugate that matches only after removing m/z 76/126 in (+); L4 = (−) only [Ma2022-AC]. Positive-mode MS2 was the only way to separate isomeric conjugates of amine acids (e.g. Val vs 5-aminovaleric acid) [Garcia2025-JAFC] and a 1O1OH-G-glucuronide from a 2O1OH-G-hexoside [Ma2022-AC].

**Mobile-phase and additive effects on (−) signal** [Mano2006-JPBA] (QSTAR XL, infusion):
- NH₄OAc (20 mM) raised all BA signals 1.5–5× vs water/MeOH, most for unconjugated BAs.
- TFA (20 mM) abolished [M−H]⁻ of unconjugated BAs, lowered glycine conjugates and **raised** taurine conjugates.
- 12-OH BAs (CA, DCA) gave 2.5× higher [M−H]⁻ in 20 mM formic acid, attributed to intramolecular H-bonding of 12-OH with the C-24 carboxyl.

**Adduct polarity split** [Qiao2012-Steroids] (with ammonium acetate):
- [M+NH₄]⁺ was seen mainly for conjugated BAs and for **12α-OH free BAs** (CA, DCA).
- [M+CH₃COO]⁻ / [M+HCOO]⁻ were seen **only for free BAs without 12α-OH** (CDCA, UDCA, HDCA, LCA).
- Consistent with this, a QqQ method monitored CDCA/UDCA/HDCA as [M+CH₃COO]⁻ 451.3 → 391.3 and → 59 (acetate), and LCA as 435.3 → 375.2 / 59, while CA and DCA were monitored as [M−H]⁻ [Garcia2025-JAFC].

---

## 2. Negative-mode (−) rules

### 2.1 Unconjugated bile acids

**General behaviour.**
- Unconjugated BAs are very stable and give few or no product ions at low energy [Mano2006-JPBA], [Eckers1990-RCM].
- Quantitative MRM methods therefore use the pseudo-transition precursor → precursor (e.g. 391.3 → 391.3) [Ulaszewska2019-JPBA], [Lan2016-AC].
- Approximately 90–95% of unconjugated [M−H]⁻ dissociates at CE 40 V (Xevo G2S QTOF) [Lan2016-AC].

**Rule 2.1-A — the 12-OH switch** [Lan2016-AC] (QTOF, CE 40 V; isotope-labelled standards), confirmed by [Eckers1990-RCM] (thermospray TSQ 30 eV and FAB-MS/MS) and [Qiao2012-Steroids]:
- **Without 12-OH** (LCA, CDCA, UDCA, HDCA, HCA, MCAs): the only products are dehydration ([M−H−H₂O]⁻, [M−H−2H₂O]⁻), plus dehydrogenation for 3,6,7-triOH. Monohydroxy LCA, isoLCA and alloLCA show **no** dehydrated product at all.
- **With 12-OH** (DCA, isoDCA, CA, and every 12-hydroxycholanic stereoisomer):
  - Loss of **HCOOH (= H₂O + CO, 46.0055)**, **CO₂ (43.9898)** and CO, plus combined losses, demethylation and dehydrogenation.
  - Mechanism: the carboxylate side chain rotates and a proton transfers between the 12-OH and the C-24 carboxyl. ¹³C-24 and ¹⁸O₂ labels show that C-24 and its oxygens are lost.
  - The mechanism does not depend on 12α vs 12β stereochemistry. In MassBank orifice-CID spectra, all four 12-hydroxycholanic stereoisomers show [M−H−CO₂]⁻ 331.30 and [M−H−H₂O−CO]⁻ 329.28, while the 3- and 7-hydroxy isomers do not.

| Compound ([M−H]⁻, calc.) | Diagnostic product ions reported | Source |
|---|---|---|
| DCA 391.2854 | 373 (−H₂O), 355 (−2H₂O), **345 [M−H−HCOOH]⁻**, 327 [M−H−HCOOH−H₂O]⁻ | [Eckers1990-RCM] |
| DCA | Measured: 355.2640 (−2H₂O), 347.2944 (−CO₂), **345.2791** (−H₂O−CO), 343.2634 (−H₂O−CO−H₂), 329.2832 (−H₂O−CO₂) | [Lan2016-AC] |
| DCA, IT-MS | No adduct and no H₂O loss in full scan; MS/MS gives [M−H−CO₂]⁻ and [M−H−CH₂O₂]⁻ | [Qiao2012-Steroids] |
| CA 407.2803 | 389, 371, 353 (−H₂O ×1–3), **343 [M−H−H₂O−HCOOH]⁻** | [Eckers1990-RCM], [Lemonde1999-RCM] |
| CA | Major [M−H−H₂O−CH₂O₂]⁻ (343), [M−H−2H₂O−CO]⁻ and [M−H−H₂O−CO₂]⁻. **Ring cleavages at m/z 180–300**: most diagnostic **[C₁₉H₂₉O₂]⁻ m/z 289.2166** (A-ring cleavage A1,10–3,4; calc. 289.2173). Also [C₁₆H₂₇O₂]⁻ 251.2 (B5,6–9,10), [C₁₅H₂₁O₂]⁻, [C₁₃H₂₃O]⁻, [C₁₄H₂₁O]⁻ | [Lan2016-AC] |
| CA (LSIMS, low-energy CID) | 343 (−HCOOH + dehydration), 289 (side-chain loss + dehydrations), 251 (ring fragment "B3") | [Lemonde1999-RCM] |
| HCA 407 (3α,6α,7α) | Only 389 (water loss). No HCOOH loss, which distinguishes it from CA | [Eckers1990-RCM] |
| 12-hydroxycholanic acids 375 | [M−H−CO₂]⁻ 331.30, [M−H−H₂O−CO]⁻ 329.28 (MassBank, JEOL TOF, orifice −150 V) | [Lan2016-AC] Table S2 |

**Rule 2.1-B — dihydroxy isomers at [M−H]⁻ 391** [Qiao2012-Steroids] (LCQ ion trap, CE 32% and 42%):

| Isomer | Behaviour |
|---|---|
| CDCA (3α,7α) | Loses H₂O first; **no further fragments** at CE 42% |
| UDCA (3α,7β) | H₂O loss, then abundant [M−H−CH₂O₂]⁻ and [M−H−H₂O−CH₂O]⁻ |
| DCA (3α,12α) | No adduct or H₂O loss in full scan; MS/MS gives [M−H−CO₂]⁻ and [M−H−CH₂O₂]⁻ |
| HDCA (3α,6α) | NH₃ adducts [M−H+17]⁻ and [M−H+34]⁻ in MS1 (ion trap only, not seen on TOF). At 42%, dominated by [M−H−H₂O]⁻, which then loses CH₂O₂ or a second H₂O |

In contrast, on a thermospray triple quad, CDCA, HDCA and UDCA all gave **only 373** [Eckers1990-RCM]. The Qiao distinctions come from an ion trap at stepped CE and should not be expected on every instrument.

**Rule 2.1-C — 6-OH and 7-OH dehydrate more readily than 3-OH, regardless of stereochemistry** [Lan2016-AC]. UDCA-D₄ (2,2,4,4-D₄) loses H₂O, not HDO, so the lost water comes from 7β-OH.

**Rule 2.1-D — 3,6,7-trihydroxy (muricholic/hyocholic) dehydrogenation** [Lan2016-AC]:
- HCA, αMCA, βMCA and ωMCA show **dehydrogenation** (−H₂) in addition to dehydration.
- αMCA and ωMCA (**trans** 6,7-diOH: 6α,7β or 6β,7α) dehydrogenate more and also give [M−H−H₂−CH₂O]⁻ (ωMCA measured 375.2553; calc. 375.2540).
- In MRM, αMCA was monitored at 407.3 → 387.3 (consistent with −H₂O−H₂), βMCA at 407.3 → 371.2 (−2H₂O) and HCA at 407.3 → 389.3 (−H₂O) [Ulaszewska2019-JPBA].

**Rule 2.1-E — cholic-acid stereoisomers are distinguishable in (−)** [Lan2016-AC]:
- **βCA (3β):** the 3β-OH does not change the pattern (βCA ≈ CA).
- **UCA (7β):** m/z 289.2 much weaker; **251.2 absent**; new **[C₁₇H₂₁O]⁻ m/z 241.2**.
- **ACA (allo, 5α):** the 7α-OH is not dehydrated first, so **[M−H−H₂O−CO]⁻ m/z 361.3** replaces [M−H−2H₂O−CO]⁻ 343.3 as the major ion. ACA also gives extra ring ions **[C₂₁H₃₃O₂]⁻ 317.2** and **[C₂₀H₃₁O₂]⁻ 303.2**.
- The BAFinder study likewise separated CA vs UCA and HCA vs αMCA vs ωMCA in (−) [Ma2022-AC]. Apart from these, most isomers could only be separated by RT.
- Worked example: βUCA (3β,7β,12α) in NASH urine was identified from its UCA-like spectrum plus earlier RT, then confirmed with a synthetic standard [Lan2016-AC].

**Rule 2.1-F — oxo (keto) free BAs** ([M−H]⁻ 389.2697 calc. for oxo-monohydroxy):

| Compound | Reported (−) product ions | Source |
|---|---|---|
| 7-oxoLCA | 389.2722 → 345.2808 (−CO₂), 343.2657 (−HCOOH); CE 40 | [Garcia2025-JAFC] |
| 3-oxoCDCA (as named in source) | 389.2708 → 345.2813, 343.2664, **371.2643 (−H₂O)**; CE 40 | [Garcia2025-JAFC] |
| 3-oxo-5β-cholanoic / 7-oxo-5β-cholanoic | 373.27 → 355.26 (−H₂O); CE 30 | [Garcia2025-JAFC] |
| 5 keto-LCA isomers (6-, 7-, 12-oxo + 2 unknowns) | Shared fragments 327.2546, 343.2643, 345.2440, 371.2637 (LTQ-Orbitrap, CE 35). Two of these values do not match any formula (see §8.3) | [Ulaszewska2019-JPBA] |
| QqQ MRM qualifiers | 6-KLCA 389.3 → **327.3**; 7-KLCA and 12-KLCA 389.3 → **343.3** | [Ulaszewska2019-JPBA] |

**Reported free-BA MRM transitions (−)** (Sciex 5500; the qualifier listed is the second most intense transition) [Ulaszewska2019-JPBA]:
- LCA 375.3 → 357.3
- MuroCA, UDCA, HDCA, CDCA 391.3 → 373.3
- DCA 391.2 → 345.2
- CA 407.3 → 345.3
- UCA, ACA 407.3 → 343.3
- Dehydrocholic 401.2 → 331.2
- "7-dehydroCA" 405.3 → 289.2

Cholate was also monitored as 407 → 343 [Sfakianos2002-JBC].

### 2.2 Glycine conjugates (−)

| Rule | Detail | Source |
|---|---|---|
| Cargo ion | **m/z 74** = NH₂CH₂COO⁻ (calc. 74.0248). It is the strongest transition, used as the MRM quantifier (CE ≈ −66 to −73 V on a Sciex 5500) | [Mano2006-JPBA], [Qiao2012-Steroids], [Ulaszewska2019-JPBA], [Lan2016-AC] |
| Second pathway | Loss of CO₂ ([M−H−44]⁻), then loss of an N-methyl radical / dehydrogenation. Nucleus dehydration follows side-chain cleavage | [Lan2016-AC] |
| Nucleus-dependent qualifiers | **GDCA 448.3 → 404.3 (−CO₂ only)**, whereas **GCDCA, GUDCA and GHDCA 448.3 → 386.3 (−CO₂−H₂O)**; GLCA 432.3 → 388.3 (−CO₂); GCA and GHCA 464.3 → 402.2 / 446.2 | [Ulaszewska2019-JPBA]; exact (IT-TOF): GLCA [M−CO₂]⁻ 388.3206, GDCA [M−CO₂−H₂O]⁻ 386.3043, GCA [M−H₂O]⁻ 446.2888, [M−CO₂]⁻ 402.3021 [Qiao2012-Steroids] |
| **Intensity rule: 12-OH and extra OH suppress m/z 74** | m/z 74 relative intensity (% of precursor, QSTAR, CE 40 eV): GLCA **84.15** > GUDCA 58.68 ≈ GCDCA 56.97 > GDCA 43.79 > GCA **33.68**. Explained by 12-OH H-bonding to the side chain | [Mano2006-JPBA] |
| Collision energy | Dissociation window 20–40 V; ~90–95% dissociated at 30 V (Xevo QTOF) | [Lan2016-AC] |
| Structural information | Charge stays on glycine, so the spectrum gives almost no ring or side-chain information. Deconjugate (or use + mode) to characterize the core | [Lemonde1999-RCM], [Lan2016-AC] |

### 2.3 Taurine conjugates (−)

| Rule | Detail | Source |
|---|---|---|
| Cargo ions | **m/z 80** (SO₃⁻•, calc. 79.9574), **m/z 107** (CH₂=CHSO₃⁻, calc. 106.9808), **m/z 124** (NH₂CH₂CH₂SO₃⁻, calc. 124.0074). BAFinder lists the middle ion as "106" (calc. 106.98, i.e. nominal 107) | [Mano2006-JPBA], [Lan2016-AC], [Ma2022-AC] |
| **Needs high CE** | Dissociation window 40–60 V; ~90–95% dissociated at 60 V (QTOF). QqQ transitions to m/z 80 use CE ≈ −120 to −130 V; to m/z 124 about −60 to −85 V. Quantifier is often precursor → precursor | [Lan2016-AC], [Ulaszewska2019-JPBA] |
| **Intensity rule: 124/80 ratio higher with 12-OH** | Relative intensities 80 / 107 / 124 (% of precursor, QSTAR, CE 65 eV): TLCA 39.02 / 19.70 / 16.28; TUDCA 29.49 / 14.07 / 13.87; TCDCA 23.60 / 11.86 / 11.86; TDCA 25.14 / 15.46 / 18.95; TCA 15.35 / 10.22 / 13.83. m/z 80 is the most intense, about 2× 107 and 124 for TCDCA, TUDCA and TLCA. The source states that for TCA and TDCA "the intensity ratio of the product ion at m/z 124 was greater than that at m/z 80", but the table shows 124 < 80 for both. Read this as a **higher 124/80 ratio**: from the table, 0.90 (TCA) and 0.75 (TDCA) vs 0.42–0.50 (TLCA, TUDCA, TCDCA). 12-OH also suppresses m/z 80 formation | [Mano2006-JPBA] |
| Structural information | Cargo signals swamp nucleus fragmentation. Analyse the deconjugated form for the core | [Lan2016-AC] |
| C27 taurine conjugates | Taurine daughter m/z 124 confirmed C27 taurine amidates (e.g. [M−H]⁻ 572.3257, 556.3287) | [Hagey-Birds] |
| C27 side-chain position (low-energy CID, LSIMS) | Tauro-THCA shows side-chain backbone cleavages S1–S10. In the 25-hydroxylated isomer, S2–S4 are **absent**, S1 and S5 shift **+16**, S6–S10 keep the same mass, and S6/S7 are more abundant (S6 +1 Da). This separates side-chain from nuclear hydroxylation (peroxisomal disorder diagnosis). Tauro-tetrahydroxy C27 marker at m/z 572 | [Lemonde1999-RCM] |
| Thermospray caveat | Taurine conjugates were unstable in the thermospray source: weak or absent [M−H]⁻, with ions at the free-acid mass (e.g. 375 from TLCA, 389 from TCA). An old-source artifact, but a reminder that in-source deconjugation can mimic free BAs | [Eckers1990-RCM] |

### 2.4 Sulfates (−)

| Rule | Detail | Source |
|---|---|---|
| Cargo ions | **HSO₄⁻ m/z 97** (calc. 96.9601) and **SO₃⁻• m/z 80** (calc. 79.9574). MRM: LCA-3S 455.2 → 96.9 (CE −50) and → 80 (CE −122); CA-7S 487.2 → 79.9 (CE −130) and → 97.1 (CE −36); DCA-sulfate 471.3 → 96.8 and → 391.3 | [Ulaszewska2019-JPBA] |
| **Neutral loss of 80 (SO₃)** | G/T-sulfates lose SO₃ first: GCDCA-3S 528.2 → 448.3 (Orbitrap: 528.26 → **448.3068** "first main fragment"); TLCA-3S 562.2 → 482.1; TCA-3S 594.2 → 514.2 → 80 / 123.9. A neutral-loss-80 scan found new G-diOH-sulfate isomers | [Ulaszewska2019-JPBA] |
| Double conjugates | GBA-S and TBA-S ionize mainly as **[M−2H]²⁻** | [Ma2022-AC] |
| Sulfated free BA ([M−2H]²⁻) | Odd "half masses" at m/z 235 and 243 were assigned as doubly charged C24(OH)₂-SO₄ and C24(OH)₃-SO₄ (calc. 235.1175, 243.1149) | [Hagey-Mammals] (fossa) |
| Bile alcohol sulfates | [M−H]⁻ gives a prominent **m/z 97** (e.g. C27ol(OH)₄-SO₄ 515 → 97). Hagey used "parents of 97" precursor scans to find bile alcohol sulfates hidden under bile acids | [Hagey-Mammals], [Hagey-Reptiles] |
| Structural fragments at low energy | 3-sulfates give informative ring and side-chain fragments at low energy (unlike G conjugates). GLCA-3S [M−H]⁻ 512 shows [M−80]⁻ and [M−80−44/46]⁻ plus ring fragments. For 3β,7α-diOH-5-cholenoic-3S (469) vs 3β-OH-5-cholenoic-3S (453), ring fragments shift +16 from "B3" onward | [Lemonde1999-RCM] |
| Position of sulfate (high-energy CID) | 3-sulfates give mainly HSO₄⁻; 17-sulfates give both SO₄⁻• and HSO₄⁻ (steroid sulfates, 8 keV FAB-CID; **not** low-energy) | [Tomer1988-BEMS] |

### 2.5 Glucuronides (−)

| Rule | Detail | Source |
|---|---|---|
| **Neutral loss of 176 (C₆H₈O₆, calc. 176.0321)** | diOH-BA-glucuronide 567.3 → 391.2 (CE −58) and → 75.1 (CE −80); four isomers found by an NL-176 scan (the text also says "175 Da") | [Ulaszewska2019-JPBA], [Ma2022-AC] |
| **Position of the glucuronide changes the NL-176 intensity** | [M−H−176]⁻ is **43%** of base peak for CDCA-**24**-GlcA vs **6%** for CDCA-**3**-GlcA (QE HF-X, NCE 60) | [Ma2022-AC] |
| No GlcA fragment ion | Glucuronides lack a diagnostic GlcA product ion in (−). This is why 1O1OH-GBA-GlcA and 2O1OH-GBA-Hex could not be separated in (−) | [Ma2022-AC] |
| High-energy CID only | Steroid glucuronides: m/z 113 and 86 (~15–18%), m/z 191 (glucuronate, H transferred to steroid); m/z 193 only for 21-glucuronides; NL 206 (CH₂O + Gluc) only for 21-glucuronides with 17-OH (8 keV FAB-CID, steroids, not bile acids) | [Tomer1988-BEMS] |

### 2.6 Other amino-acid and amine conjugates (−)

**Rule:** the product spectrum is dominated by the deprotonated amine/amino acid **[AA−H]⁻**, largely **independent of the BA core**. Cysteine is the exception: its fragmentation depends on the core [Ma2023-Analyst] (QE HF-X, NCE 60, synthetic LCA/DCA/CA conjugates). This is how new conjugates were screened: precursor m/z plus an [AA−H]⁻ product in (−) plus [AA+H]⁺ and core fragments in (+) [Ma2023-Analyst].

| Conjugate | (−) product ions reported (nominal) [Ma2023-Analyst] | [AA−H]⁻ calc. |
|---|---|---|
| Ala | 88 | 88.0404 |
| Val | 116 (measured 116.0717) [Garcia2025-JAFC] | 116.0717 |
| Leu / Ile | 130 (measured 130.0873). **Leu and Ile are indistinguishable** | 130.0874 |
| Lys | 145 | 145.0983 |
| Met | 148 | 148.0438 |
| Pro | 114 | 114.0561 |
| Arg | 131 (AA − CH₂N₂) | — |
| Thr | 74 (AA − C₂H₄O) | — |
| Ser | 104; 74 (AA − CH₂O) | 104.0353 |
| Phe | 164; 147 (−NH₃); 72 (AA − C₇H₈) | 164.0717 |
| Asp | 115 (−NH₃); 88 (−CO₂); 71 (−NH₃−CO₂) | — |
| Glu | 146; 128 (−H₂O); 102 (−CO₂); 84 (AA − CH₂O₃) | 146.0459 |
| His | 154; 137; 110; 93 | 154.0622 |
| Asn | 131; 114; 113 (−H₂O); 96 (−H₂O−NH₃); 70 | 131.0462 |
| Gln | 145; 128; 127; 109; 101; 84 | 145.0619 |
| Trp | 203; 159; 142; 116; 74; 72 | 203.0826 |
| Tyr | 180; 163; 119; 107; 93; 74; 72 | 180.0666 |
| Aminobutyric acid (2- or 4-) | 102 (measured 102.0560) | 102.0561 |

- **Nominal-mass traps.** Lys and Gln both give nominal 145 (calc. 145.0983 vs 145.0619, resolvable at high resolution). Thr, Ser, Trp and Tyr all give a **nominal m/z 74**, which is isobaric with glycinate 74.0248, so confirm with the other listed ions.
- **Isomer blindness in (−).** Val vs 5-aminovaleric acid, 2- vs 4-aminobutyric acid, and amide vs ester linkage give **identical (−) spectra**. Use (+) (§3.3) [Garcia2025-JAFC]. β-Ala vs Ala and D- vs L-Glu conjugates share spectra and differ only by RT [Ma2023-Analyst].
- Val-LCA also shows [M−H−CO₂]⁻ (430.3670) [Garcia2025-JAFC].
- Dipeptide conjugates show the constituent amino-acid ion: D-Ala-D-Ala → **88**; Lys(iso)-Gly → **145** [Ma2023-Analyst].

### 2.7 Adducts, in-source ions and multiply charged ions (−)

- **Formate/acetate adducts** [M+HCOO]⁻ / [M+CH₃COO]⁻ (+46 / +60) form mainly on non-12-OH free BAs (§1). Primary BA amides (–CONH₂) deprotonate poorly and appear **only as adducts**: cholanamide [M−H+60]⁻ 466 (acetic acid mobile phase); DCA- and CDCA-amides [M−H+46]⁻ 436 (formic acid) [King2000-ABB]. **Nominal 466 is therefore both the cholanamide acetate adduct in (−) and GCA [M+H]⁺ in (+).**
- **[M−H+17]⁻ and [M−H+34]⁻** (NH₃ solvation) were seen on an ion trap but not on a TOF [Qiao2012-Steroids].
- **Sodium salts** [M−2H+Na]⁻ = [M−H]⁻ + 22: T-diOH 520, T-triOH 536, G-diOH 470 [Hagey-Mammals]; 536 and 553 [Hagey-Fishes]. **NaCl clusters** appear at +58 (e.g. 598 = 540 + NaCl, 614 = 556 + NaCl) [Hagey-Reptiles]. Disulfate + Na: 601, 617 [Hagey-Fishes].
- **Doubly charged [M−2H]²⁻:** hagfish C27ol(OH)₂/₃/₄ disulfates at m/z 281/289/297 (calc. 281.1323, 289.1297, 297.1272) [Hagey-Fishes]; see also §2.4.
- **Rare adduct:** GCDCA [M+HAc+Na−2H]⁻ 530.311 was found by GNPS and missed by BAFinder [Ma2022-AC].
- **Precursor-ion scans** used for class screening (nanoESI QqQ): parents of **74** (glycine conjugates, "specific for the loss of glycine"), parents of **124** (taurine; also showed Δ1–Δ3 oxidized taurine conjugates still amidated), parents of **97** (sulfates) [Hagey-Mammals], [Hagey-Birds], [Hagey-Reptiles].

---

## 3. Positive-mode (+) rules

### 3.1 Ion forms

- Free, glycine and taurine BAs: dominant **[M+H−nH₂O]⁺** where n = number of OH. For CA, DCA and LCA under APCI this is m/z **355, 357, 359** [Qiao2012-Steroids], [Ma2022-AC].
- Sulfates: **[M+H−nH₂O−SO₃]⁺**. Glucuronides: **[M+H−nH₂O−GlcA]⁺**. [M+H]⁺ / [M+NH₄]⁺ dominate less often, mostly for oxidized (keto) BAs [Ma2022-AC].
- Conjugated BAs also show [M+H−H₂O]⁺ and [M+NH₄]⁺ [Qiao2012-Steroids]. Non-G/T amino-acid conjugates give [M+H]⁺ as the most abundant ion, with water-loss ions [Ma2023-Analyst].
- Glucuronides under high-energy CID: [M+H−176]⁺ (loss of C₆H₈O₆), then −H₂O, plus m/z 177 (C₆H₉O₆⁺). 5β isomers give more −176 and subsequent water loss than 5α [Tomer1988-BEMS].

### 3.2 Dehydrated-core ion pairs (hydroxylation class)

**Rule** [Mohanty2024-Cell]:
- For tri-hydroxylated BAs, **m/z 337.2526 and 319.2429** are the "completely dehydrated and deconjugated" core. They appear at low and high NCE and in both conjugated and unconjugated BAs.
- Di-hydroxylated BAs give **339.27 / 321.26** (+2 Da).
- Queries were built for 0–5 OH classes. Stage-1 query (tri-OH): `MS2PROD=337.25:TOLERANCEMZ=0.01:INTENSITYPERCENT=5 AND MS2PROD=319.24:TOLERANCEMZ=0.01:INTENSITYPERCENT=5`. FDR against 582,966 non-BA reference spectra was **0.27%**.
- The 0-, 1-, 4- and 5-OH query ions are in that paper's Table S1, which is not part of the extracted text. The values below for those classes are calc. by the same formula series.

| n(OH) on C24 core | Pair (calc.) | Formulas |
|---|---|---|
| 0 | 343.2995 / 325.2890 | C₂₄H₃₉O⁺ / C₂₄H₃₇⁺ |
| 1 | 341.2839 / 323.2733 | C₂₄H₃₇O⁺ / C₂₄H₃₅⁺ |
| 2 | 339.2682 / 321.2577 | C₂₄H₃₅O⁺ / C₂₄H₃₃⁺ |
| 3 | 337.2526 / 319.2420 | C₂₄H₃₃O⁺ / C₂₄H₃₁⁺ |
| 4 | 335.2369 / 317.2264 | C₂₄H₃₁O⁺ / C₂₄H₂₉⁺ |
| 5 | 333.2213 / 315.2107 | C₂₄H₂₉O⁺ / C₂₄H₂₇⁺ |

- **Collision energy:** collect at **NCE < 45** on an Orbitrap, because the diagnostic core-ion intensities drop above that [Mohanty2024-Cell].
- **Non-BA steroids and lipids** can match BA spectra with cosine > 0.7 but **lack** these low-intensity diagnostic ions. Requiring the pair removes them [Mohanty2026-AC].
- The LCA-core MCBAs (Leu/Val/aminovaleric/aminobutyric-LCA) showed **341.28 / 323.27** [Garcia2025-JAFC]. A primary amide of CA (cholanamide, [M+H]⁺ 408) showed 372 (−2H₂O), 354 (−3H₂O), **337, 319** [King2000-ABB]. The source labels 337/319 as A-ring losses, but the masses coincide with the tri-OH core pair.

**Ketone mimicry — a ketone counts like an OH in the dehydration series** [Ma2022-AC] (dot products of spectra):
- 1O-BA [M+H−H₂O]⁺ ≈ 2OH-BA [M+H−2H₂O]⁺ (927)
- 1O1OH-BA [M+H−2H₂O]⁺ ≈ 3OH-BA [M+H−3H₂O]⁺ (835)
- 1O2OH-BA [M+H−3H₂O]⁺ ≈ 4OH-BA [M+H−4H₂O]⁺ (784)

So monoketone BAs also produce the dihydroxy pair 339.27/321.26 [Mohanty2026-AC]. To separate them:
- **m/z 161.132** marks monoketone vs non-ketone dihydroxy: >95% relative intensity in the monoketone vs DCA [Mohanty2026-AC].
- The precursor mass differs by 2 Da (18.01 on the neutral-loss side) [Mohanty2026-AC].
- In the trihydroxy tree, keto-monohydroxy vs trihydroxy uses the ratios **105.07/107.086** and **199.148/209.132** (thresholds in SI Table S2, bundled as `assets/ac5c05677_si_002.xlsx`). 3,12,16-(OH)₃ is co-binned with keto-OH (FDR 60%) [Mohanty2026-AC].

### 3.3 Cargo ions (+)

| Cargo | (+) diagnostic ion(s) | Source |
|---|---|---|
| Glycine | **m/z 76** ([Gly+H]⁺, calc. 76.0393; observed 76.04 / 76.0393) | [Ma2022-AC], [Mohanty2026-AC] |
| Taurine | **m/z 126** ([Tau+H]⁺, calc. 126.0219) | [Ma2022-AC] |
| Proteinogenic / other amino acids | [AA+H]⁺, [AA+H−H₂O−CO]⁺ and [AA+H−NH₃]⁺, similar to the fragments of the free amino acids | [Ma2023-Analyst] |
| **α-amino acids vs terminal (ω-) amino acids** | **α-amino** (Val, Leu, 2-aminobutyric): released **[AA+H−H₂O−CO]⁺ (−46, immonium)**. **Terminal amino** (5-aminovaleric, 4-aminobutyric/GABA): **[AA+H−H₂O]⁺ (−18)**. This is the only way the isomers could be told apart (not possible in −) | [Garcia2025-JAFC] |
| Leu-LCA 490.39 | 132.1012 [Leu+H]⁺, **86.0957** (−46) + 341.2839 / 323.2737 (CE 30, QTOF) | [Garcia2025-JAFC] |
| Val-LCA 476.37 | 118.08 [Val+H]⁺, **72.0776** (−46; calc. 72.0808) + 341.28 / 323.27 | [Garcia2025-JAFC] |
| 5-aminovaleric-LCA 476.37 | 458.36 (−H₂O), 118.08, **100.0743** (−18; calc. 100.0757) + 341.28 / 323.27 | [Garcia2025-JAFC] |
| 4-aminobutyric(GABA)-LCA 462.36 | 104.07 [AA+H]⁺, **86.0594** (−18; calc. 86.0600) | [Garcia2025-JAFC] |
| 2-aminobutyric-LCA 462.36 | 104.07, **58.0599–58.0638** (−46; calc. 58.0651) | [Garcia2025-JAFC] |
| N-acetyl-putrescine | m/z 131.12 (calc. [C₆H₁₄N₂O+H]⁺ 131.1179) | [Mohanty2026-AC] |

**Rule 3.3-A — protonated amine-loss ion (amidate confirmation)** [Mohanty2024-Cell] Stage 2, [Mohanty2026-AC] Step 3:
- Require a product ion equal to **precursor m/z − mass of the unmodified (free) BA**, i.e. the protonated cargo.
- This keeps only [M+H]⁺ forms and rejects adducts, in-source fragments and multimers.
- Paper example: glycine step-3 ion "m/z 58.0197". **Arithmetic check:** [GCA+H]⁺ 466.3163 − CA 408.2876 = 58.0287 (calc.). See §8.3.
- An in-source-fragment (−H₂O) glyco-diOH spectrum shows 76.0393 instead and therefore fails this step.
- The related **delta mass** (conjugate [M+H]⁺ − free BA [M+H]⁺, e.g. 465.31 − 408.29 → 57.02 for glycine) names the cargo, but **cannot tell an amide on C-24 from an ester on a hydroxyl** [Mohanty2024-Cell].

### 3.4 Spectral-similarity rules (use the free-BA spectrum to annotate conjugates)

[Ma2022-AC], QE HF-X, NCE 45:
- The (+) MS/MS of **[M+H−nH₂O−SO₃]⁺** (sulfates) and **[M+H−nH₂O−GlcA]⁺** (glucuronides) is **almost identical** to [M+H−nH₂O]⁺ of the unconjugated counterpart (mean dot product 962 and 923).
- G and T conjugates, **after removing m/z 76 or 126**, match the unconjugated counterpart (mean dot 793 and 790). Non-G/T amino-acid conjugates behave the same way: most (+) fragments come from the BA part and match the free-BA spectrum [Ma2023-Analyst].
- Other sugar conjugates (Hex) may behave similarly, but this was not validated (no standards).
- In molecular networking, **modified-cosine aligns only ~20%** of BA spectrum pairs (≈80% fall below 0.7). Glycosylated BAs cluster by glycan fragmentation rather than by core [Mohanty2024-Cell].

### 3.5 Isomer-discriminating ratios (+)

| Rule | Condition | Evidence | Source |
|---|---|---|---|
| **12-OH marker** | For precursor m/z **355** (tri-OH core, e.g. 3OH-BA-S [M+H−3H₂O−SO₃]⁺), intensity ratio **m/z 145 / m/z 159 > 1 ⇒ 12-OH present** | True for all their standards. Lets conjugated isomers be told apart, which is not possible in (−) | [Ma2022-AC] |
| **3,7- vs 3,12α-diOH** (amidates) | **m/z 201.163 / 211.148**: TCDCA (3α,7α) 201 ≈ **4×** 211; TDCA (3α,12α) 201 ≈ **0.5×** 211. Separates C12α from other cores including the **12β** epimer | 48 taurine standards, QE NCE 45; validated on BILELIB19 (n = 5008) | [Mohanty2026-AC] |
| 3,12α bin (example) | 201.16/211.15 ratio **1.6** and 239.18/243.17 ratio **1** put deoxycholyl-N-acetyl-putrescine in the 3,12α bin. C3 α/β is not resolved | Confirmed by synthesis and RT (3α,12α) | [Mohanty2026-AC] |
| Dihydroxy tree terminal bins | 3,7-(OH)₂; 3/7,12β-(OH)₂; 3,6-(OH)₂; 3,12α-(OH)₂; 7,12α-(OH)₂ | Query FDR 0.5–18% | [Mohanty2026-AC] |
| Trihydroxy tree | Separates 3,7α,12α-(OH)₃ (cholic) from 3,6,7-(OH)₃ (muricholic) and gives C6/C7 stereochemistry for muricholics. **C3 epimers not resolvable** | — | [Mohanty2026-AC] |
| Robustness of ratios | Use ion pairs **close in m/z (≲20 m/z apart)**. Ratios were stable across NCE 10–60 and across QE and QTOF once fragmentation occurs. Distant-ion ratios are CE-sensitive | — | [Mohanty2026-AC] |
| Free CA / DCA / LCA (APCI, [M+H−nH₂O]⁺ precursors) | Fragments show a 2-Da ladder in m/z 240–350. Side-chain + D-ring loss gives **245 (CA) / 247 (DCA) / 249 (LCA)** (C₁₆H₂₀₋₂₄O₂). **m/z 235 and 221 appear only for DCA and LCA, not CA.** C₈H₁₄, C₆H₁₂O and CH₃ losses only from 355 (CA); C₃H₆ loss only from 357 (DCA) | Ion trap / IT-TOF | [Qiao2012-Steroids] |
| DCA (+)ESI product ions (IT-TOF, measured) | 375.2887, 357.2784, 339.2690, 321.2594, 275.2013, 261.1879, 247.1693, 235.1687, 221.1538, 175.1483, **161.1342**, 147.1168, 135.1180 | — | [Qiao2012-Steroids] |

**Limitations of §3.5** [Mohanty2026-AC]:
- Developed for **amidates**. Unconjugated BAs fragment too poorly in (+) for this approach.
- Coeluting isomers give **chimeric** spectra and invalid ratios.
- Diagnostic ions are low-intensity, so false negatives occur at low concentration. Large cargoes with many internal fragments leave less energy for core ions. Recommendation: raise concentration and/or optimize CE.

---

## 4. Collision-energy and instrument dependence (quick reference)

| Context | Setting used | Source |
|---|---|---|
| Orbitrap (+), core pairs | Diagnostic ion intensity decreases above NCE 45; recommended < 45 | [Mohanty2024-Cell] |
| Orbitrap (+), isomer ratios | NCE 45 (ratios stable over NCE 10–60 when ions are present) | [Mohanty2026-AC] |
| QE HF-X, BAFinder | NCE **45 (+)** and **60 (−)** chosen from 30/45/60 as richest | [Ma2022-AC], [Ma2023-Analyst] |
| Xevo QTOF (−) | Unconjugated **40 V**, glycine **30 V**, taurine **60 V** (≈90–95% dissociation) | [Lan2016-AC] |
| Agilent QTOF (+) MCBAs | 30 eV (screened 5/10–60 eV) | [Garcia2025-JAFC] |
| LCQ ion trap (−) | 32% vs 42% gives different isomer patterns (Rule 2.1-B). The one-third low-mass cutoff hides 74/80/124; use a QqQ/TOF for low-mass cargo ions | [Qiao2012-Steroids] |
| High-energy keV CID (sector, FAB) | Charge-remote ring cleavages, abundant CH₄ loss. **Not comparable** to low-energy CID. Use only qualitatively | [Tomer1988-BEMS], contrast [Eckers1990-RCM] |
| Library noise filter | Product ions < 3% of base peak treated as noise | [Ma2022-AC] |

---

## 5. Intact masses of conjugates (cargo)

### 5.1 Mass increments for building or checking a precursor

| Modification (added to the free acid) | Δ mass (calc.) | Note / source |
|---|---|---|
| +1 hydroxyl on the core | +15.9949 | [Hagey-*] ladders (e.g. 391 → 407) |
| Ketone or C=C (Δ) | −2.0157 | MS cannot distinguish them [Hagey-Mammals] |
| Glycine amide (C₂H₃NO) | +57.0215 | "delta mass 57.02" [Mohanty2024-Cell] |
| Taurine amide (C₂H₅NO₂S) | +107.0041 | T − G = 49.98 (Hagey: 496 − 446 = 50) [Hagey-Mammals] |
| N-methyltaurine amide | +121.0197 (T + 14.0157) | Angelfish, dietary [Hofmann2014-JLR], [Hagey-Fishes] |
| Cysteinolic acid amide | +137.0147 (T + 30.0106) | Marine fish; FAB [M−H]⁻ 528 = TCDCA + 30 [Hagey-Fishes] |
| Sulfate (SO₃) | +79.9568 | — |
| Glucuronide (C₆H₈O₆) | +176.0321 | — |
| Hexose / glucose (C₆H₁₀O₅) | +162.0528 | [Hagey-Birds] |
| N-acetylglucosamine (C₈H₁₃NO₅) | +203.0794 | UDCA-7-GlcNAc [Hofmann2014-JLR], [Hagey-Mammals] |
| Primary amide (–CONH₂; OH → NH₂) | −0.9840 | [King2000-ABB] |
| C24 → C27 side chain (C₃H₆) | +42.0470 | — |
| C24 → C23 nor (−CH₂) | −14.0157 | Poorly amidated, glucuronidated instead [Hofmann2014-JLR] |

### 5.2 C24 bile acids: [M−H]⁻ / [M+H]⁺ (calc.; nominal values match the source ladders)

| n(OH) | Free | Glycine | Taurine | Sulfate | Glucuronide | G-sulfate | T-sulfate |
|---|---|---|---|---|---|---|---|
| 1 | 375.2905 / 377.3050 | 432.3119 / 434.3265 | 482.2946 / 484.3091 | 455.2473 / 457.2618 | 551.3226 / 553.3371 | 512.2687 / 514.2833 | 562.2514 / 564.2659 |
| 2 | 391.2854 / 393.2999 | 448.3068 / 450.3214 | 498.2895 / 500.3040 | 471.2422 / 473.2568 | 567.3175 / 569.3320 | 528.2637 / 530.2782 | 578.2463 / 580.2609 |
| 3 | 407.2803 / 409.2949 | 464.3018 / 466.3163 | 514.2844 / 516.2990 | 487.2371 / 489.2517 | 583.3124 / 585.3269 | 544.2586 / 546.2731 | 594.2412 / 596.2558 |
| 4 | 423.2752 / 425.2898 | 480.2967 / 482.3112 | 530.2793 / 532.2939 | 503.2320 / 505.2466 | 599.3073 / 601.3219 | 560.2535 / 562.2680 | 610.2361 / 612.2507 |
| 5 | 439.2701 / 441.2847 | 496.2916 / 498.3061 | 546.2742 / 548.2888 | 519.2269 / 521.2415 | 615.3022 / 617.3168 | 576.2484 / 578.2630 | 626.2310 / 628.2456 |

Measured (−) examples (IT-TOF): TLCA 482.2949; TDCA 498.2894; TCA 514.2842; GLCA 432.3123; GDCA 448.3063; GCA 464.3012 [Qiao2012-Steroids]. For each ketone or double bond, subtract 2.0157 (e.g. oxo-monohydroxy free 389.2697; Δ-glyco-diOH 446; Δ-tauro-diOH 496 [Hagey-Mammals]).

### 5.3 Bile alcohols, C27 acids and nor-acids: [M−H]⁻ (calc.; the nominal value is what the Hagey tables list)

| Class | [M−H]⁻ series | Source of nominal assignments |
|---|---|---|
| C27 bile alcohol sulfates C27ol(OH)ₙ-SO₄, n = 2…7 | 483.3150, **499.3099**, **515.3048**, **531.2997**, **547.2946**, 563.2895 | [Hagey-Fishes] (scymnol hexa 547, penta 531; heptahydroxy 563), [Hagey-Mammals] (elephant 499/515/531), [Hagey-Amphibians] |
| Δ-bile alcohol sulfates | e.g. ΔC27ol(OH)₂-SO₄ 481, ΔC27ol(OH)₃-SO₄ 497, ΔC27ol(OH)₅-SO₄ 529 | [Hagey-Fishes] |
| C27ol disulfates [M−2H]²⁻ | 281 / 289 / 297 (n = 2/3/4) | [Hagey-Fishes] |
| C26 bile alcohol sulfates C26ol(OH)₃/₄/₅-SO₄ | 485.2942 / **501.2891** / **517.2841** | [Hagey-Amphibians] (bullfrog, LSIMS / API-ES) |
| C27 bile acid taurines C27oic(OH)ₙ-tau, n = 2…5 | **540.3364**, **556.3313**, **572.3263**, 588.3212 | [Hagey-Birds] (measured 556.3287, 572.3257), [Hagey-Reptiles] |
| C27 bile acid sulfates (no taurine) | Reported as (OH)₅-SO₄ 570 and (OH)₆-SO₄ 586 in Asian arowana. **Arithmetic does not match**: calc. C27oic(OH)₅-SO₄ [M−H]⁻ 561.2739, (OH)₆-SO₄ 577.2688. See §8.3 | [Hagey-Fishes] |
| Free C27 acids | (OH)₂ 433.3323; (OH)₃ 449.3272 | [Hagey-Birds] (bald eagle feces) |
| C23 nor-taurines | (OH)₂ **484.2738**; (OH)₃ **500.2687**. Daughters of 484 confirmed a C23 dihydroxy taurine (Nene goose). The 23R-OH C24 taurine (530) decarboxylates to 484/500 in green bush viper bile. **Caution:** angelfish 484/500 with a strong 124 fragment were **not** nor-acids by HPLC | [Hagey-Birds], [Hagey-Reptiles], [Hagey-Fishes] |
| Manatee bile alcohol sulfates | SIMS m/e 531 and 515 (penta- and tetrol monosulfates; manatee lacks bile acids) | [Kuroki1988-JLR] |

### 5.4 Non-classical conjugates reported in these sources

| Conjugate | Reported intact m/z | Source |
|---|---|---|
| Leu-LCA / Val-LCA / aminobutyric-LCA | [M−H]⁻ 488.3745 / 474.3589 / 460.3432; [M+H]⁺ 490.39 / 476.37 / 462.36 | [Garcia2025-JAFC] |
| D-Ala-D-Ala-LCA / -DCA / -HDCA | [M−H]⁻ 517.365 / 533.360 / 533.361 | [Ma2023-Analyst] |
| Lys(iso)-Gly-CDCA / -CA | [M−H]⁻ 576.402 / 592.397 | [Ma2023-Analyst] |
| L-2-aminobutyric: 12-oxo-DCA / DCA / ωMCA / CA | [M−H]⁻ 474.323 / 476.338 / 492.333 / 492.333 | [Ma2023-Analyst] |
| Ornithine-DCA / -CA / -MCAs | [M−H]⁻ 505.366 / 521.360–521.362 | [Ma2023-Analyst] |
| Polyamine amidates (synthetic, HRESIMS [M+H]⁺) | cholyl-1,3-diaminopropane 465.3690; CDCA-1,3-DAP 449.3741; cholyl-putrescine 479.3844; CDCA-putrescine 463.3895; cholyl-N-acetylputrescine 521.3950; CDCA-N-acetylputrescine 505.4003; cholyl-cadaverine 493.4003; CDCA-cadaverine 477.4055; cholyl-N-acetylcadaverine 535.4110; cholyl-spermidine 536.4427; CDCA-spermidine 520.4478 | [Mohanty2024-Cell] |
| Other polyamine-pathway amidates in public data | agmatine, N-carbamoyl-putrescine, N-acetyl-spermidine, N-acetyl-spermine, GABA, 5-aminovalerate, N-acetyl-ornithine (MS level 2) | [Mohanty2024-Cell] |
| Deoxycholyl-N-acetyl-putrescine (3α,12α) | Carnivore feces (tiger); confirmed by synthesis | [Mohanty2026-AC] |
| N-cholyl-2-fluoro-β-alanine (drug-derived, 5-FU) | FAB [M+H]⁺ 498 (MW 497); elutes between TCA and GCA | [Sweeny1987-PNAS] |
| Cholanamide / DCA-, CDCA-amide (primary amides) | [M+H]⁺ 408 / 392; (−) only as adducts 466 / 436 | [King2000-ABB] |
| N-cholyl-α-hydroxyglycine (PAM intermediate) | [M−H]⁻ 480 (deoxycholyl analogue 464, the same formula as GCA) | [King2000-ABB] |
| Cysteinolic acid: CDCA / CA | [M−H]⁻ 528 / 544 | [Hagey-Fishes] |
| N-methyltaurine: diOH / triOH | [M−H]⁻ 512 / 528 | [Hagey-Fishes] |
| Glucose: diOH / T-diOH-glucose / T-diOH-(glucose)₂ | [M−H]⁻ 553 / 660 / 822 | [Hagey-Birds] |
| Glycyl-taurine (dipeptide) DCA | [M−H]⁻ 555 (calc. 555.3109); the core was confirmed as DCA after deconjugation. The source gives the difference from G-diOH 448 as "97 daltons"; the arithmetic difference is 107 (taurine residue), see §8.3 | [Hagey-Mammals] |
| N-acetylglucosamides (urine, (−)FAB) | m/z 592, 594 (UDCA-GlcNAc, largest), 610 | [Hagey-Mammals] (citing Marschall 1989) |
| C26ol(OH)₄ glucuronide ("gluc") | 597 | [Hagey-Amphibians] |

### 5.5 Isomer and isobar traps (formula arithmetic, calc.)

Precursor mass alone **cannot** distinguish these. Always read the cargo ion (§2.6, §3.3) together with the core-ion pair (§3.2).
- **Same formula, different cargo/core split** (each pair is exactly isomeric):
  - CDCA-Ser = CA-Ala (C₂₇H₄₅NO₆)
  - LCA-Ser = CDCA-Ala
  - CDCA-Tyr = CA-Phe (C₃₃H₄₉NO₆)
  - LCA-Tyr = CDCA-Phe
  - CA-N-acetylputrescine = CDCA-Lys (C₃₀H₅₂N₂O₅, [M+H]⁺ 521.3949)
  - CDCA-N-acetylputrescine = LCA-Lys (C₃₀H₅₂N₂O₄, [M+H]⁺ 505.4000)
  - CA-N-methyltaurine = CDCA-cysteinolic (C₂₇H₄₇NO₇S, [M−H]⁻ 528.3000)
  - CDCA-NMeTau = LCA-cysteinolic
  - CA-Val = CA-5-aminovaleric
  - GCA = N-deoxycholyl-α-hydroxyglycine (C₂₆H₄₃NO₆)
  - **GLCA-3-sulfate = tauro-oxo-dihydroxy BA (C₂₆H₄₃NO₇S, [M−H]⁻ 512.2687).** Lemonde saw 107/124 in a "GLCA-3S" urine spectrum and attributed them to a co-isolated taurine oxo-diOH conjugate [Lemonde1999-RCM].
- **Nominal isobars, resolvable at high resolution:**
  - G-diOH-sulfate 528.2637 vs CA-NMeTau / CDCA-cysteinolic 528.3000 (Δ 36 mDa)
  - G-triOH-sulfate 544.2586 vs CA-cysteinolic 544.2950
  - Lys vs Gln cargo ions at 145
  - Glycinate 74 vs the 74 fragments of Thr/Ser/Trp/Tyr

---

## 6. Worked decision sequence (literature-only; complements SKILL.md)

1. **Polarity.** Identify the ion form (§1, §3.1). In (+), expect [M+H−nH₂O]⁺ families. In (−), expect [M−H]⁻, [M−2H]²⁻ for double conjugates, and adducts for non-12-OH free acids and primary amides.
2. **Is it a BA core?** (+) core pair (§3.2), requiring both ions at ≥ 5% (query setting). In (−), a free BA may show only [M−H]⁻ → [M−H−H₂O]⁻, so do not reject it for sparse fragmentation (§2.1).
3. **Cargo.**
   - (−): 74 (G); 80/107/124 (T); 97/80 + NL 80 (S); NL 176 (GlcA); [AA−H]⁻ (other amino acids).
   - (+): 76 (G); 126 (T); [AA+H]⁺ and the −46 vs −18 rule (§3.3). Confirm with the protonated amine-loss ion (Rule 3.3-A).
   - Check intact mass against §5.2–5.4 and the traps in §5.5.
4. **Ketone vs OH.** 161.132 (dihydroxy tree), 105.07/107.086 and 199.148/209.132 (trihydroxy tree), and the 2-Da precursor difference (§3.2).
5. **Position/stereochemistry.**
   - (+): 145/159 (12-OH), 201/211 (3,7 vs 3,12α vs 12β), MassQL tree bins (§3.5).
   - (−), free acids only: HCOOH/CO₂ loss ⇒ 12-OH; 289/251/241/361/317/303 for CA stereoisomers; −H₂ for 3,6,7-triOH (§2.1).
   - Conjugates in (−): **no** position information from MS/MS (§2.2, §2.3). Say so.
6. **State limits.** C3 epimers are not resolvable [Mohanty2026-AC]. Most isomers need RT against standards [Ma2022-AC], [Eckers1990-RCM], [Mohanty2024-Cell].

---

## 7. Chromatographic corroboration noted in these sources (supporting only)

RT is not an MS/MS rule. These papers, however, repeatedly state that isomers left unresolved by MS/MS must be settled by RT. The consistent orders reported on reversed-phase C18 are:
- **Dihydroxy:** MuroCA < UDCA < HDCA < CDCA < DCA. The same order holds for G and T conjugates, which elute ~3 and ~6 min earlier respectively (0.1% FA) [Ulaszewska2019-JPBA], [Qiao2012-Steroids]. At pH 7.4 (NH₄OAc) the class order was G < T < free [Qiao2012-Steroids].
- **Trihydroxy:** UCA < αMCA < βMCA < HCA < ACA < CA [Ulaszewska2019-JPBA].
- **Stereochemistry:** β-OH generally elutes before α-OH (exceptions: αMCA/βMCA and their taurine conjugates), and 5α (allo) before 5β [Lan2016-AC].
- **Known coelution:** βCA and ωMCA coelute and need MS/MS [Lan2016-AC].
- **MCBAs:** all elute before free LCA [Garcia2025-JAFC].

RT is gradient-specific. Never port absolute RTs between methods. See `stereochemistry_and_caveats.md` §1b.

---

## 8. Caveats, conflicts and source inconsistencies

### 8.1 General
- Most (+) isomer rules come from **taurine amidate standards on a Q-Exactive** [Mohanty2026-AC]. Most (−) isomer rules come from **unconjugated standards on a Xevo QTOF / LCQ** [Lan2016-AC], [Qiao2012-Steroids]. Do not transfer a rule across polarity or conjugation class without saying so.
- Intensity ratios quoted from QSTAR [Mano2006-JPBA] and ion-trap [Qiao2012-Steroids] work are instrument- and CE-specific. Use them as **directional** evidence (which ion is larger), not as numeric thresholds.
- [Tomer1988-BEMS] and parts of [Lemonde1999-RCM] and [Eckers1990-RCM] use FAB/LSIMS/thermospray. Fragmentation chemistry is comparable at low collision energy [Eckers1990-RCM] but **not** for keV CID [Tomer1988-BEMS].
- MassQL-derived libraries also capture non-BA cholane steroids, adducts, in-source fragments and multimers. Some delta masses are combined modifications (e.g. +NH₃ −OH = 0.984) [Mohanty2024-Cell]. Chimeric spectra occur (e.g. an unmatched 222.6593 ion in a public tri-OH-GABA spectrum) [Mohanty2024-Cell].
- Non-enzymatic amidation during sample preparation is possible. Antibiotic-treated mice argue against it being widespread [Mohanty2024-Cell].

### 8.2 Disagreements with existing skill reference files (not resolved here)
1. **Sulfate and glucuronide cargo ions in negative mode.** `conjugate_fragments.md` cites [Notebook p.45]: "Neither sulfate nor glucuronide fragments appear in negative mode … search using [M+H]⁺". The literature here documents strong (−) sulfate ions **HSO₄⁻ 97 and SO₃⁻• 80, plus neutral loss 80**, and a (−) **neutral loss of 176** for glucuronides, used as MRM quantifiers and in NL scans [Ulaszewska2019-JPBA], [Ma2022-AC], [Hagey-Mammals]. For glucuronides, [Ma2022-AC] agrees there is **no distinct GlcA product ion** in (−).
2. **Taurine (+) exact mass.** `conjugate_fragments.md` lists 126.0225. [Tau+H]⁺ C₂H₈NO₃S⁺ calc. = **126.0219** (0.6 mDa lower, about 5 ppm; the 126.0225 value matches the mass without the electron correction). Does not matter at 0.01 Da tolerance; matters at < 5 ppm.
3. **Glucuronide m/z 113.** `conjugate_fragments.md` uses a positive-mode 113 fragment. The only 113 in these papers is a **negative-mode, high-energy** steroid-glucuronide ion [Tomer1988-BEMS]. No positive-mode 113 evidence appears in these papers (neither confirmed nor refuted).

### 8.3 Inconsistencies inside the sources (do not propagate)
- [Mohanty2026-AC] glycine Step-3 ion "58.0197" vs arithmetic 58.0287 ([GCA+H]⁺ − CA).
- [Ulaszewska2019-JPBA] keto-LCA shared fragments 345.2440 and 327.2546, and supplement values 343.2590 / 327.2905, do not match −CO₂ (calc. 345.2799) or −H₂O−CO₂ (calc. 327.2693). 343.2643 and 371.2637 do match.
- [Lan2016-AC]: the stated order "dehydration capability of hydroxyl groups … 7α < 6α < 12α < 3α" (glycine conjugates) conflicts in direction with the same paper's free-BA conclusion that 6- and 7-OH dehydrate more readily than 3-OH. Quote verbatim; do not rely on the glycine-conjugate ordering. The SI Table S1 stereochemistry columns also contain apparent transcription errors (e.g. isoDCA row; a second "αMCA" row whose substituents are ωMCA).
- [Hagey-Intro], mouse feces text: sulfated deconjugated BAs "shifted to m/z 467 and 509" and "sulfated … m/z 487/509" / "oxidized m/z 338/405". These do not follow arithmetically from 391 and 407 + SO₃ (calc. 471.24 and 487.24). Treat these specific numbers as unverified.
- [Hagey-Reptiles] / [Hagey-Birds] UHPLC-Orbitrap values: 607.3630 (C27oic(OH)₅-tau), 589.3519 (C27oic(OH)₃(k)-tau) and 531.3091 (keto-triOH C24-tau) match **[M+NH₄]⁺** (calc. 607.3622, 589.3517, 531.3098), **not** [M−H]⁻. 514.3833 ("diOH-keto-tau") and 559.3203 ("tetrahydroxy-tau") match no formula tried here and should not be used.
- [Hagey-Fishes] Asian arowana "m/z 570 C27oic(OH)₅-SO₄ and m/z 586 C27oic(OH)₆-SO₄": the calc. [M−H]⁻ values are 561.27 and 577.27, so either the m/z or the class assignment is off. Do not use as a lookup value.
- [Hagey-Mammals] dipeptide glycyl-taurine: text says 555 − 448 = "97 daltons, equal to the molecular mass of taurine (in N-acyl linkage)". The arithmetic is 107, which is the taurine residue.
- [Garcia2025-JAFC] QqQ Table 3 lists GDCA 448.3 → 402.3, but 402 is the GCA −CO₂ ion. [Ulaszewska2019-JPBA] reports GDCA 448.3 → 404.3.
- [Mano2006-JPBA] text vs table on 124/80 (see §2.3).

---

## 9. Sources (tags used above)

| Tag | Reference | File in `Papers/` | Acquisition context |
|---|---|---|---|
| [Qiao2012-Steroids] | Qiao X, Ye M, Liu C-f, et al. "A tandem mass spectrometric study of bile acids: interpretation of fragmentation pathways and differentiation of steroid isomers." *Steroids* 2012, 77, 204–211. doi:10.1016/j.steroids.2011.11.008 | `Fragmentation of BAs/1-s2.0-S0039128X11003382-main.md` | LCQ IT, TSQ QqQ, IT-TOF; (−)ESI and (+)APCI; 18 standards |
| [Mano2006-JPBA] | Mano N, Mori M, Ando M, Goto T, Goto J. "Ionization of unconjugated, glycine- and taurine-conjugated bile acids by electrospray ionization mass spectrometry." *J Pharm Biomed Anal* 2006, 40, 1231–1234. doi:10.1016/j.jpba.2005.09.012 | `Fragmentation of BAs/1-s2.0-S0731708505006217-main.md` | QSTAR XL, (−)ESI infusion, CE 40–65 eV |
| [Ulaszewska2019-JPBA] | Ulaszewska MM, Mancini A, Garcia-Aloy M, et al. "Isotopic dilution method for bile acid profiling reveals new sulfate glycine-conjugated dihydroxy bile acids and glucuronide bile acids in serum." *J Pharm Biomed Anal* 2019, 173, 1–17. doi:10.1016/j.jpba.2019.05.002 | `Fragmentation of BAs/1-s2.0-S0731708519302225-main.md`, `…-mmc1.md` | Sciex 5500 QqQ MRM (−); LTQ-Orbitrap CID 35 |
| [Ma2022-AC] | Ma Y, Cao Y, Song X, et al. "BAFinder: a software for unknown bile acid identification using accurate mass LC-MS/MS in positive and negative modes." *Anal Chem* 2022, 94, 6242–6250. doi:10.1021/acs.analchem.1c05648 | `Fragmentation of BAs/ac1c05648.md` | QE HF-X, NCE 45 (+) / 60 (−); 84 standards |
| [Lan2016-AC] | Lan K, Su M, Xie G, et al. "Key role for the 12-hydroxy group in the negative ion fragmentation of unconjugated C24 bile acids." *Anal Chem* 2016, 88, 7041–7048. doi:10.1021/acs.analchem.6b00573 | `Fragmentation of BAs/ac6b00573.md`, `ac6b00573_si_001.md` | Xevo G2S QTOF (−), 51 standards + isotope labels |
| [Tomer1988-BEMS] | Tomer KB, Gross ML. "Fast atom bombardment and tandem mass spectrometry for structure determination: remote site fragmentation of steroid conjugates and bile salts." *Biomed Environ Mass Spectrom* 1988, 15, 89–98 | `Fragmentation of BAs/Biomedical   Environmental Mass Spectrometry - 15 January 1988 - Tomer - ….md` | FAB, 8 keV (high-energy) CID, sector; mostly steroid sulfates/glucuronides |
| [Eckers1990-RCM] | Eckers C, New AP, East PB, Haskins NJ. "The use of tandem mass spectrometry for the differentiation of bile acid isomers and for the identification of bile acids in biological extracts." *Rapid Commun Mass Spectrom* 1990, 4, 449–453 | `Fragmentation of BAs/Rapid Comm Mass Spectrometry - October 1990 - Eckers - ….md` | Thermospray TSQ (30 eV) and FAB hybrid, (−) |
| [Lemonde1999-RCM] | Lemonde HA, Johnson AW, Clayton PT. "The identification of unusual bile acid metabolites by tandem mass spectrometry: use of low-energy collision-induced dissociation to produce informative spectra." *Rapid Commun Mass Spectrom* 1999, 13, 1159–1164 | `Fragmentation of BAs/Rapid Comm Mass Spectrometry - 1999 - Lemonde - ….md` | LSIMS + Quattro I QqQ, 30–50 eV, (−); clinical urine |
| [Ma2023-Analyst] | Ma Y, Cao Y, Song X, et al. "Integration of semi-empirical MS/MS library with characteristic features for the annotation of novel amino acid-conjugated bile acids." *Analyst* 2023, 148, 5380–5389. doi:10.1039/d3an01237a | `Fragmentation of BAs/d3an01237a.md`, `d3an01237a1_suppl.md` | QE HF-X, NCE 60 (−) / 45 (+); synthetic AA-LCA/DCA/CA |
| [Garcia2025-JAFC] | Garcia CJ, García-Villalba R, Frutos-Lisón MD, et al. "Novel insights into the human gut microbially conjugated bile acids: the new diversity of the amino acid-conjugated derivatives." *J Agric Food Chem* 2025, 73, 19460–19473. doi:10.1021/acs.jafc.5c03548 | `Fragmentation of BAs/jf5c03548.md`, `jf5c03548_si_001.md` | Agilent 6550 QTOF (CE 30 (+)), QqQ MRM |
| [Mohanty2026-AC] | See `citations.md` (MS/MS MassQL filtering tree, *Anal Chem* 2026, 98, 4571–4584) | `MSMS mass spec filtering tree for bile acids isomers.md` | Q-Exactive (+) HCD NCE 45; 48 taurine standards |
| [Mohanty2024-Cell] | See `citations.md` ("The underappreciated diversity of bile acid modifications," *Cell* 2024) | `The underappreciated diversity of bile acid modifications.md` | Public (+) Orbitrap data; MassQL; synthetic polyamine amidates |
| [King2000-ABB] | King L III, Barnes S, Glufke U, et al. "The enzymatic formation of novel bile acid primary amides." *Arch Biochem Biophys* 2000, 374, 107–117 | `The Enzymatic Formation of Novel Bile Acid Primary Amides.md` | API III QqQ IonSpray, (+)/(−) |
| [Sweeny1987-PNAS] | Sweeny DJ, Barnes S, Heggie GD, Diasio RB. (5-fluorouracil biliary metabolite: N-cholyl-2-fluoro-β-alanine.) *Proc Natl Acad Sci USA* 1987, 84, 5439–5443 | `Metabolism of 5-fluorouracil.md` | FAB-MS (GC-MS portions excluded) |
| [Sfakianos2002-JBC] | Sfakianos MK, Wilson L, Sakalian M, Falany CN, Barnes S. "Conserved residues in the putative catalytic triad of human bile acid coenzyme A:amino acid N-acyltransferase." *J Biol Chem* 2002, 277, 47270–47275. doi:10.1074/jbc.M207463200 | `Conserved Residues in the Putative Catalytic Triad ….md` | LC-ESI-MS-MRM (−) |
| [Kuroki1988-JLR] | Kuroki S, Schteingart CD, Hagey LR, et al. "Bile salts of the West Indian manatee, *Trichechus manatus latirostris*: novel bile alcohol sulfates and absence of bile acids." *J Lipid Res* (1988) | `Bile salts of the West Indian manatee ….md` | HPLC-SIMS for intact masses (GC-MS portions excluded) |
| [Hofmann2014-JLR] | Hofmann AF, Hagey LR. "Key discoveries in bile acid chemistry and biology and their clinical applications: history of the last eight decades." *J Lipid Res* 2014, 55, 1553–1595 | `Hoffman2014- review of Bile Acids.md` | Review; structural and conjugation facts only (no MS2 data) |
| [Hagey-Intro], [Hagey-Fishes], [Hagey-Birds], [Hagey-Mammals], [Hagey-Reptiles], [Hagey-Amphibians], [Hagey-Annex] | See `citations.md` (Hagey book manuscript) | `Introduction.md`, `Fishes.md`, `Birds.md`, `Copy of Mammals_v2.md`, `Reptiles.md`, `Amphibians.md`, `Annexes.md` | nanoESI on a modified PE-Sciex API-III (−), HP 1100 MSD ESI (−, fragmentor 200 V), Kratos LSIMS (−) [Hagey-Annex]; later UHPLC-Orbitrap. Mostly unit-resolution **intact [M−H]⁻** ladders, plus precursor-ion scans |

Files read with no LC-MS/MS content to extract: `Original Data.md` (image index), `References.md` (bibliography). All GC-MS/EI passages (TMS/MeTMS/acetonide fragments) across the Hagey volumes, the manatee paper and the 5-FU paper were intentionally excluded.
