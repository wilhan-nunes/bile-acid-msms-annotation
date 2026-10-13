# Hydroxylation/Ketone Position Rules — the "Dust" Region and the MassQL Filtering Tree

This is the hardest and most valuable part of the annotation process: localizing *which* ring positions (3, 6, 7, 12, 15, 16, 23...) carry hydroxyls or ketones, and distinguishing regioisomers (e.g., CDCA-type 3,7 vs. DCA-type 3,12 vs. cholic-type 3,7,12; cholic vs. muricholic). Use this after Steps 1–2 (`diagnostic_core_ions.md`) have established hydroxylation count and after ruling out the bile-alcohol confound.

*Polarity scope: positive mode (see `stereochemistry_and_caveats.md` §6). For the "is this a bile acid at all?" test that runs before this file, see `dust_region_rules.md`.*

*Collision energy:* the dust region is evaluated at **every** collision energy; below NCE ≈ 44–45 (e.g. HCD 35) it is read with a stated caveat, not skipped (`stereochemistry_and_caveats.md` §4).

The specialist calls the low-intensity, low-m/z region (roughly **m/z 80–300** descriptively; the counting window used for the bile-acid-consistency test is **100–250**, see `dust_region_rules.md` §1) "the dust." It ranges from A-ring-only fragments (smallest) up through combined A/B/C/D-ring fragments (largest), because the steroid core fragments progressively from the D-ring end toward the A-ring end with increasing collision energy. **[Specialist heuristic — Transcript-UCSD9]**. [Mohanty2026-AC] independently formalized part of this same region into a validated MassQL decision tree using **low-intensity ion-pair intensity ratios** (ions <20 Da apart, so ratios are robust across collision energy/instrument) — this is the paper's central innovation and is the highest-confidence source in this file.

## A. The 157/159/161 fragment cluster (core diagnostic triplet)

A triplet of steroid A/B-ring-derived carbocations at nominal m/z 157/159/161 (verified exact masses: 161.1325 = C12H17+, 159.1168 = C12H15+, 157.1012 = C12H13+ — a dimethyl-octahydronaphthalenylium/decalin-type allylic cation series with progressively more ring unsaturation). **[Notebook-verified, p.14]**. The *relative intensities* within this triplet — not just presence/absence — encode ring substitution position and stereochemistry:

- **3α,7α (CDCA/"keno"-type) pattern**: 159/161 roughly equal ("keno always has a nice 201" — see §B below for the companion 201 ion). `[Notebook p.14, Transcript-STE0xx]`
- **3α,7α,12α (cholic-type) pattern**: cluster shifts to 157/159/161, i.e. 2 mass units lower than the 3,7-only pattern, because the extra 12α-OH loss pathway adds an additional unsaturation. `[Notebook p.14]`
- **3α,12α (DCA/"deoxy"-type) pattern, no 7-OH**: 161 dominates; the 159 contribution from C/D-ring cleavage (which requires a 7-substituent) is absent — "the core pattern w/o any 159 from C&D rings." `[Notebook p.14]`
- **12α promotes 159**; a D/E ring-fused vinyl-cation form of 159 is "very high when A-ring is disrupted." `[Notebook p.14]`

### Substituent-position intensity-shift summary (handwritten rule, `[Notebook p.15]`, specialist heuristic, provisional):

> "β — Enhances signals: 3β (161 ↑), 12β (159 ↑)"
> "K (ketone) — Suppresses signals: 3-keto (161 ↓), 12-keto (159 ↓), 7-keto (159 ↓)"
> "16α — no effect on the 157/159/161 cluster"

Per-position/stereo grid on the same page (paired against a 3-OH background):
- 6-substituted: 3α,6α | 3α,6β | 3β,6α | 3α,6-keto | 3-keto,6α
- 7-substituted: 3α,7α | 3α,7β | 3β,7α (159≈161, "bkgd enhanced 161") | 3α,7-keto ("suppressed 161") | 3-keto,7α | 3β,7-keto
- 12-substituted: 3α,12α | 3α,12β ("enhanced 161") | 3β,12α | 3α,12-keto ("suppressed 159") | 3-keto,12α ("suppressed 159") | 3β,12-keto
- Side chain/other: 3α,23R and 3α,23S both read as "3α-alone pattern" (i.e., side-chain 23-hydroxylation does not perturb this ring-derived cluster); 3α,Δ5 (C5 double bond); 3α,16α

**Confidence**: this whole intensity-shift table is transcribed directly from the specialist's handwritten notes and has not been independently re-verified against a spectral library in this project — treat as **specialist heuristic, provisional**, useful as a supporting signal alongside the paper-validated rules below, not as a standalone proof.

**Structured fingerprint library.** A more granular, peak-by-peak digitization of this same class of position/stereo grid — ordered peaks with rank and intensity tier per pattern, e.g. `3α,6α` vs `3α,6β`, `3α,7α` vs `3α,7β`, `3α,12α` vs `3α,12-keto`, `3α,23R` vs `3α,23S` — lives in `references/diagnostic_fragment_patterns.json`; see `references/fragment_pattern_fingerprints.md` for the matching procedure, confidence handling, and a documented discrepancy between it and the grid above. Use it to go beyond the coarse up/down-arrow summary here when a finer shape comparison is needed, but never let it override §B's paper-validated calls.

## B. The 201/211 ion pair and the [Mohanty2026-AC] MassQL filtering tree (paper-validated, has published FDR)

**Worked example from the paper**: TCDCA (7α-OH) vs. TDCA (12α-OH) — near-identical overall spectra (cosine similarity 0.9664) but the intensity ratio of **m/z 201.163 to m/z 211.148** differs sharply: ~4:1 (201 >> 211) in TCDCA, vs. ~1:2 (211 > 201) in TDCA. This same ratio also separates the 12β epimer. **[Mohanty2026-AC, confirmed]**

Specialist's independent, consistent version of the same rule: "a big 201 would mean it's a 3,7 [substitution]... a small 201 is dihydroxy [3,12, i.e. missing the 7-position]." **[Specialist heuristic, corroborates Mohanty2026-AC]**

### Dihydroxy filtering tree (full logic, [Mohanty2026-AC], confirmed with published FDR)

1. Identify dihydroxylated bile acids: **m/z 321.26 AND 339.27** present (see `diagnostic_core_ions.md`). *Caveat*: this same pair also flags monoketone bile acids (isobaric confound at unit resolution, precursor differs by Δ18.01 Da).
2. Separate monoketone vs. true dihydroxy: **m/z 161.132** intensity >95% relative intensity (vs. deoxycholic acid reference) indicates a monoketone, not true dihydroxy.
3. Filter for amidates only: locate the fragment = precursor − unmodified-bile-acid mass (see `conjugate_fragments.md`), isolating true `[M+H]+` amidate forms.
4. Branch on **m/z 201.163 vs. 211.147** ratio to separate {3-OH or 7,12α-(OH)2} from other dihydroxy isomers.
5. Terminal bins (5 total, each with a published FDR against n=856 reference dihydroxy spectra): 3,7-(OH)2; 3/7,12β-(OH)2; 3,6-(OH)2; 3,12α-(OH)2; 7,12α-(OH)2. FDR ranged 0.5–18% for most bins; two low-standard bins (7β-OH-type) reached up to 60% FDR — treat calls in those bins as lower confidence and say so explicitly.

### Monohydroxy tree
Same overall logic as dihydroxy, without the ketone-filtering step (monoketones are already captured upstream in the dihydroxy Step 1 bin). n=152 reference spectra. **[Mohanty2026-AC, confirmed]**

### Trihydroxy tree
1. Trihydroxy + "monoketone-with-one-OH" are captured together at the trihydroxy core-pair stage (337/319 — see the ketone-mimicry note in `diagnostic_core_ions.md`).
2. Separate monoketone-with-1-OH from true nonketone trihydroxy using **m/z 105.07 vs. 107.086** and **m/z 199.148 vs. 209.132** ratios. **Known unresolved case**: 3,12,16-(OH)3 co-elutes with monoketones in this bin and cannot currently be separated by fragmentation alone — only by exact molecular formula (2 Da neutral-loss difference). State this explicitly as unresolved if the spectrum lands here.
3. Further separates monoketone-with-C3-ketone vs. C12-ketone.
4. Separates **3,7α,12α-(OH)3 (cholic acid — human-dominant)** from **3,6,7-(OH)3 (muricholic acid — mouse-dominant)** — a biologically important, well-validated split.
5. The muricholic branch can be further refined for C6/C7 stereochemistry; **C3 epimers are NOT resolvable in either branch by MS/MS** — state this explicitly rather than guessing.
n=1524 reference spectra. **[Mohanty2026-AC, confirmed]**

Full literal MassQL query strings for every branch above (with per-step FDR/FNR, scan counts, and GNPS2 job links) live in `assets/ac5c05677_si_002.xlsx` (bundled with this skill) — consult that file directly if exact tolerances are needed for a borderline call. Note that the queries this skill actually executes are in `scripts/rules/massql_queries.yaml`; the spreadsheet is the published reference with the error rates attached.

## C. D-ring substituent markers (15/16-hydroxylation, common in birds)

- **m/z 208.0635** (verified: pent-2-enoyl-taurine amide, C7H13NO4S, `[M+H]+` calc. 208.0638 — `[Notebook p.21, verified]`): "when greater than 30% relative intensity, it's an unstable D-ring [substituent] — a warning that [the extra OH/ketone is] probably on 15 or 16." Confirmed repeatedly as THE marker for 16α-hydroxylated bile acids. **[Specialist heuristic, corroborated by an independently verified exact-mass structure in the notebook]**. Note: a *second*, distinct 208 species exists as well ("there is another 208 when >30%, it's an unstable D-ring [isomer]") — don't assume all 208 signals are the same species; check exact mass to 4 decimals.
- **m/z 248** and **m/z 263**: additional D-ring-substituent markers — "if there was something on the D-ring then [the] D-ring becomes more fragile than normal... it'll break unusual." `[Notebook p.25, best-effort formula C10H18NO4S+ for 248.097, not an exact match — treat as approximate]`. Distinguishing 15- vs. 16-hydroxylation from these markers requires comparison against reference standards for each; do not assign 15 vs. 16 without such a comparison.
- **m/z 213 vs. 215**: distinguishes a C/D-ring fragment with vs. without an extra double bond from a ketone; used in a worked example (below) to place a ketone at C16 rather than elsewhere. `[Notebook p.22 gives 213.1630 verified formula C16H21+; Transcript-STE003]`
- Species-level prior: birds (esp. hummingbirds/songbirds) are expected a priori to show 3,7,16-type patterns with a correspondingly large 208 ion, as an evolutionary retention — see `nomenclature_glossary.md` for taxonomic priors. **[Specialist heuristic — Transcript-UCSD6/7]**

## D. Other positional "dust" markers

| Ion (m/z) | Meaning | Source/confidence |
|---|---|---|
| 309(.2577/.2578/.2424) | 12-ketone marker ("big 309, it's a 12-ketone due to C-ring stabilization") | Specialist heuristic, corroborated by `[Notebook p.28/31, verified formula in some contexts]` |
| 480 | A hydroxyl that resists loss on an otherwise-stripped precursor-region ion — attributed to the **12-position**, sterically shielded ("hides under an umbrella" of the adjacent methyl group) vs. solvent-exposed 3-/7-OH which pop off easily. "Usually when you see still one hydroxyl attached... first assumption is it is a 12." Also independently the dominant taurine-trihydroxy-D3R fragment: "480 the dominant peak, the side-chain stays on as 3&7 come off, biggest @ 3,12,23 vs 3,7,23." | Specialist heuristic — Transcript + `[Notebook p.26]`, consistent across sources |
| 307 | Commonly seen in a C24oic(OH)4 (tetrahydroxy) bile acid with a 23R-OH side-chain hydroxyl | `[Notebook p.26, p.30]` |
| 199 vs. 213/215 | Presence of 213 instead of expected 215, with 201 weak/absent and 199 present, localizes an unexpected extra double bond to the D-ring (worked example below) | Specialist heuristic — Transcript-STE003 |
| 209.1325 (C16H17+; observed e.g. 209.1322) | Rings A/B/C plus their two methyl groups with **five conjugated C=C** — close to an aromatic three-ring system, which is why it can be the largest dust ion. A prominent 209 means the oxygen groups (or extra unsaturations) that produced those double bonds sit in rings **A/B/C**, not in ring D or the side chain. Full reading in §D.1. (Δ1,8 bile acids show it too — one instance of the "two extra ring C=C" case.) | Expert interview, Oct 5 2026 (meaning, formula verified: calc. 209.1325); `[Notebook p.21]` for the Δ1,8 observation only |
| 145.101 + 309.257 both huge together | Marker combination for a Δ5 bile acid | `[Notebook p.22]` |
| 97.065, 109.065, 123.080 | Classic 3-keto-Δ4-steroid A-ring fragment triplet (verified exact masses 97.0648/109.0648/123.0804, C6H9O+/C7H9O+/C8H11O+) | `[Notebook p.29, verified]` — also seen in phenolic-A-ring (estrogen-type) spectra at 133.065/157.065/159.020, a useful negative check that a spectrum is NOT a bile acid but a phenolic steroid |
| 133.06 region vs. 133.1105 | Ordinary aromatic/allylic 133.06 ion (generic ring fragment) vs. 133.1105 McLafferty-rearrangement product specific to bile-**alcohol** side chains | `[Notebook p.40]` |

### D.1 Reading m/z 209.1325 — the A/B/C five-double-bond ion *(expert interview, Oct 5 2026)*

**What the ion is.** C16H17+, calc. **209.1325** (an observed 209.1322 is −1.3 ppm). It has 8 rings-plus-double-bonds: rings A, B and C account for three, leaving **five C=C** conjugated across the three rings, with the two methyl groups still attached. That near-aromatic system is unusually stable, which is why 209 can be the largest ion in the dust region. Its counterpart **211.1481 (C16H19+) has four C=C**. According to the expert, the only way to reach five is two ketones plus one OH in rings A/B/C — or, failing that, extra ring double bonds in A/B/C.

| Situation | What a prominent 209.1325 means | Tier |
|---|---|---|
| Proposed annotation is **monohydroxy-diketo** (one OH + two ketones) | The OH **and both ketones are in rings A/B/C** — not in ring D, not on the side chain. Strong positional evidence; state it as such ("you're home free"). | `probable` for "all three oxygens in A/B/C" (cap at the tier of the monohydroxy-diketo call itself) |
| **Any other** proposed annotation | The molecule probably carries **two extra ring C=C in A/B/C** (e.g. a Δ1,8 bile acid, `[Notebook p.21]`). Base rate: about 90% of −2 Da shifts are oxygen substituents (ketones/OH) and about 10% extra unsaturation, so re-check whether a monohydroxy-diketo (or other oxygen-only) reading fits the precursor before accepting extra double bonds. | `tentative` |
| 209 **absent or small** | **Rules nothing out** — the ketones/OH may sit in ring D or on the side chain. | — |

How to report it. When 209.1325 is present and prominent, the evidence row must state the structural reasoning — "five conjugated C=C in A/B/C ⇒ the OH and both ketones are in rings A/B/C" (or "⇒ two extra ring C=C in A/B/C") — not just "largest dust ion". When it is absent, say that this rules nothing out.

Retired claims. Earlier versions of this file read 209 as a "marker for 2 OH groups in ring A" and as "much higher in 12α vs 12β". The expert withdrew both (Oct 5 2026); do not use them. The published trihydroxy-tree ratios that use 209.132 (199.148 vs 209.132, §B) are unchanged and keep their own thresholds and FDR; the reading above is consistent with them, since ketones in A/B/C raise 209 relative to 199.

**Worked example (white-faced whistling duck, pasted peak list, splash10-0kvo-1559600000-cb867374c175a19b8b6d).** Precursor 529.2946 = [M+NH4]+ of C26H41NO7S (taurine conjugate; 512.2648 after NH3 loss); the core pair reads "pentahydroxy" (333/315), which by precursor mass is a C24 **monohydroxy-diketo** taurine. 209.1322 (C16H17+, −1.3 ppm) is the largest dust ion (35% of base). Reading: the OH and both ketones are in rings A/B/C, not ring D or the side chain — `probable`. The v3 report flagged the peak but only repeated the retired notebook claims; this is the reasoning it should have given. Exact positions within A/B/C remain unresolved.

## E. Ketone vs. hydroxyl / double-bond disambiguation

A −2 Da shift relative to the "expected" fully-hydroxylated pattern can mean **either** an extra double bond **or** a ketone in place of a hydroxyl — MS/MS mass alone cannot distinguish these directly ("I can't tell a double bond from a ketone, but it's definitely not two hydroxy groups" — specialist heuristic). Disambiguate using:
1. Precursor mass parity vs. apparent core-pair reading (see `diagnostic_core_ions.md` §1 ketone-mimicry rule).
2. Diagnostic suppression pattern in the 157/159/161 cluster (§A above: ketones suppress specific members of the triplet depending on position).
3. A prominent **209.1325** places the oxygen groups (or the extra C=C) in rings A/B/C — see §D.1.
4. Default prior: ~90% of such ambiguities are ketones, not extra double bonds (bile acids rarely carry additional ring unsaturation). State this as a prior when no further evidence resolves the ambiguity — do not present it as a confirmed call.

## F. Worked example — dihydroxy-ketone unknown (full reasoning chain)

From `[Transcript-STE003]`: precursor 515.3157 (ammonium-adduct form; free-acid form 498.2897 by subtracting NH3). Expected a plain dihydroxy-taurine conjugate at 517 (2 OH groups); observed 515 (−2H) → hypothesize a ketone rather than an extra double bond (per the 90% prior above). The core-pair region showed 462/480 (which reads as trihydroxy-pattern) but the total molecular weight indicates dihydroxy → concluded "a dihydroxy [bile acid] that looks like a trihydroxy" due to the ketone's double-unsaturation contribution. Checked the D-ring marker 208 — moderately large but not overwhelming → probably 15- or 16-keto rather than a definitive strong D-ring position. Compared systematically against the keno (3,7-dihydroxy) reference standard: overlaid the 199/201/213/215 series; found **213 present instead of the expected 215**, and **201 essentially absent while 199 present** → concluded an extra double bond/ketone placed unusually, localized to the D-ring (a "3α,16-ketone" hypothesis), pending confirmation by a synthetic standard. This example illustrates: (a) always cross-check core-pair reading against actual precursor mass, (b) use the 199/201/213/215 comparison against known references rather than absolute values alone, (c) an annotation that cannot be fully confirmed should be reported as a hypothesis pending standard confirmation, not as a final call.
