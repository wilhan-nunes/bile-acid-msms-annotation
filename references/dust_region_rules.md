# Dust-Region Consistency Test, Mass-Defect Outliers, and the Ammonium-Adduct Inference (incl. candidate ranking, §5a)

Source for every rule below: **[Specialist heuristic — Revision-2026-09-21]** (see `citations.md`) unless another tag is given. Confidence ceiling for anything derived only from this file: **`probable`** — and `tentative` for the two inferences flagged below. None of it has been validated against a real acquisition with known standards.

These rules answer one question that comes *before* any hydroxylation-count, carbon-count or position call: **is there any evidence at all that this spectrum is a bile acid?** They are executed by `scripts/dust_region.py` (deterministic) and consumed by workflow Step 1 in `SKILL.md`. Polarity scope: **positive mode** (see `stereochemistry_and_caveats.md` §6).

This file only counts and classifies the dust ions; it does not interpret their *shape*. Once a spectrum passes this consistency check, the same dust ions (chiefly the 157/159/161 triplet) are read again for their relative-intensity pattern in Step 5/6 — see `hydroxylation_position_rules.md` §A and the fingerprint library at `references/fragment_pattern_fingerprints.md` / `references/diagnostic_fragment_patterns.json`.

## 1. Definition — the counting window

For the *counting* and *parity* tests in this file, "dust" is **m/z 100–250**. (`hydroxylation_position_rules.md` and `nomenclature_glossary.md` describe the dust more loosely as ~80–300; that wider description is still fine for prose, but a peak only counts toward the ≥7 test if it lies in 100–250.) The window, the count and the intensity floor below are parameters of `scripts/dust_region.py`, not physical constants.

## 2. Odd-mass rule for ring-derived ions

Ions derived from the A/B/C/D steroid ring system carry no nitrogen and are even-electron, so they have **odd nominal mass** (e.g. 161.1325, 201.163, 213.163). One nitrogen flips the parity to even (this is the same principle as the cargo screen in `conjugate_fragments.md` §"Odd/even mass-parity nitrogen check").

- **Step 0 — isotopologues.** A peak ~1.0034 above a stronger peak (intensity ≤ 0.6× the parent) is that ion's ¹³C peak, not a fragment. It is set aside *before* anything else is decided; otherwise it reads as an even-mass ion or as a mass-defect outlier. (Found on real data: in a cholic acid [M+NH4]+ spectrum, 214.1665 and 246.1558 were the ¹³C peaks of 213.1636 and 245.1537 and would otherwise have been "excluded as leaks".)
- A dust peak that is odd-mass **and** fits a C/H/O formula → counted as a **ring-derived** ion.
- A dust peak that is even-mass and fits only with nitrogen (and optionally sulfur) → set aside as **nitrogen-bearing (cargo-like)**. It does not count toward the ≥7 and is handed to Step 3.
- A dust peak that fits **no** C/H/N/O/S formula → a **mass-defect outlier** (§4).

Implementation note: a C/H/O even-electron cation always has odd nominal mass, so the code assigns formulas rather than rounding m/z to an integer — this avoids mis-reading parity for oxygen-rich ions whose defect is small or negative.

## 3. Decision matrix — does the evidence support a bile acid?

"Diagnostic pair" = the dehydrated-core ion pair (337/319, 339/321, …; `diagnostic_core_ions.md` §1), i.e. a core-class screening query fired. "Dust passes" = **≥ 7 ring-derived ions** in 100–250 above the intensity floor.

| Diagnostic pair | Dust | Verdict |
|---|---|---|
| present | passes | Bile-acid evidence present; grade with the normal tiers. |
| present | absent / <7 | **Still a bile acid.** Record the missing dust; every dust-ratio rule (`hydroxylation_position_rules.md` §A–B) cannot fire, so those calls are `unresolved`. Likely cause: energy diverted to the cargo. |
| absent | passes | **Bile-acid-like, from the dust alone → at most `tentative`.** This path exists because a large cargo (e.g. a polyamine) can take the energy that would otherwise make the pair. The bile-alcohol and non-bile-acid-steroid confounds (`diagnostic_core_ions.md` §3, `hydroxylation_position_rules.md` §D last rows) **must** be checked before reporting; dust alone cannot separate a bile acid from a bile alcohol. |
| absent | fails | Report exactly: **"The data are not consistent with anything we know about bile acids at the moment."** Do not propose a structure. |

The "absent / fails" wording is a statement about *current knowledge*, not a proof that the compound is not a bile acid.

## 4. Mass-defect outliers — leak or cargo?

Along a homologous series the decimal part of the exact mass rises smoothly with the hydrogen count (`stereochemistry_and_caveats.md` §2). A dust ion whose decimal fits no plausible formula (the specialist's example: a fragment near ".6") is treated according to what the precursor is:

| Precursor | Interpretation of an outlier | Action |
|---|---|---|
| Consistent with an **unconjugated** bile acid | Cannot be from this molecule — a **leak from a co-eluting compound** | **Exclude from the interpretation.** If a feature table is supplied, cite any co-eluting feature (or an in-source-fragment flag) that could explain it. |
| Consistent with a **conjugated** bile acid: precursor − free bile acid = a cargo row of `references/bile_acid_deltas.tsv`, or (`conjugated_unlisted`) a residual in no row that has a plausible C/H/N/O/S formula, against a core that agrees with the core pair / Step 0 ladder | May come from the **cargo (conjugated portion)** | Keep as a candidate cargo ion; route to `conjugate_fragments.md` and SKILL.md Step 3 (for an unlisted cargo, reason about it beyond the table) and test it there. If no cargo explains it, list it as unexplained. |
| Matches neither / precursor unknown | Cannot tell | Report as unresolved; neither exclude nor adopt. |

"Conjugated vs unconjugated" is decided by mass arithmetic against the free-bile-acid ladder and the cargo rows of `references/bile_acid_deltas.tsv` (amidation, sulfation, phosphorylation, glycosylation, acyl) — not by a raw precursor-size cutoff, because a large unconjugated C27/C28 acid is not "large" in the cargo sense. The adduct is taken from the measured MS1 ion form when available; else from the feature table's ion-identity label (`best ion`/`adduct`, stated as the source in the report); otherwise `[M+H]+`, `[M+NH4]+` and `[M+Na]+` are all tried, and only a *free-versus-conjugated* disagreement between them makes the result `ambiguous` (they may agree on "conjugated" while naming different cargos). Every match is listed: isobaric pairs such as C24 + glycine versus C23 + alanine are reported together and never collapsed to one. The ladder can also match an unrelated mass by coincidence (about 9 % of random precursors with three adducts tried, about 4.5 % with one measured adduct), so read the listed match, not just the label. A C/H/O cargo (acyl, hexose, glucuronide) is a CH2/O/H2 combination: its match has the same composition as a free acid, is flagged `isobaric_with_free_acid`, and is `ambiguous` when that free acid is on the ladder (a core hint only records `preferred`). With no listed match, a core hint allows `conjugated_unlisted` (`residual_candidates`); without a hint the residuals are listed and the class stays `unknown`.

## 5. Ammonium adduct — what it does and does not tell you *(inference: `tentative`; candidate ranking: see §5a)*

Statement from the specialist: a carboxylate is more likely to be detected as an **ammonium adduct**; if the ammonium adduct is **not seen**, the carboxylate is **blocked** (for instance by a methyl group or another substituent). "What we don't see is informative as well." Within all the ions that **co-elute**, check whether the ammonium adduct is there — it is more likely to sit on a molecule with some negative charge to pair with.

**General rule, restated by the specialist on 2026-10-12** `[Specialist heuristic — Revision-2026-10-12]`: *we see ammonium adducts when a free carboxylic acid is present.* An `[M+NH4]+` that is absent from the co-eluting ions therefore argues that the molecule carries **no free carboxylic acid** — every carboxyl is amidated, esterified, or otherwise blocked. This is not only a remark about the precursor; it is a **structural constraint that must be used to rank candidate structures** whenever the spectrum leaves several candidates with the same formula (§5a).

How the skill applies it:

1. **Scope.** Applied to any group that can carry a negative charge and pair with NH₄⁺: a free carboxylate, the SO₃⁻ of taurine (or another sulfonate), a sulfate, or a phosphate *(report reviewers, Oct 12 2026)*.
2. **Where to look**, in this order: (a) the ion-form assessment says the precursor *is* `[M+NH4]+`; (b) the feature table's ion-identity annotation / correlation group; (c) a co-eluting feature at Δm/z +17.0265 above `[M+H]+` (NH₄⁺ − H⁺ = 18.0338 − 1.0073); (d) the MS1 scan at the same retention time.
3. **Three outcomes plus one.** *Present* → an unblocked acidic group is plausible. *Absent* (and the data could have shown it) → no free carboxylic acid is expected (the group is blocked or absent); report as **tentative** on its own, and then **apply it to the candidate list (§5a)**. *Not assessable* (no MS1 and no feature table, or the precursor's own feature could not be found) → **infer nothing.** *Ambiguous* (only the lower partner at −17.0265 was found — the precursor may itself be the ammonium adduct, or the lower ion may be an in-source fragment).
4. **Mobile phase.** Absence is informative only if the mobile phase supplied ammonium. When the mobile phase is **not stated, do not ask: assume it contains some ammonium** (most acetonitrile-containing LC buffers do) and say in the report that this was *assumed, not given* *(report reviewers, Oct 12 2026)*. `--mobile-phase-ammonium yes|no|unknown`: `yes` = confirmed, `unknown` = assumed present (default), `no` = known to lack ammonium → absence reported as **not informative**.
5. **Use it as a consistency check — a trend, not a rule** *(report reviewers, Oct 12 2026)*. A present `[M+NH4]+` suggests a group that can carry a negative charge (free carboxylate, taurine SO₃⁻ or another sulfonate, sulfate, phosphate). An absent `[M+NH4]+` suggests the carboxylate is blocked (amide, ester) and the molecule lacks taurine, sulfate, phosphate or a similar acidic group. Compare this with the annotation, never as standalone proof:

   | Ammonium state | Annotation | Report |
   |---|---|---|
   | absent (informative) | has a free COOH, a sulfate or a phosphate | **flag**: inconsistency to look at |
   | present | every acidic group is blocked (no free COOH, no sulfonate/sulfate/phosphate) | **flag**: inconsistency to look at |
   | absent (informative) | taurine conjugate | **note only**, no flag: "taurine conjugates do not always show NH4+ adducts" (Notebook p.24) |
   | consistent / not informative / not assessable | any | nothing to flag |

   Flags go in the report (Section 6, and the exclusionary/cargo tables where they bear on a candidate); on their own they never change a tier. `scripts/adduct_context.py: ammonium_consistency()` applies this table.
6. **This supersedes the older "not universal" note** in `conjugate_fragments.md`: the observation that some bile acids form no ammonium salts (Notebook p.24) is still recorded there as the competing explanation, but since 2026-10-12 the specialist's general rule (free carboxylic acid → ammonium adduct seen) is the default reading, and absence is used to rank candidates (§5a).

### 5a. Using the ammonium result to rank candidate structures *(added 2026-10-12)*

The ammonium result is wasted if it is only reported as a stand-alone row. Whenever the fragment evidence fixes an elemental formula (of the whole molecule, or of a cargo / sub-unit) but leaves its identity open, **apply the ammonium result to every candidate before writing "none is supported over the others".**

1. **Count free acidic groups per candidate, on the whole intact molecule.** Write each candidate as the complete structure (bile-acid core + every cargo unit, with the linkages the fragments support) and count the groups that could pair with NH₄⁺: free –COOH (on the bile-acid side chain if it is *not* amidated/esterified, and on any cargo or sub-unit), –SO₃H (taurine, sulfate), glucuronide –COOH, phosphate. An amide-linked bile acid has *no* free C-24 COOH; an amino acid whose C-terminus is amidated to the next unit or esterified has *no* free COOH at that terminus.
2. **Sort the candidates into two groups**: *free acid* (≥ 1 free acidic group) and *blocked* (none — esters, amides, lactones, alcohols).
3. **Apply the observed ammonium state:**

| Ammonium state (§5) | Mobile phase | Free-acid candidates | Blocked candidates | Tier of the ranking |
|---|---|---|---|---|
| `absent`, informative | `yes` (ammonium confirmed) | **ruled out** — exclusionary row in Section 4 | **favoured** | `probable` for "no free carboxylic acid"; the specific blocked candidate stays `tentative` unless other ions single it out |
| `absent`, informative | `unknown` (ammonium **assumed**, not stated) | **disfavoured** (worded "disfavoured — would be ruled out if the mobile phase is confirmed to contain ammonium") | **favoured** | `tentative`; say the mobile phase was assumed — do not ask |
| `absent` | `no` | not affected | not affected | nothing inferred |
| `present` | any | **favoured**, unless an acidic group common to *all* candidates (e.g. a taurine sulfonate, a free bile-acid C-24 COOH) already explains the adduct | disfavoured under the same proviso | `tentative` |
| `ambiguous` / `not_assessable` | — | not affected | not affected | nothing inferred; say so in Section 6 |

4. **When the rule does not discriminate**, say why: all candidates carry the same number of free acidic groups (e.g. every candidate is a taurine conjugate, so the sulfonate explains an adduct regardless), or the result is uninformative.
5. **Never use it to name the blocking group.** Absence tells you a carboxyl is blocked; it does not tell you by what (methyl/ethyl/propyl ester, amide, lactone). Pick among blocked candidates only with fragment evidence (e.g. a neutral loss of the alcohol, C₂H₄ / C₂H₆O for an ethyl ester; C₃H₆ / C₃H₈O for a propyl ester).
6. **Weigh the competing explanation** recorded in `conjugate_fragments.md` §"Ammonium adducts" (some bile acids — notably some taurine conjugates — do not show NH₃ adducts for unknown reasons, Notebook p.24). It keeps the ranking from exceeding the tiers in the table; it does not cancel it.

**Worked example (real report, scan 5499, `20240909_Erin_CirMiceBApos_771_StomachConts_618_T8.mzML`).** Precursor 669.4142, measured `[M+H]+`, C₃₅H₆₀N₂O₈S = cholic acid + Met + a C₆H₁₃NO₃ unit. `[M+Na]+` 691.3961 and `[M+K]+` 707.3701 were found in the same MS1 scan, so the MS1 could have shown `[M+NH4]+` (686.4408) — it was **absent**. The C₆H₁₃NO₃ unit bonds through its own N to Met's carbonyl, so the cholic C-24 COOH and the Met COOH are both amidated; the only possible free carboxyl is on the C₆ unit. Candidates:
- hydroxy-leucine / hydroxy-isoleucine, hydroxy-norleucine → free COOH → **disfavoured** (would be ruled out with an ammonium-containing mobile phase);
- threonine ethyl ester, serine propyl ester (and other O-alkyl esters of a hydroxy amino acid) → blocked → **favoured**.
The v3 report correctly listed the ammonium absence as X10 but then wrote "None is supported over the others" for the C₆ unit; under this rule the four candidates go in the Section 4 cargo-evidence table under "Identity of the C₆H₁₃NO₃ unit": the two esters as *favoured* and the two free hydroxy-amino acids as *disfavoured*, each citing the ammonium row, at `tentative` (mobile phase unknown) — or, with an ammonium-containing mobile phase, the free acids move to the exclusionary table as ruled out and the ester call becomes `probable` for "no free carboxylic acid". Section 3 then says only *"an ester favoured; which ester unresolved — see A…"*, and Section 6 says only that the specific ester remains open and what would settle it.

Polarity: **positive mode only.** In negative mode the analogous adduct question is `[M−H]⁻` versus formate/acetate adducts (King 2000, Table III note — see `primary_literature_ms_data.md` §1), and no rule for it is written here.

## 6. Worked illustration (synthetic — not a real spectrum)

Free trihydroxy bile acid, `[M+H]+` precursor 409.2949 (M = 408.2876):

- Diagnostic pair 337.25/319.24 present, ring ions at 105.07, 107.09, 119.09, 121.10, 133.10, 135.12, 145.10, 147.12, 159.12, 161.13, 173.13, 175.15, 187.15, 201.16, 213.16 (all odd) → pair present, dust passes → bile acid; positions then graded by `hydroxylation_position_rules.md`.
- Same precursor, but the dust also contains a peak at m/z 155.60 → no C/H/N/O/S formula fits; the precursor equals a free trihydroxy acid, so the peak is **excluded as a co-eluting leak**.
- Same peak at m/z 155.60 but precursor 516.3 (= free trihydroxy acid + 107.0041 = taurine amide, as `[M+H]+`, nominal) → the peak is kept as a **candidate cargo ion** and sent to Step 3.

## 7. What real data showed (GNPS2 job MSV000094515, features 122 / 356 / 949)

Recorded so the next reader knows what has, and has not, been checked. **This is a smoke test on three spectra, not validation.**

- Feature 122 (library: cholic acid `[M+NH3+H]+`, precursor 426.3203): diagnostic pair present, 24 ring ions, ammonium found via the feature table's own ion-identity label.
- Feature 356 (library: glycocholic acid, 466.3150): the even-mass **158** glycine fragment (`C7H12NO3+`, cf. `conjugate_fragments.md`) was set aside as nitrogen-bearing by the parity logic, unprompted; two outliers (171.7336, 187.961) were kept as candidate cargo ions per §4 — neither has been identified.
- Feature 949 (library: 12-ketodeoxycholic acid-type, `[M+H]+` 391.28): a co-eluting `[M+NH4]+` partner was found, area ratio ≈ 1.5.
- Not yet tested: a spectrum with no diagnostic pair but a passing dust (the dust-only path), a real negative-mode spectrum, a real "not consistent" spectrum, and any acquisition with a known standard.

