# Dust-Region Consistency Test, Mass-Defect Outliers, and the Ammonium-Adduct Inference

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
| Consistent with a **conjugated** bile acid (precursor − free bile acid = a known cargo mass) | May come from the **cargo (conjugated portion)** | Keep as a candidate cargo ion; route to `conjugate_fragments.md` and test it there. If no cargo explains it, list it as unexplained. |
| Matches neither / precursor unknown | Cannot tell | Report as unresolved; neither exclude nor adopt. |

"Conjugated vs unconjugated" is decided by mass arithmetic against the free-bile-acid ladder and the cargo deltas — not by a raw precursor-size cutoff, because a large unconjugated C27/C28 acid is not "large" in the cargo sense. The adduct is taken from the measured MS1 ion form when available; else from the feature table's ion-identity label (`best ion`/`adduct`, stated as the source in the report); otherwise `[M+H]+`, `[M+NH4]+` and `[M+Na]+` are all tried, and only a *free-versus-conjugated* disagreement between them makes the result `ambiguous` (they may agree on "conjugated" while naming different cargos). Every match is listed: isobaric pairs such as C24 + glycine versus C23 + alanine are reported together and never collapsed to one. The ladder can also match an unrelated mass by coincidence (a few percent of random precursors), so read the listed match, not just the label.

## 5. Ammonium adduct — what it does and does not tell you *(inference: `tentative`)*

Statement from the specialist: a carboxylate is more likely to be detected as an **ammonium adduct**; if the ammonium adduct is **not seen**, the carboxylate is **blocked** (for instance by a methyl group or another substituent). "What we don't see is informative as well." Within all the ions that **co-elute**, check whether the ammonium adduct is there — it is more likely to sit on a molecule with some negative charge to pair with.

How the skill applies it:

1. **Scope.** Applied to any acidic anionic group that could pair with NH₄⁺ — carboxylate, and for taurine conjugates the sulfonate (a skill-side generalisation, made because taurine conjugates are the ones the notebook notes forming NH₃ adducts; confirm with the specialist).
2. **Where to look**, in this order: (a) the ion-form assessment says the precursor *is* `[M+NH4]+`; (b) the feature table's ion-identity annotation / correlation group; (c) a co-eluting feature at Δm/z +17.0265 above `[M+H]+` (NH₄⁺ − H⁺ = 18.0338 − 1.0073); (d) the MS1 scan at the same retention time.
3. **Three outcomes plus one.** *Present* → an unblocked acidic group is plausible. *Absent* (and the data could have shown it) → the group is probably blocked or absent; report as **tentative**. *Not assessable* (no MS1 and no feature table, or the precursor's own feature could not be found) → **infer nothing.** *Ambiguous* (only the lower partner at −17.0265 was found — the precursor may itself be the ammonium adduct, or the lower ion may be an in-source fragment).
4. **Do not over-read absence.** It is only informative if the mobile phase supplied ammonium. The mobile-phase composition is a required input for this inference (`--mobile-phase-ammonium yes|no|unknown`); with `unknown` the absence is still reported but carries that caveat, and with `no` it is reported as **not informative**.
5. **This supersedes the older "not universal" note** in `conjugate_fragments.md` only in emphasis: the observation that some bile acids form no ammonium salts (Notebook p.24) is still recorded there and is now the competing explanation to weigh against "blocked carboxylate".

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

