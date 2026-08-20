# Core Skeleton Reference — `assets/structures.pdf` [Structures]

> The diagrams described below are bundled with this skill at `assets/structures.pdf`; open that file when a visual check of ring/substituent positions is needed.

Generic bile-acid-core skeleton diagrams with substitutable positions, used to translate a fragment-based annotation (hydroxylation count/position + carbon count + conjugate) into a structural description. All rings drawn in the standard steroid A(-B-C-D) orientation; substituent positions are labeled X1–X5 (each independently H or OH) plus R for the terminal side-chain group.

## Skeleton families

1. **C23 bile acid core** — side chain one carbon shorter than standard; terminal group `C(=O)R` directly off the D-ring methyl-bearing carbon (no extra CH2 relative to C24). Positions X1 (ring A, ~C3), X2 (ring B, ~C6/7), X3 (ring B/C junction region), X4 (ring C, ~C12), X5 (D-ring/side-chain-proximal, ~C23) each independently H or OH. R = OH (free acid) / Tau / Gly / amine.
2. **C24 bile acid core** — the standard cholanic-acid skeleton (cholic/CDCA/DCA family); same X1–X5 substitution pattern as C23 but with one additional side-chain CH2 before the `C(=O)R` terminus. This is the reference skeleton that all core-pair ions in `diagnostic_core_ions.md` and the C24 rows of `carbon_count_massql_table.md` are built from.
3. **C24 alkamine bile acid core** — the C24 skeleton with the side-chain terminus drawn as a **free carboxylic acid** (`-COOH`) while the amine cargo (`RHN-`) is attached instead at ring position X1 (the ring-A position, ~C3) via an amide/amine linkage rather than at the side-chain carboxyl. This is a structurally distinct conjugation mode from the standard taurine/glycine amidates (which conjugate at the side-chain carboxyl) — do not conflate an "alkamine" hit (`carbon_count_massql_table.md` C24-alkylamine rows) with an ordinary ring-hydroxylated + side-chain-amidated bile acid; the nitrogen is on the ring, not the tail.
4. **3-Aceto C24 dihydroxy bile acid core (C26)** — the C24 dihydroxy skeleton with an additional **C-C-bonded acetyl group** (`CH3-C(=O)-`, not an ester) fused directly onto ring position X1 (~C3), alongside a retained 3-OH. Net carbon count C26 (C24 + 2 carbons from the acetyl). Matches `[Notebook p.19, p.51]`'s "3-aceto bile acid" structures (435.3105 parent ion family) and the `Aceto dihydroxy` MassQL row in `carbon_count_massql_table.md`.
5. **C27 bile acid core** — side chain three carbons longer than C24 (cholestanoic-acid-type), with an extra branch methyl retained in the side chain before the `C(=O)R` terminus; same X1–X5 ring-substitution labeling as C24. This is the skeleton behind all C27 entries in `carbon_count_massql_table.md` and the extensive `[Notebook p.32–39, 43]` C27oic fragment series (mono- through pentahydroxy).
6. **C28 side-chain-hydroxylated variants** (bile alcohols, not acids) — three drawn variants, each retaining the standard tetracyclic ring system with **no ring substituents drawn** (X1-style ring positions not enumerated in this diagram set — ring hydroxylation must be assessed separately via `hydroxylation_position_rules.md`) but differing in the number of hydroxyls on the terminal branched side chain:
   - 1-hydroxyl on side chain: side chain terminates `-CH(CH3)-CH(CH3)-CH2-OH`
   - 2-hydroxyl on side chain: terminal `-CH(CH3)-CH(CH3)-CH(OH)-CH2-OH`-type vicinal diol
   - 3-hydroxyl on side chain: terminal triol
   These map directly to the C28-bile-alcohol query rows in `carbon_count_massql_table.md` (121/123/125 + 139/141/143 ion pairs) and to `[Notebook p.44]`'s pentahydroxy C28 bile alcohol example (2-OH side chain).

## Substituent key (as drawn in `[Structures]`)

- **X1, X2, X3, X4, X5** = independently H or OH (ring positions; exact numbering follows standard steroid convention — X1 nearest ring A/C3, progressing toward the D-ring/side chain at X5). When reporting an annotation, map the specific ring positions identified via `hydroxylation_position_rules.md` (e.g., "3,7,12-trihydroxy") onto this X1–X5 framework for a structural description, but do not assume a fixed one-to-one numeric mapping beyond what's stated in the diagram (the PDF diagram does not itself give explicit 3/6/7/12/16/23-style numbers — cross-reference with `nomenclature_glossary.md`'s standard steroid numbering when precision is needed).
- **R** = OH (free/unconjugated acid) / Tau (taurine amide) / Gly (glycine amide) / amine (other amino acid or polyamine amide) — use the conjugate identity established via `conjugate_fragments.md` to fill in R.

## How to use this file in an annotation report

After Steps 1–5 of the workflow (core-pair confirmation, hydroxylation count, conjugate ID, carbon count, position) have been completed, use this file only to phrase the **structural description** of the call (e.g., "consistent with a C24 bile acid core, dihydroxy, taurine-conjugated at the side-chain carboxyl — i.e. skeleton family 2 above with R = Tau") — this file does not itself provide new diagnostic evidence beyond what the other reference files establish; it is a translation layer from fragment-based conclusions to skeleton nomenclature.
