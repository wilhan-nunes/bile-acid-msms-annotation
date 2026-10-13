# Conjugate ("Cargo") Diagnostic Fragments

The conjugating group ("cargo": taurine, glycine, other amino acids, polyamines, sulfate, glucuronide, acetyl, etc.) is attached to the C24/C27 carboxyl (or, for alkamine cores, via an amide/amine linkage) through a bond that is among the first to break under CID. Because cargo groups usually contain nitrogen, they ionize efficiently and often carry a disproportionate share of fragment intensity ("the cargo takes a lot of the energy and gives you big fragments" — specialist heuristic). Use these fragments for Step 3 of the workflow.

## Amino-acid and amine conjugates

| Conjugate | Diagnostic ion(s) | Confidence / source |
|---|---|---|
| Taurine | **126.0225** (exact) | Confirmed (notebook-verified): `[Notebook p.16]` core cation C12H17+ 161.1325 co-occurs; 126.0225 independently well-known taurine immonium/fragment ion. **[Specialist heuristic — Transcript-STE004/UCSD9]**: "a dead giveaway... when you see that, that's a natural bile acid." Present in ~60% of mammalian bile acids per specialist experience. |
| Glycine | **76.0** (transcripts) / **76.04** (Transcript-STE010); related side-chain-plus-glycine fragment **158** (even mass) | **[Specialist heuristic]**. More common in primates/humans (glycine conjugation evolutionarily preceded taurine — see `nomenclature_glossary.md`). |
| Alanine | **90** | **[Specialist heuristic — Transcript-STE0xx]** "a big 90... a giveaway for alanine." |
| Lysine | **84, 130** | **[Specialist heuristic]**. Deoxycholyl-lysine shows unusually high cargo-fragment intensity because lysine is nitrogen-rich. |
| Putrescine (polyamine) | **172, 128, 154** (all even — nitrogen-bearing) | **[Specialist heuristic, corroborated by Mohanty2024-Cell's discovery of cholyl-putrescine/-cadaverine as a real, prevalent modification class, especially in felines/carnivores — see mmc4.xlsx "Polyamines_in_felines" sheet]**. Fragment set is essentially core-independent: "once you see one putrescine you've seen them all" — the bile-acid-core identity (e.g. deoxy- vs cholyl-) must then be resolved separately via the core-pair/dust ions. |
| Ornithine | Noted qualitatively, no confirmed exact mass in transcripts | **[Specialist heuristic, low confidence — flag as tentative]** |
| Cyclic dipeptide (e.g., Ala-Leu) | No universal fragment — matched by exact 4-fragment mass fit, case by case | **[Specialist heuristic]**: a genuinely novel cyclic-dipeptide-conjugated cholic acid (from a marine bacterium) was identified from scratch via exact-mass matching of 4 fragments with no prior literature precedent, later confirmed by chemical synthesis. This illustrates the fallback method (§"When no rule matches" in SKILL.md) rather than a reusable diagnostic ion. **Search C, H, N, O and S** when fitting a novel cargo: a plausible CHO/CHNO formula that stays 0.016–0.021 Da off is the sulfur signature (`stereochemistry_and_caveats.md` §2a; expert interview, Oct 5 2026). |

Formal amidate-confirmation rule from [Mohanty2026-AC]: identify the fragment equal to **precursor m/z − mass of the corresponding unmodified (free) bile acid** — this isolates true `[M+H]+` amidate forms and excludes adducts, in-source fragments, and multimers. Use this as a general cross-check for *any* amino-acid/amine conjugate, not just the specific ones tabulated above.

## Sulfate and glucuronide conjugates

- **Sulfate**: does not fragment off cleanly into a small universal marker the way taurine/glycine do; instead the *whole molecule* behaves like its non-sulfated parent but at faster retention time, and a loss of SO3H (−79.96) is diagnostic. `[Notebook p.45]`: "At low energy, the OH group @ the sulfate comes off first... Sulfated bile acids look like their non-sulfated parent, but at a much faster RT." Example verified pair: C24oic(OH)3·SO4H `[M+H]+` = 489.2517; ammonium adduct 506.2782 `[Notebook p.45, verified arithmetic]`. **Neither sulfate nor glucuronide fragments appear in negative mode per the notebook — search using [M+H]+ (positive mode) numbers.** `[Notebook p.45]`
- **Glucuronide**: "the sugar shows no fragments. Possible exception, a tiny 149.0986." Confirm a glucuronide in positive mode by looking for a **113** fragment. `[Notebook p.45–46]`. With a double conjugate (e.g., glycine + glucuronide), bile-acid-hydroxyl fragments are enhanced while ring fragments are suppressed `[Notebook p.46]`.
- Sulfur that is **not** a sulfate (e.g. a thioether or thiol in a novel cargo) gives no SO3 loss and no 97/80 ions; it shows up instead as a CHNO formula that is off by 0.016–0.021 Da — see the sulfur near-miss check, `stereochemistry_and_caveats.md` §2a. The sulfate rules here are unchanged.
- Both sulfate and glucuronide conjugates require exact-mass/precursor-based identification (via the "magic number" lookup approach) more than fragment-ion identification — treat these as **confirmed by precursor mass arithmetic**, not by a single diagnostic product ion, and always cross-check candidate formulas to 4 decimal places (see `stereochemistry_and_caveats.md` §"Mass-defect validation").

## Free (unconjugated) bile acids

Lack the 126/76/90/etc. cargo peaks entirely. The specialist notes comparatively few standards exist for free bile acids ("I don't have numbers for free... nobody's run any free bile acids") — treat free-acid annotations as **lower confidence by default** unless corroborated by precursor mass and the core-pair ions in `diagnostic_core_ions.md`. Free unconjugated trihydroxy bile acids show a dominant **355** side-chain-retained fragment (355 → 337 via −H2O → 319 via a second dehydration-type loss); dihydroxy free acids show **357.2788** as the corresponding fragment. `[Notebook p.41, best-effort/consistent-arithmetic]`

## Ammonium adducts

Taurine-conjugated bile acids commonly form prominent `[M+NH4]+` adducts in positive mode — sometimes more intense than the bare `[M+H]+`. **[Specialist heuristic — Transcript-UCSD9]**. The notebook independently notes an unresolved observation: "why do 514.2833 & 531.3099 not show the same bile acid patterns? Apparently we do not know why only some bile acid taurine conjugates show NH3 adducts" `[Notebook p.24]`.

**Two readings of adduct absence now coexist — weigh them, do not pick one silently:**
- *Older note* ([Specialist heuristic — Transcript-UCSD9], [Notebook p.24]): "there are known bile acids that don't form ammonium salts" — absence is an open question, **not** disqualifying, and says nothing about the structure.
- *Newer inference* ([Specialist heuristic — Revision-2026-09-21], `tentative`): a carboxylate (more generally an acidic anionic group) is more likely to be detected as an ammonium adduct, so an ammonium adduct that is **not seen among the co-eluting ions** suggests that group is **blocked** (e.g. a methyl ester or another substituent). "What we don't see is informative." Full procedure, the three-outcome logic and the mobile-phase caveat are in `dust_region_rules.md` §5; `scripts/adduct_context.py` executes it.

- *General rule, 2026-10-12* ([Specialist heuristic — Revision-2026-10-12]): **we see ammonium adducts when a free carboxylic acid is present.** This is now the default reading; the older note above is the competing explanation that caps the tier, not a reason to ignore the absence.

Practical consequence: state whether the data could have shown the adduct at all, and never use it alone to name a substituent. But **do use it to rank candidates** for an unresolved cargo or sub-unit: count free acidic groups per candidate on the whole molecule; with an informative absence, candidates with a free –COOH (e.g. a free hydroxy-amino acid) are disfavoured/ruled out and blocked candidates (esters, amides, lactones) are favoured; with the adduct present, the reverse — unless an acidic group shared by every candidate (taurine sulfonate, a free C-24 COOH) already explains it. Tiers and the worked example (cholyl-Met-C₆H₁₃NO₃, scan 5499) are in `dust_region_rules.md` §5a. Do not write "none of the candidates is supported over the others" without having applied this check.

Diagnostic delta for ammonium vs. water adduct/loss confusion: **NH3 = 17.0266, H2O = 18.0106, difference 0.9840** — use this to distinguish an NH3-adduct series from a dehydration series when peaks are close in nominal mass. `[Notebook p.28, exact figures given in source]`. Ketone-bearing taurine conjugates more readily form ammonia adducts than their hydroxy isomers (which instead tend to lose an additional water). `[Notebook p.28]`

## Odd/even mass-parity nitrogen check (first-pass conjugate screen)

Ordinary bile-acid core/"dust" fragments (no nitrogen) are almost always **odd** nominal mass. One nitrogen atom in a fragment flips parity to **even**; two nitrogens flip it back to odd; three nitrogens flip it even again. Scanning a peak list for an even-mass fragment amid an otherwise-odd series is the fastest first-pass flag that a nitrogen-bearing cargo (amino acid, polyamine, or unusual N-substituent) is present, before identifying which one. **[Specialist heuristic, emphasized repeatedly — esp. Transcript-STE004]**. Always combine with the mass-defect/proton-count check in `stereochemistry_and_caveats.md` before accepting a peak as real signal vs. noise.

Sulfur does not change this parity rule (S has an even nominal mass and even valence), so an S-bearing cargo fragment follows the nitrogen count alone; locate sulfur by exact mass instead (`stereochemistry_and_caveats.md` §2a).
