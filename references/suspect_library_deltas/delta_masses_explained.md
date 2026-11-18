# Delta masses between suspect and library-annotated spectra

Source: the nearest neighbor suspect spectral library, Nature Communications 14:8488 (2023), doi:10.1038/s41467-023-44035-y (Supplementary Data 2, with formulas checked against the delta masses). A *suspect* is an unannotated spectrum linked in a molecular network to a library-annotated spectrum with a non-zero precursor mass difference. **delta = suspect minus library-annotated compound**: positive = the unknown is heavier (gain), negative = lighter (loss). `count` = occurrences of the delta in the library (the paper's frequency measure; the paper kept only deltas with count >= 10, so a delta missing here is infrequent, not impossible).

Candidates are matches of the calibrated delta to Unimod and a manually curated list, not confirmed assignments; several can share one delta. Each is written `formula change: rationale`. `(reverse)` means the listed entry is the opposite direction (e.g. a loss matched to a known addition). `A>B` = amino-acid substitution (peptides only). Formulas whose mass disagreed with the delta were dropped, and 3 with the wrong sign were flipped and marked `(sign-corrected)`. 852 of 1350 deltas have neither rationale nor formula (the paper's 852 unexplained); they are listed in `delta_masses.tsv` only.

## 0. Interpretations stated in the paper's text (17 deltas)

| delta | paper-stated interpretation |
|---:|---|
| -79.967 | phosphate loss (paper gives -79.966); one of only two explained offsets near -80 Da |
| -79.957 | sulfate loss; one of only two explained offsets near -80 Da |
| -42.010 | loss of an acetyl group; paper example: acetylcarnitine-related suspect that is actually carnitine |
| -30.010 | CH2O (e.g. methoxy loss); paper examples: apratoxin Tyr(OMe) replaced by Phe; pentose vs hexose in flavonoid glycosides |
| -28.031 | C2H4 (e.g. di(de)methylation or (de)ethylation); paper example: apratoxin A, dimethylation difference |
| -26.015 | C2H2, or CH2 + C loss (complex); paper example: apratoxin A with Pro replaced by N-methylalanine and a different starter unit |
| -18.011 | H2O (water gain or loss) |
| -15.995 | O (e.g. (de)oxidation or (de)hydroxylation) |
| -14.016 | CH2 loss (e.g. missing methyl); paper examples: apratoxin with unmethylated tyrosine, azithromycin analog (tentatively the cladinose methoxy) |
| -12.036 | NOT loss of C (12.000): C2H4 lost with O gained; paper example: hexanoylcarnitine -> 3-hydroxybutyrylcarnitine |
| -2.016 | gain or loss of 2H (e.g. a double bond or ring); paper example: hexanoylcarnitine - 2.016 = hexenoylcarnitine (C6:1) |
| +2.016 | gain or loss of 2H (e.g. a double bond or ring); most common offset in the library |
| +5.955 | gain of one C with loss of six H; paper example: hexanoylcarnitine -> benzoylcarnitine |
| +14.016 | CH2 (e.g. (de)methylation) |
| +15.995 | O (e.g. (de)oxidation or (de)hydroxylation); paper example: hexanoylcarnitine + 15.995 = 3-hydroxyhexanoylcarnitine |
| +18.010 | H2O (water gain or loss) |
| +28.031 | C2H4 (e.g. di(de)methylation or (de)ethylation) |

## 1. With a rationale: modification, adduct, loss, monomer or other (338 deltas)

| delta | count | candidates (formula change: rationale) |
|---:|---:|---|
| -324.106 | 96 | -C12H20O10: Lactosylation (reverse) |
| -308.112 | 47 | -C12H20O9: Hex1dHex1 (reverse) |
| -294.095 | 27 | -C11H18O9: Hex Pent (reverse) |
| -266.261 | 177 | -C18H34O: stearoylation (reverse) |
| -238.230 | 240 | -C16H30O: Palmitoylation (reverse) |
| -236.213 | 60 | -C16H28O: palmitoleyl (reverse) |
| -224.250 | 16 | -C16H32: Brij 58 synthetic polymer terminus (reverse) |
| -210.199 | 58 | -C14H26O: Myristoylation (reverse) |
| -192.063 | 79 | -C7H12O6: Heptose (reverse) |
| -180.064 | 76 | -C6H12O6: hexose analog and water loss (reverse) / beta-tyrosine (reverse); D-Tyrosine (reverse); N-methyl-HydroxyPhenylGlycine (reverse) |
| -178.048 | 31 | -C6H10O6: Gluconoylation (reverse) |
| -176.106 | 86 | -C8H16O4: PEG repeat unit x4 (reverse) |
| -176.070 | 153 | -C7H12O5: Sugar analog (hexose+2*deoxyhexose-pentose-deoxyhexose) (reverse) / N-methyl-2,3-dehydrophenylalanine (reverse) |
| -176.032 | 30 | -C6H8O6: Glucuronidation (reverse); hexuronic acid (reverse) |
| -174.126 | 17 | -C9H18O3: PPG repeat unit x3 (reverse) |
| -168.188 | 122 | -C12H24: Brij 35 synthetic polymer terminus (reverse) |
| -166.172 | 77 | Phenyl-lactate (reverse) |
| -166.049 | 22 | -C6H6N4O2: N-(4-methoxy-6-methyl-1,3,5-triazin-2-yl)formamide loss |
| -162.052 | 1060 | -C6H10O5: Glucuronidation (reverse); Hexose (reverse) |
| -162.033 | 73 | caffeic acid (reverse) |
| -152.011 | 52 | -C7H4O4: 3,4,5-Trihydroxybenzoic acid (reverse) / 4-Chloro-Threonine (reverse) |
| -148.038 | 283 | -C5H8O5: glycosyl-L-hydroxyproline (reverse) |
| -146.058 | 624 | -C6H10O4: Fucose (reverse) |
| -146.039 | 63 | -C9H6O2: hydroxycinnamyl (reverse) / p-coumaric acid (reverse) |
| -144.043 | 62 | -C6H8O4: Condensation product of 3-deoxyglucosone (reverse); S-(2-dimethylsuccinyl) cysteine (reverse) |
| -132.079 | 264 | -C6H12O3: PEG repeat unit x3 (reverse) |
| -132.042 | 423 | -C5H8O4: Pentose (reverse) |
| -130.136 | 17 | norspermidine (reverse) |
| -129.044 | 36 | -C5H7NO3: monoglutamyl (reverse); nan (reverse); Nmethylmaleimidehydrolysis (reverse); Photo-induced Proline adduct (reverse) |
| -122.036 | 26 | -C7H6O2: Carboxyethylpyrrole (reverse) |
| -116.084 | 93 | -C6H12O2: PPG repeat unit x2 (reverse) |
| -116.011 | 22 | -C4H4O4: S-(2-succinyl) cysteine (reverse) |
| -113.084 | 51 | -C6H11NO: Acetyldeoxyhypusine (reverse); Serine (reverse) |
| -112.053 | 55 | -C6H8O2: Acrolein addition +112 (reverse) |
| -108.021 | 48 | -C6H4O2: 2-ammonio-6-[4-(hydroxymethyl)-3-oxidopyridinium-1-yl]- hexanoate (reverse) |
| -104.028 | 26 | -4C[13],-4H,-3O (unchecked): Succinic anhydride labeling reagent, heavy form (+4amu, 4C13), N-term & K (reverse) / -C7H4O: labeling reagent light form (N-term & K) (reverse) |
| -100.124 | 27 | (2R,3R)-2,3-diaminobutyric acid (reverse); (2S)-2,3-diaminobutyric acid (reverse); (2S,3S)-2,3-diaminobutyric acid (reverse); 2,4-diaminobutyric acid (reverse); D-2,4-diaminobutyric acid (reverse) |
| -100.016 | 21 | -C4H4O3: Methylmalonylation on Serine (reverse); Succinic anhydride labeling reagent light form (N-term & K) (reverse) |
| -99.064 | 54 | -C5H9NO: Hydrolysis, cleavage |
| -98.074 | 35 | -C6H10O: Acetone chemical artifact (reverse) |
| -96.058 | 32 | -C6H8O: Reduced acrolein addition +96 (reverse) |
| -94.042 | 51 | -C6H6O: Dehydroalanine (from Tyrosine) |
| -90.048 | 101 | -C7H6: Dealkylation, dearylation, debenzylation; AA substitution F>G |
| -88.053 | 488 | -C4H8O2: PEG repeat unit x2 (reverse) |
| -86.037 | 135 | -C4H6O2: Alkyl ester/carboxyl loss |
| -86.000 | 66 | -C3H2O3: Malonylation (reverse) / Serine analog (reverse) |
| -83.074 | 25 | -C5H9N: nan (reverse) |
| -83.025 | 36 | -C3H3N2O: nan (reverse) |
| -82.078 | 543 | -C6H10: nan (reverse) |
| -82.042 | 56 | -C5H6O: nan (reverse); NHS-Diazirine crosslinker (reverse) |
| -82.005 | 33 | -C2N3O: nan (reverse) / -C4H2O2: nan (reverse) |
| -81.071 | 44 | -C6H9: nan (reverse) |
| -80.062 | 130 | -C6H8: nan (reverse) |
| -79.967 | 117 | -HO3P: Phosphorylation (reverse) |
| -79.957 | 121 | -O3S: O-Sulfonation (reverse) |
| -78.992 | 33 | -HNO4: nan (reverse) |
| -78.047 | 72 | -C6H6: 2,5-dimethypyrrole (reverse); nan (reverse) |
| -78.031 | 38 | -C2H6O3: nan (reverse) / -H4N3O2: nan (reverse) |
| -78.011 | 92 | -C3N3: nan (reverse) / -C5H2O: nan (reverse) |
| -76.052 | 120 | -C3H8O2: nan (reverse) / -CH6N3O: nan (reverse) |
| -76.031 | 234 | -C6H4: Dephenylation, didealkynelatoin; AA substitution F>A,Y>S |
| -76.018 | 58 | -C5H2N: nan (reverse) / -H2N3O2: nan (reverse) / nan (reverse) |
| -75.033 | 18 | -C2H5NO2: nan (reverse) |
| -75.020 | 74 | -CH3N2O2: nan (reverse) |
| -74.073 | 85 | -C2H8N3: nan (reverse) / -C4H10O: nan (reverse) |
| -74.037 | 432 | -C3H6O2: nan (reverse) / -CH4N3O: nan (reverse) |
| -74.012 | 246 | -CH2N2O2: nan (reverse) |
| -73.090 | 62 | -C4H11N: nan (reverse) |
| -73.041 | 14 | -C2H5N2O: nan (reverse) |
| -72.093 | 41 | -C5H12: nan (reverse) |
| -72.057 | 63 | -C2H6N3: nan (reverse) |
| -72.022 | 237 | -C3H4O2: Ethyl formate loss; AA substitution E>G |
| -71.985 | 29 | -C2O3: nan (reverse) |
| -71.060 | 16 | -C3H7N2: nan (reverse) |
| -71.037 | 23 | -C3H5NO: AA substitution Q>G / Loss of N,N-dimethylformamide |
| -71.023 | 131 | -C2H3N2O: nan (reverse) |
| -70.078 | 452 | -C5H10: Labeling transglutaminase substrate on glutamine side chain (reverse); nan (reverse) |
| -70.042 | 94 | -C2H4N3: nan (reverse) / -C4H6O: Butyryl (reverse); Crotonaldehyde (reverse); nan (reverse) |
| -69.047 | 13 | -C3H5N2: nan (reverse) |
| -68.062 | 263 | -C5H8: Alkyl ring loss |
| -68.026 | 101 | -C2H2N3: nan (reverse) / -C4H4O: Crotonylation (reverse); nan (reverse) |
| -67.998 | 70 | -C2N2O: nan (reverse) |
| -64.031 | 35 | -C5H4: nan (reverse) |
| -64.016 | 33 | -CH4O3: nan (reverse) |
| -63.962 | 43 | -O2S: SulfurDioxide (reverse) |
| -63.012 | 35 | -C4HN: nan (reverse) |
| -62.036 | 19 | -C2H6O2: nan (reverse) |
| -62.001 | 32 | -CH2O3: nan (reverse) |
| -60.058 | 183 | -C3H8O: nan (reverse) / -CH6N3: nan (reverse) |
| -60.021 | 346 | -C2H4O2: nan (reverse) / -H2N3O: nan (reverse) |
| -59.037 | 21 | -3C[13],-4H,-1O (unchecked): Propionate labeling reagent heavy form (+3amu), N-term & K (reverse) / -C2H5NO: nan (reverse) / -H3N4: nan (reverse) |
| -59.025 | 39 | -CH3N2O: nan (reverse) |
| -58.078 | 168 | -C4H10: nan (reverse) |
| -58.042 | 510 | -C3H6O: N-dealkoxylation, O-dealkoxylation |
| -58.006 | 511 | -C2H2O2: Enzymatic glycine removal leaving an amidated C-terminus; Hydrolysis, loss of acetic acid, loss of methylester; AA substitution D>G,E>A |
| -57.022 | 84 | -C2H3NO: Methylformamide loss; AA substitution N>G,Q>A |
| -57.010 | 193 | -CHN2O: nan (reverse) |
| -56.062 | 5170 | -C4H8: Dealkylation; AA substitution L/I>G |
| -56.027 | 378 | -C3H4O: Beta-elimination (among others) |
| -55.990 | 30 | -C2O2: DST crosslinker cleaved by sodium periodate (reverse); nan (reverse) |
| -54.047 | 1261 | -C4H6: nan (reverse) |
| -54.034 | 84 | -C3H4N: nan (reverse) / -H6,-3O (unchecked): 3x water (reverse) |
| -54.011 | 79 | -C3H2O: Alkene fragment of DSSO crosslinker (reverse); MDA adduct +54 (reverse); Methylglyoxal-derived hydroimidazolone (reverse); nan (reverse) |
| -53.016 | 21 | -C2HN2: nan (reverse) |
| -52.030 | 442 | -C4H4: nan (reverse) |
| -51.995 | 45 | -C3O: nan (reverse) |
| -50.003 | 54 | -C3N: nan (reverse) / -H2O3: nan (reverse) |
| -47.987 | 231 | -O3: cysteine oxidation to cysteic acid (reverse) |
| -46.042 | 434 | -C2H6O: nan (reverse) / -H4N3: nan (reverse) |
| -46.005 | 615 | -CH2O2: ISD a-series (C-Term) |
| -45.057 | 110 | -C2H7N: nan (reverse) |
| -44.062 | 154 | -C3H8: nan (reverse) |
| -44.026 | 1700 | -C2H4O: AA substitution T>G / Dealkoxylation, dehydroxyethylation |
| -44.016 | 82 | -2C[13],-2H,-1O (unchecked): heavy acetylation (reverse) / -CH2NO: nan (reverse) |
| -43.990 | 357 | -CO2: Decarboxylation; AA substitution D>A |
| -43.042 | 26 | -C2H5N: Carboxyl modification with ethanolamine (reverse); nan (reverse) |
| -43.031 | 27 | -CH3N2: nan (reverse) |
| -43.006 | 29 | -CHNO: Amide hydrolysis, urea derivative; AA substitution N>A |
| -42.047 | 2820 | -C3H6: Deisopropylation, depropylation, dealkylation; AA substitution L/I>A,V>G |
| -42.037 | 94 | -C2H4N: nan (reverse) |
| -42.021 | 60 | -CH2N2: Ornithine from Arginine |
| -42.010 | 862 | -C2H2O: Hydrolysis, deacetylation; AA substitution E>S |
| -41.015 | 82 | -CHN2: nan (reverse) |
| -40.032 | 1292 | -C3H4: Descyclopropyl, dealkenation; AA substitution P>G |
| -39.994 | 323 | -C2O: Glyoxal-derived hydroimiadazolone (reverse); nan (reverse); S-carbamoylmethylcysteine cyclization (N-terminus) (reverse) / extra OH sodium adduct (reverse) |
| -38.015 | 405 | -C3H2: Dealkyneation, dealkylation+aromatic ring opening |
| -36.021 | 857 | -H4O2: 2x water (reverse) |
| -36.000 | 86 | -C3: nan (reverse) |
| -34.004 | 257 | -H2O2: Hydroxylation, epoxidation (reverse); nan (reverse) |
| -33.967 | 95 | +CH2 -O3: methionine oxidation to homocysteic acid (reverse) |
| -33.023 | 19 | -H3NO: nan (reverse) |
| -32.026 | 489 | -CH4O: nan (reverse) |
| -30.047 | 907 | -C2H6: nan (reverse) |
| -30.025 | 66 | -H2N2: nan (reverse) |
| -30.010 | 2961 | -CH2O: Decarboxylation; Demethoxylation; Proline oxidation to pyrrolidinone; AA substitution S>G,T>A |
| -29.994 | 114 | +O -CH2S: Homoserine; Hydroxylation of thiomethyl; AA substitution M>T |
| -29.975 | 410 | +H2 -O2 (sign-corrected): Reduction of nitro to amide; AA substitution E>V |
| -29.015 | 138 | +N -C2H3O: deamidation followed by esterification with ethanol (reverse) / -HN2: nan (reverse) |
| -28.031 | 22503 | -C2H4: Desethylation, didemethylation, dealkylation; AA substitution M>C,V>A |
| -27.995 | 712 | -CO: Pyrrolidone from Proline; Secondary amine cleavage, decarbonylation; AA substitution D>S,E>T |
| -27.961 | 64 | +H4 -O2: Tryptophan oxidation to beta-unsaturated-2,4-bis-tryptophandione (reverse) |
| -26.015 | 5657 | -C2H2: Alkyl loss (typically partial loss from ring); AA substitution P>A |
| -23.999 | 2212 | -C2: nan (reverse) |
| -21.984 | 582 | +H -Na: Sodium adduct (reverse) / +H2 -C2: glyoxal-derived AGE (reverse) |
| -20.026 | 232 | -H4O: Formation of five membered aromatic heterocycle |
| -20.006 | 66 | -HF: Defluorination adjacent to O |
| -18.026 | 143 | +O2 -C4H2: AA substitution F>E / -3H,-1N[15] (unchecked): Loss of ammonia (15N) |
| -18.011 | 12257 | -H2O: carbodiimide crosslinker; Dehydration; Pyro-glu from E |
| -17.038 | 69 | -1C,1H,-3H[2] (unchecked): deuterated methyl ester (reverse) |
| -17.026 | 1771 | -H3N: Isopeptide bond formation with loss of ammonia; Loss of ammonia; Pyro-glu from Q |
| -15.995 | 8318 | -O: reduction; AA substitution S>A,Y>F |
| -15.011 | 88 | -HN: Deamination, desamination; ISD (z+2)-series; lactic acid from N-term Ser; AA substitution K>L/I |
| -14.963 | 24 | +H3N -O2: alpha-amino adipic acid (reverse) / Amine oxidation (reverse) |
| -12.036 | 679 | +O -C2H4 (sign-corrected): Dealkylation+hydroxylation; AA substitution L/I>T,V>S |
| -12.000 | 2164 | -C: formaldehyde adduct (reverse); methylation and reduction (reverse); nan (reverse) |
| -6.012 | 42 | 5C,-5C[13],1N,-1N[15] (unchecked): 13C(5) 15N(1) Silac label (reverse) |
| -4.979 | 21 | +CHN -O2: In Bachi as Formylaspargine (typo?) (reverse) |
| -4.955 | 85 | -none_adduct (unchecked): ammonium to sodium adduct (reverse) |
| -4.031 | 2406 | -H4: x2 reduction (reverse) |
| -4.024 | 180 | 1C,3H,-1C[13],-3H[2] (unchecked): SILAC (reverse) / 4H,-4H[2] (unchecked): 4,4,5,5-D4 Lysine (reverse) |
| -4.011 | 74 | 2O,-2O[18] (unchecked): O18 label at both C-terminal oxygens (reverse) |
| -3.995 | 428 | +C -O: Pyro-Glu from E + Methylation; AA substitution T>P |
| -3.018 | 95 | -(13)C,-2H (unchecked): C isotope and reduction (reverse) / 3H,-3H[2] (unchecked): Trideuteration (reverse) |
| -3.007 | 720 | 3C,-3C[13] (unchecked): 13C3 label for SILAC (reverse) |
| -2.993 | 72 | 3N,-3N[15] (unchecked): 15N(3) (reverse) |
| -2.943 | 81 | +CH3N -S: carbamidomethylated Cys that undergoes beta-elimination and Michael addition of methylamine; AA substitution M>K |
| -2.016 | 30124 | -H2: 2-amino-3-oxo-butanoic_acid; Intact disulfide bridge; AA substitution V>P |
| -2.007 | 1419 | -(18)O (unchecked): O isotope (reverse) / 1O,-1O[18] (unchecked): O18 Labeling (reverse) |
| -0.999 | 323 | 1N,-1N[15] (unchecked): 15N(1) (reverse) |
| -0.984 | 954 | +HN -O: Amidation; AA substitution D>N,E>Q |
| +0.984 | 572 | +O -HN: Amide hydroxylation; Deamidation; AA substitution N>D,Q>E |
| +1.003 | 1617 | (13)C (unchecked): C isotope |
| +1.031 | 410 | transformation (unchecked): transamination |
| +1.942 | 254 | +O2 -C2H6 (sign-corrected): Dealkylation (desethyl/didesmethyl) + carboxylation; AA substitution L/I>D |
| +1.979 | 1267 | +O -CH2: Demethylation+hydroxylation (on same or differing sites); AA substitution V>T |
| +1.999 | 626 | (34)S (unchecked): S isotope / (37)Cl (unchecked): Cl isotope / (81)Br (unchecked): Br isotope / +H2S -O2: AA substitution E>M |
| +2.016 | 21984 | +H2: reduction; AA substitution P>V |
| +3.010 | 190 | -3C,3C[13] (unchecked): 13C3 label for SILAC |
| +3.020 | 152 | (13)C,2H (unchecked): C isotope and reduction / -3H,3H[2] (unchecked): Trideuteration |
| +3.995 | 635 | +O -C: Oxidative cleavage; tryptophan oxidation to kynurenin; AA substitution P>T |
| +4.020 | 58 | -1C,-3H,1C[13],3H[2] (unchecked): SILAC |
| +4.032 | 1044 | +H4: x2 reduction |
| +4.955 | 91 | none_adduct (unchecked): ammonium to sodium adduct |
| +5.029 | 56 | -1C,-4H,1C[13],4H[2] (unchecked): Label:2H(4)13C(1) |
| +6.011 | 80 | -5C,5C[13],-1N,1N[15] (unchecked): 13C(5) 15N(1) Silac label |
| +10.008 | 45 | +C3H2 -N2: AA substitution H>F / -6C,6C[13],-4N,4N[15] (unchecked): 13C(6) 15N(4) Silac label |
| +12.000 | 2043 | +C: formaldehyde adduct; methylation and reduction |
| +12.996 | 96 | +N -H: Loss of O2; nitro photochemical decomposition; AA substitution T>N |
| +13.032 | 158 | +CH3N -O: Michael addition with methylamine; AA substitution D>Q |
| +13.979 | 4025 | +O -H2: aldehyde and ketone modifications; hydroxylation difference carboxylation; Oxidation, epoxidation; proline oxidation to pyroglutamic acid; Tryptophan oxidation to oxolactone; AA substitution T>D |
| +14.016 | 17202 | +CH2: chain elongation; Methylation; AA substitution D>E,G>A,N>Q,S>T,V>L/I |
| +14.965 | 51 | +O2 -H3N: alpha-amino adipic acid; Amine oxidation |
| +14.999 | 85 | +CHO -N: Deamidation followed by a methylation; AA substitution N>E |
| +15.011 | 189 | +HN: ADP-ribosylation followed by conversion to hydroxamic acid via hydroxylamine; Tyrosine oxidation to 2-aminotyrosine; AA substitution L/I>K |
| +15.958 | 521 | +O2 -CH4: Demethylation+carboxylation; AA substitution L/I>E,V>D |
| +15.976 | 363 | +S -O: thiocarboxylic acid; AA substitution S>C / none_adduct (unchecked): lithium to sodium adduct; sodium to potassium adduct |
| +15.995 | 12948 | +O: Oxidation or Hydroxylation; AA substitution A>S,F>Y |
| +17.027 | 4428 | +H3N: replacement of proton with ammonium ion |
| +17.993 | 88 | +F -H: fluorination |
| +18.010 | 13653 | +H2O: Proline oxidation to 5-hydroxy-2-aminovaleric acid; water |
| +19.012 | 119 | +C4H -NO: AA substitution Q>F / -3H,3H[2],1O (unchecked): Oxidised 2H(3) labelled Methionine |
| +19.989 | 67 | +O2 -C: tryptophan oxidation to hydroxykynurenin |
| +20.006 | 34 | -4C,4C[13],1O (unchecked): Oxidised 13C4 labelled Methionine |
| +20.026 | 270 | +H4O: Formation of five membered aromatic heterocycle (reverse) |
| +21.972 | 65 | +Mg -H2: Replacement of 2 protons by magnesium |
| +21.984 | 1191 | +C2 -H2: glyoxal-derived AGE / +Na -H: Sodium adduct |
| +24.997 | 55 | +CN -H: cyano |
| +26.016 | 7188 | +C2H2: Acetaldehyde +26; AA substitution A>P |
| +27.047 | 162 | +C2H5N -O: ethyl amino; AA substitution T>K |
| +27.958 | 228 | +O2 -H4: Tryptophan oxidation to beta-unsaturated-2,4-bis-tryptophandione |
| +27.995 | 1057 | +CO: Formylation; AA substitution S>D,T>E |
| +28.031 | 23295 | +C2H4: Acetaldehyde +28; di-Methylation; Ethylation; AA substitution A>V,C>M |
| +28.991 | 51 | +NO -H: nitrosylation; AA substitution V>Q |
| +29.015 | 60 | +C2H3O -N: deamidation followed by esterification with ethanol / +HN2: (no rationale) |
| +29.974 | 797 | +O2 -H2: Methyl carboxylation, other oxidation; quinone; AA substitution V>E |
| +30.011 | 3420 | +CH2O: desmethylation + reduction of sulfoxide; formaldehyde induced modifications; hydroxymethyl; AA substitution A>T,G>S |
| +31.972 | 74 | +S: persulfide; AA substitution A>C,V>M |
| +31.990 | 1156 | +O2: (Di)hydroxylation; dihydroxy; AA substitution P>E |
| +33.963 | 136 | +Cl -H: Chlorination of tyrosine residues |
| +34.005 | 499 | +H2O2: Hydroxylation, epoxidation |
| +36.021 | 1078 | +H4O2: 2x water |
| +37.955 | 41 | +K -H: Replacement of proton by potassium |
| +38.015 | 470 | +C3H2: Acrolein addition +38 |
| +39.994 | 798 | +C2O: Glyoxal-derived hydroimiadazolone; S-carbamoylmethylcysteine cyclization (N-terminus) / extra OH sodium adduct |
| +40.031 | 1228 | +C3H4: Propionaldehyde +40; AA substitution G>P |
| +41.027 | 161 | +C2H3N: amidination of lysines or N-terminal amines with methyl acetimidate; AA substitution S>Q |
| +42.010 | 1507 | +C2H2O: Acetylation; AA substitution S>E / +N3: (no rationale) |
| +42.021 | 110 | +CH2N2: amidino; Guanidination |
| +42.047 | 4005 | +C3H6: Propyl; tri-Methylation; AA substitution A>L/I,G>V / 3C,H6 (unchecked): (no rationale) |
| +43.005 | 80 | +CHNO: Carbamylation; AA substitution A>N |
| +43.043 | 134 | +C2H5N: Carboxyl modification with ethanolamine |
| +43.953 | 65 | +O3 -H4: Tryptophan oxidation to hydroxy-bis-tryptophandione |
| +43.991 | 580 | +CO2: Carboxylation; AA substitution A>D |
| +44.026 | 1962 | +C2H4O: Ethanolation; PEG repeat unit; AA substitution G>T / +H2N3: (no rationale) |
| +45.029 | 23 | 2C,-1H,3H[2],1O (unchecked): Acetate labeling reagent (N-term & K) (heavy form, +3amu) |
| +45.985 | 430 | +CH2S: Beta-methylthiolation; AA substitution G>C |
| +46.005 | 760 | +CH2O2: formic acid adduct |
| +47.985 | 193 | +O3: cysteine oxidation to cysteic acid |
| +53.973 | 74 | +F3 -H3: trifluoroleucine replacement of leucine |
| +54.010 | 133 | +C3H2O: Alkene fragment of DSSO crosslinker; MDA adduct +54; Methylglyoxal-derived hydroimidazolone / +CN3: (no rationale) |
| +54.034 | 68 | +C3H4N: (no rationale) / H6,3O (unchecked): 3x water |
| +55.988 | 209 | +C2O2: DST crosslinker cleaved by sodium periodate |
| +56.026 | 564 | +C3H4O: Acrolein addition +56; Propionate labeling reagent light form (N-term & K) / +CH2N3: (no rationale) |
| +56.062 | 4430 | +C4H8: Diethylation, analogous to Dimethylation; AA substitution G>L/I |
| +57.022 | 171 | +C2H3NO: 2,3-dihydro-2,2-dimethyl-7-benzofuranol N-methyl carbamate; Addition of Glycine; Glycination; Iodoacetamide derivative; AA substitution A>Q,G>N / +HN4: (no rationale) |
| +58.005 | 558 | +C2H2O2: Iodoacetic acid derivative; AA substitution A>E,G>D / +N3O: (no rationale) |
| +58.042 | 675 | +C3H6O: PPG repeat unit; Reduced acrolein addition +58 / +CH4N3: (no rationale) |
| +59.037 | 74 | +C2H5NO: (no rationale) / +H3N4: (no rationale) / 3C[13],4H,1O (unchecked): Propionate labeling reagent heavy form (+3amu), N-term & K |
| +60.001 | 50 | +C2H4S: 2-OH-ethyl thio-Ser; AA substitution A>M / +C5: (no rationale) |
| +62.016 | 101 | +C5H2: MDA adduct +62; AA substitution T>Y |
| +63.962 | 92 | +O2S: SulfurDioxide |
| +63.981 | 52 | +O4: Tryptophan oxidation to dihydroxy-N-formaylkynurenine |
| +66.010 | 71 | +C2N3: (no rationale) / +C4H2O: Chemical modification of the iodinated sites of thyroglobulin by Suzuki reaction; AA substitution P>Y |
| +68.025 | 154 | +C2H2N3: (no rationale) / +C4H4O: Crotonylation |
| +68.063 | 289 | +C5H8: Piperidination |
| +70.006 | 136 | +C3H2O2: N-pyruvic acid 2-iminyl / +CN3O: (no rationale) |
| +70.042 | 145 | +C2H4N3: (no rationale) / +C4H6O: Butyryl; Crotonaldehyde |
| +70.078 | 458 | +C5H10: Labeling transglutaminase substrate on glutamine side chain |
| +71.037 | 70 | +C3H5NO: Acrylamide adduct; AA substitution G>Q / +CH3N4: (no rationale) / Sarcosine |
| +71.073 | 39 | +C4H9N: Cys alkylation by dimethylaminoethyl halide; Deoxyhypusine; AA substitution G>K |
| +72.021 | 383 | +C3H4O2: carboxyethyl; Dihydroxy methylglyoxal adduct; methylglyoxal-derived carboxyethyllysine; AA substitution G>E / +CH2N3O: (no rationale) |
| +74.017 | 770 | +C2H6OSi: polysiloxane repeat unit / +C3H6S: AA substitution G>M / +C6H2: (no rationale) |
| +75.984 | 21 | +C2H4S2 -O: EDT |
| +76.031 | 281 | +C6H4: Acrolein addition +76; AA substitution A>F,S>Y |
| +78.046 | 119 | +C6H6: 2,5-dimethypyrrole |
| +79.957 | 625 | +O3S: O-Sulfonation |
| +79.964 | 86 | +HO3P: Phosphorylation |
| +80.026 | 31 | +C3H2N3: (no rationale) / +C5H4O: methylglyoxal-derived argpyrimidine |
| +82.042 | 95 | +C5H6O: NHS-Diazirine crosslinker |
| +85.053 | 38 | +C4H7NO: Bu fragment of BuUrBu crosslinker; N-ethyl iodoacetamide-d0 |
| +86.000 | 458 | +C3H2O3: Malonylation / Serine analog |
| +86.036 | 160 | +C4H6O2: 2-hydroxyisobutyrylation; Michael addition of hydroxymethylvinyl ketone to cysteine; transamidation of glycine ethyl ester to glutamine |
| +87.033 | 23 | +C3H5NO2: glycidamide adduct / Threonine analog |
| +88.052 | 490 | +C4H8O2: PEG repeat unit x2 |
| +88.060 | 84 | pyruvate |
| +94.042 | 34 | +C6H6O: Acrolein addition +94 |
| +96.057 | 68 | +C6H8O: Reduced acrolein addition +96 |
| +98.073 | 77 | +C6H10O: Acetone chemical artifact |
| +98.147 | 37 | 3-methylvaleric acid |
| +99.069 | 69 | +C5H9NO: N-isopropylcarboxamidomethyl / Tyrosine analog |
| +100.015 | 53 | +C4H4O3: Methylmalonylation on Serine; Succinic anhydride labeling reagent light form (N-term & K) |
| +100.125 | 31 | (2R,3R)-2,3-diaminobutyric acid; (2S)-2,3-diaminobutyric acid; (2S,3S)-2,3-diaminobutyric acid; 2,4-diaminobutyric acid; D-2,4-diaminobutyric acid |
| +103.962 | 40 | +C2H5As: Reaction with dimethylarsinous (AsIII) acid |
| +104.027 | 31 | +C7H4O: labeling reagent light form (N-term & K) |
| +106.041 | 32 | +C7H6O: o-toluene; AA substitution G>Y |
| +108.021 | 33 | +C6H4O2: 2-ammonio-6-[4-(hydroxymethyl)-3-oxidopyridinium-1-yl]- hexanoate |
| +112.052 | 50 | +C6H8O2: Acrolein addition +112 |
| +113.085 | 88 | +C6H11NO: Acetyldeoxyhypusine; Serine |
| +114.031 | 34 | +C5H6O3: Glutarylation; Water-quenched monolink of BS2-G crosslinker |
| +115.026 | 35 | +C4H5NO3: Asp; Cleavage product of EGS protein crosslinks by hydroylamine treatment |
| +116.011 | 34 | +C4H4O4: S-(2-succinyl) cysteine |
| +116.064 | 81 | +C9H8: Dealkylation (typically de-1-propenylbenzene) (reverse) |
| +116.083 | 177 | +C6H12O2: PPG repeat unit x2 |
| +120.022 | 21 | +C7H4O2: reaction with phenyl salicylate (PS) |
| +122.036 | 24 | +C7H6O2: Carboxyethylpyrrole |
| +126.104 | 58 | +C8H14O: octanoyl |
| +129.043 | 60 | +C5H7NO3: monoglutamyl; Nmethylmaleimidehydrolysis; Photo-induced Proline adduct |
| +130.026 | 33 | +C5H6O4: S-(2-monomethylsuccinyl) cysteine |
| +132.042 | 700 | +C5H8O4: Pentose |
| +132.058 | 35 | +C9H8O: Propiophenone |
| +132.078 | 236 | +C6H12O3: PEG repeat unit x3 |
| +135.986 | 147 | +C3H4O4S: sulfonation of N-terminus |
| +136.001 | 16 | +C4H8OS2: Beta elimination of modified S or T followed by Michael addition of DTT |
| +136.089 | 14 | +C9H12O: Dehydrated 4-Oxononenal Michael adduct |
| +138.104 | 19 | +C9H14O: Dehydrated 4-hydroxynonenal |
| +144.042 | 216 | +C6H8O4: Condensation product of 3-deoxyglucosone; S-(2-dimethylsuccinyl) cysteine / beta-ureido-dehydroAlanine |
| +146.036 | 78 | +C9H6O2: hydroxycinnamyl / p-coumaric acid |
| +146.058 | 501 | +C6H10O4: Fucose |
| +147.069 | 21 | +C9H9NO: Phenylalanine |
| +148.038 | 382 | +C5H8O5: glycosyl-L-hydroxyproline |
| +152.011 | 80 | +C7H4O4: 3,4,5-Trihydroxybenzoic acid / 4-Chloro-Threonine |
| +154.099 | 35 | +C9H14O2: 4-Oxononenal (ONE) |
| +154.172 | 46 | capreomycidine; D-enduracididine; enduracididine |
| +156.078 | 38 | +C8H12O3: Water-quenched monolink of DSS/BS3 crosslinker |
| +160.038 | 33 | +C6H8O5: Condensation product of glucosone |
| +162.033 | 120 | caffeic acid |
| +162.053 | 1505 | +C6H10O5: Glucuronidation; Hexose |
| +166.171 | 41 | Phenyl-lactate |
| +168.188 | 120 | +C12H24: Brij 35 synthetic polymer terminus |
| +174.125 | 57 | +C9H18O3: PPG repeat unit x3 |
| +176.032 | 135 | +C6H8O6: Glucuronidation; hexuronic acid |
| +176.046 | 57 | ferulic acid |
| +176.104 | 71 | +C8H16O4: PEG repeat unit x4 |
| +178.047 | 63 | +C6H10O6: Gluconoylation |
| +180.064 | 121 | +C6H12O6: hexose analog and water loss |
| +192.026 | 28 | +C6H8O7: Glucuronidation |
| +192.063 | 32 | +C7H12O6: Heptose |
| +210.199 | 82 | +C14H26O: Myristoylation |
| +218.168 | 15 | +C15H22O: Michael addition of BHT quinone methide to Cysteine and Lysine |
| +224.251 | 23 | +C16H32: Brij 58 synthetic polymer terminus |
| +236.214 | 36 | +C16H28O: palmitoleyl |
| +238.230 | 223 | +C16H30O: Palmitoylation |
| +266.261 | 93 | +C18H34O: stearoylation |
| +294.096 | 50 | +C11H18O9: Hex Pent |
| +306.076 | 168 | +C10H16N3O6S: GSH-conjugation, glutathione conjugation |
| +308.111 | 43 | +C12H20O9: Hex1dHex1 |
| +324.106 | 157 | +C12H20O10: Lactosylation |
| +486.159 | 31 | +C18H30O15: Hex3 |

## 2. Formula only: curated-list match without a rationale (64 deltas)

| delta | count | formula change |
|---:|---:|---|
| +14.002 | 405 | +N: (no rationale) |
| +24.000 | 3247 | +C2: (no rationale) |
| +30.021 | 106 | +H2N2: (no rationale) |
| +30.047 | 758 | +C2H6: (no rationale) |
| +32.026 | 932 | +CH4O: (no rationale) |
| +32.037 | 65 | +H4N2: (no rationale) |
| +32.994 | 70 | +HO2: (no rationale) |
| +33.022 | 68 | +H3NO: (no rationale) |
| +36.000 | 165 | +C3: (no rationale) |
| +40.016 | 68 | +C2H2N: (no rationale) |
| +44.062 | 142 | +C3H8: (no rationale) |
| +45.021 | 18 | +CH3NO: (no rationale) |
| +45.058 | 995 | +C2H7N: (no rationale) |
| +46.042 | 663 | +C2H6O: (no rationale) / +H4N3: (no rationale) |
| +47.036 | 44 | +CH5NO: (no rationale) |
| +50.000 | 97 | +C3N: (no rationale) / +H2O3: (no rationale) |
| +51.995 | 92 | +C3O: (no rationale) |
| +52.017 | 72 | +C3H2N: (no rationale) |
| +52.032 | 873 | +C4H4: (no rationale) |
| +54.047 | 1350 | +C4H6: (no rationale) |
| +56.047 | 47 | +C3H6N: (no rationale) |
| +57.010 | 37 | +CHN2O: (no rationale) |
| +57.995 | 51 | +CNO2: (no rationale) |
| +58.051 | 45 | +C2H6N2: (no rationale) |
| +58.078 | 135 | +C4H10: (no rationale) |
| +59.074 | 74 | +C3H9N: (no rationale) |
| +59.984 | 29 | +CO3: (no rationale) |
| +60.021 | 518 | +C2H4O2: (no rationale) / +H2N3O: (no rationale) |
| +60.033 | 65 | +CH4N2O: (no rationale) |
| +60.057 | 213 | +C3H8O: (no rationale) / +CH6N3: (no rationale) |
| +61.053 | 157 | +C2H7NO: (no rationale) / +H5N4: (no rationale) |
| +62.000 | 40 | +CH2O3: (no rationale) |
| +62.037 | 84 | +C2H6O2: (no rationale) |
| +64.015 | 39 | +CH4O3: (no rationale) |
| +64.031 | 147 | +C5H4: (no rationale) |
| +65.025 | 29 | +C4H3N: (no rationale) |
| +67.990 | 785 | +C3O2: (no rationale) |
| +68.000 | 322 | +C2N2O: (no rationale) |
| +68.011 | 90 | +CN4: (no rationale) |
| +69.058 | 29 | +C4H7N: (no rationale) |
| +71.983 | 79 | +C2O3: (no rationale) |
| +72.001 | 217 | +C6: (no rationale) |
| +72.057 | 98 | +C2H6N3: (no rationale) |
| +72.092 | 35 | +C5H12: (no rationale) |
| +73.016 | 17 | +C2H3NO2: (no rationale) |
| +73.089 | 236 | +C4H11N: (no rationale) |
| +74.000 | 67 | +C2H2O3: (no rationale) / +N3O2: (no rationale) |
| +74.035 | 791 | +C3H6O2: (no rationale) / +CH4N3O: (no rationale) |
| +74.073 | 81 | +C2H8N3: (no rationale) / +C4H10O: (no rationale) |
| +75.021 | 29 | +C6H3: (no rationale) / +CH3N2O2: (no rationale) |
| +75.032 | 39 | +C2H5NO2: (no rationale) / +H3N4O: (no rationale) |
| +75.069 | 91 | +C3H9NO: (no rationale) / +CH7N4: (no rationale) |
| +76.016 | 65 | +H2N3O2: (no rationale) |
| +76.052 | 110 | +C3H8O2: (no rationale) / +CH6N3O: (no rationale) |
| +78.010 | 163 | +C3N3: (no rationale) / +C5H2O: (no rationale) |
| +78.017 | 128 | +CH4NO3: (no rationale) |
| +78.032 | 34 | +C2H6O3: (no rationale) / +H4N3O2: (no rationale) |
| +79.992 | 100 | +C4O2: (no rationale) |
| +80.062 | 264 | +C6H8: (no rationale) |
| +82.005 | 56 | +C2N3O: (no rationale) / +C4H2O2: (no rationale) |
| +82.078 | 758 | +C6H10: (no rationale) |
| +83.984 | 21 | +C3O3: (no rationale) |
| +84.021 | 82 | +C2H2N3O: (no rationale) / +C4H4O2: (no rationale) |
| +101.047 | 22 | +C4H7NO2: (no rationale) |

## 3. Amino-acid substitution only (96 deltas)

Peptide residue swaps and nothing else; treat as having no useful rationale for non-peptides.

| delta | count | candidates |
|---:|---:|---|
| -92.028 | 97 | -C6H4O: AA substitution Y>A |
| -74.020 | 398 | -C3H6S: AA substitution M>G |
| -72.999 | 25 | +H -C5N: AA substitution W>L/I |
| -66.011 | 43 | -C4H2O: AA substitution Y>P |
| -63.995 | 104 | -C4O: AA substitution Y>V |
| -62.015 | 105 | -C5H2: AA substitution Y>T |
| -60.036 | 29 | +O -C6H4: AA substitution F>S |
| -60.004 | 58 | -C2H4S: AA substitution M>A |
| -57.988 | 38 | +H2 -C5: AA substitution W>K |
| -50.015 | 362 | -C4H2: AA substitution F>P |
| -48.035 | 19 | +O -C5H4: AA substitution Y>D |
| -48.000 | 506 | -C4: AA substitution F>V |
| -46.021 | 50 | +O -C5H2: AA substitution F>T |
| -45.988 | 105 | -CH2S: AA substitution C>G |
| -41.063 | 58 | +O -C3H7N: AA substitution K>S |
| -41.027 | 69 | -C2H3N: AA substitution Q>S |
| -40.009 | 67 | -CN2: AA substitution H>P |
| -39.012 | 53 | -C2HN: AA substitution W>F |
| -36.014 | 57 | +O -C2N2: AA substitution H>T |
| -35.005 | 12 | +N -C4H: AA substitution Y>Q |
| -34.021 | 52 | +O -C4H2: AA substitution Y>E |
| -33.984 | 1295 | +H2 -C3: AA substitution F>L/I |
| -31.991 | 1307 | -O2: AA substitution E>P |
| -31.972 | 53 | -S: AA substitution C>A,M>V |
| -31.042 | 84 | -CH5N: AA substitution K>P |
| -29.028 | 56 | -CH3N: AA substitution K>V |
| -28.043 | 228 | +O -CH4N2: AA substitution R>Q |
| -27.047 | 90 | +O -C2H5N: AA substitution K>T |
| -26.052 | 345 | +O -C3H6: AA substitution L/I>S |
| -26.032 | 134 | +S -C2H2O2: AA substitution E>C |
| -26.001 | 152 | +N2 -C3H2O: AA substitution Y>H |
| -23.015 | 82 | +O -C2HN: AA substitution H>N,W>Y |
| -19.043 | 24 | -H5N: AA substitution R>H |
| -17.974 | 154 | +CH2 -O2: AA substitution D>P |
| -17.956 | 131 | +CH2 -S: AA substitution M>L/I |
| -16.031 | 1843 | -CH4: AA substitution L/I>P |
| -16.015 | 127 | +O2 -CH4S: AA substitution M>D |
| -15.960 | 154 | +CH4 -O2: AA substitution D>V,E>L/I |
| -14.999 | 272 | +N -CHO: AA substitution E>N |
| -14.052 | 489 | +O -C2H6: AA substitution K>N |
| -14.016 | 15396 | -CH2: AA substitution A>G,E>D,L/I>V,Q>N,T>S |
| -13.981 | 2815 | +H2 -O: AA substitution D>T |
| -13.032 | 46 | +O -CH3N: AA substitution Q>D |
| -12.018 | 73 | +S -CO2: AA substitution D>C |
| -10.021 | 768 | +O -C2H2: AA substitution P>S |
| -10.009 | 50 | +N2 -C3H2: AA substitution F>H |
| -3.943 | 52 | +C2H4 -S: AA substitution C>V |
| -1.980 | 880 | +CH2 -O: AA substitution T>V |
| -1.959 | 196 | +CH2O -S: AA substitution C>T |
| -1.942 | 169 | +C2H6 -O2: AA substitution D>L/I |
| -0.947 | 261 | +CH5N -O2: AA substitution E>K |
| +0.948 | 261 | +O2 -CH5N: AA substitution K>E |
| +1.962 | 134 | +S -CH2O: AA substitution T>C |
| +2.979 | 74 | +HS -NO: AA substitution Q>M |
| +3.938 | 49 | +S -C2H4: AA substitution V>C |
| +5.955 | 51 | +S -C2H2: AA substitution P>C |
| +9.002 | 20 | +CN -HO: AA substitution Q>H |
| +10.021 | 587 | +C2H2 -O: AA substitution S>P |
| +12.017 | 68 | +CO2 -S: AA substitution C>D |
| +12.036 | 555 | +C2H4 -O: AA substitution S>V,T>L/I |
| +13.067 | 39 | +C2H7N -O2: AA substitution D>K |
| +14.051 | 278 | +C2H6 -O: AA substitution N>K |
| +16.010 | 220 | +CH4S -O2: AA substitution D>M |
| +16.031 | 1100 | +CH4: AA substitution P>L/I |
| +16.997 | 149 | +CH3S -NO: AA substitution N>M |
| +17.955 | 224 | +S -CH2: AA substitution L/I>M |
| +17.973 | 386 | +O2 -CH2: AA substitution P>D |
| +18.028 | 87 | +C4H2 -O2: AA substitution E>F |
| +18.975 | 124 | +C3 -H3N: AA substitution K>F |
| +19.042 | 75 | +H5N: AA substitution H>R |
| +23.016 | 86 | +C2HN -O: AA substitution N>H,Y>W |
| +26.003 | 177 | +C3H2O -N2: AA substitution H>Y / +CN: (no rationale) |
| +26.030 | 189 | +C2H2O2 -S: AA substitution C>E |
| +26.053 | 300 | +C3H6 -O: AA substitution S>L/I |
| +27.008 | 57 | +CHN: AA substitution S>N,T>Q |
| +28.008 | 107 | +N2: AA substitution K>R |
| +28.040 | 853 | +CH4N2 -O: AA substitution Q>R |
| +29.996 | 81 | +CH2S -O: AA substitution T>M / +NO: (no rationale) |
| +31.042 | 145 | +CH5N: AA substitution P>K |
| +33.985 | 982 | +C3 -H2: AA substitution L/I>F |
| +34.020 | 81 | +C4H2 -O: AA substitution E>Y |
| +39.011 | 55 | +C2HN: AA substitution F>W |
| +41.063 | 130 | +C3H7N -O: AA substitution S>K |
| +42.056 | 134 | +C2H6N2 -O: AA substitution N>R |
| +46.021 | 63 | +C5H2 -O: AA substitution T>F / +H2N2O: (no rationale) |
| +48.000 | 709 | +C4: AA substitution V>F |
| +48.035 | 27 | +C5H4 -O: AA substitution D>Y |
| +49.982 | 741 | +C3O -H2: AA substitution L/I>Y |
| +50.016 | 631 | +C4H2: AA substitution P>F |
| +55.039 | 28 | +C3H5N: (no rationale) / +C6HN -S: AA substitution M>W |
| +57.056 | 55 | +C3H7N: AA substitution A>K |
| +57.983 | 61 | +C5 -H2: AA substitution K>W |
| +63.995 | 99 | +C4O: AA substitution V>Y |
| +90.047 | 49 | +C7H6: AA substitution G>F |
| +92.027 | 74 | +C6H4O: AA substitution A>Y |
| +115.044 | 21 | +C8H5N: AA substitution A>W |
