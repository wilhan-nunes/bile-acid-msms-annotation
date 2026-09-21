# Citations and Source Tags

Every rule in the other reference files carries one of these bracketed tags. Use the tag when citing a rule in an annotation report so the user can trace the claim back to its source.

## What ships with this skill

The reference files distil their sources, so **the rules themselves are always available** — a citation pointing at an external document is provenance, not a prerequisite. Only these source files are bundled and directly openable:

| Bundled | Path |
|---|---|
| Executed MassQL rule sets | `scripts/rules/` (`massql_queries.yaml`, `BA track sheet - PostMN MassQL table.tsv`) |
| Published MassQL query table with per-step FDR/FNR **[Mohanty2026-AC]** | `assets/ac5c05677_si_002.xlsx` |
| Core skeleton diagrams **[Structures]** | `assets/structures.pdf` |
| BAXplate sample-manifest scan + prior transcription CSVs **[Notebook-BAXPlate]** | `assets/bax-plate-extractions/` |
| Precursor-mass reference-table scan + prior transcription CSVs **[Notebook-PrecursorTables]** | `assets/precursor-tables/` |

Everything else cited below (the papers, the Hagey volumes, other notebook scans, the interview transcripts) lives in the `ba-agent` repository and **may not be present** wherever this skill is running — **[Notebook-BAXPlate]** and **[Notebook-PrecursorTables]** are the exception; both are bundled here. Before pointing a user at any other source, or reasoning from its contents, confirm the file actually exists. If it does not, say so and rely on the distilled rules in these reference files — never infer what an unavailable source would have said.

## Peer-reviewed literature

- **[Mohanty2026-AC]** — Mohanty I, Xing S, Castillo V, Agongo J, Patan A, El Abiead Y, Mannochio-Russo H, Gonçalves Nunes WD, Zemlin J, Mizrahi I, Siegel D, Wang M, Hagey LR, Dorrestein PC. "MS/MS Mass Spectrometry Filtering Tree for Bile Acid Regio- and Stereoisomer Annotation." *Analytical Chemistry* 2026, 98, 4571–4584. DOI: 10.1021/acs.analchem.5c05677.
  Files in `Papers/`: `MSMS mass spec filtering tree for bile acids isomers.pdf` (main text), `ac5c05677_si_001.pdf` (SI figures/text, same content as `31270542.zip`), `ac5c05677_si_002.xlsx` (MassQL query table with FDR/FNR per step — **bundled with this skill at `assets/`**), `ac5c05677_si_003.xlsx` (48 taurine-conjugated standards, isomer notation + common name key).
  Built from 48 in-house taurine-conjugated bile acid standards (Alan Hofmann/UCSD collection), Q-Exactive Orbitrap, NCE 45 (tested 10–60), validated against GNPS BILELIB19 (n=5008).

- **[Mohanty2024-Cell]** — Mohanty I, Mannochio-Russo H, Schweer JV, El Abiead Y, Bittremieux W, Xing S, Schmid R, Zuffa S, Vasquez F, Muti VB, Zemlin J, Tovar-Herrera OE, Moraïs S, Desai D, Amin S, Koo I, Turck CW, Mizrahi I, Kris-Etherton PM, Petersen KS, Fleming JA, Huan T, Patterson AD, Siegel D, Hagey LR, Wang M, Aron AT, Dorrestein PC. "The underappreciated diversity of bile acid modifications." *Cell* 2024, 187, 1801–1818. DOI: 10.1016/j.cell.2024.02.019.
  Files in `Papers/`: `The underappreciated diversity of bile acid modifications.pdf` (main text), `mmc1.pdf` (supplemental text/methods), `mmc2 (3).xlsx` (SIRIUS/BUDDY formula predictions, library matches, figure source data, inclusion list), `mmc3 (1).xlsx` (rodent/human dataset presence matrices, instrument metadata), `mmc4.xlsx` (delta-mass-to-database matches, feline polyamine data, mirror-plot USIs), `mmc5.xlsx` (quantitative polyamine-amidate abundance, ICH method validation).
  Mined 1.2 billion public MS/MS spectra via MassQL; discovered polyamine-conjugated bile amidates (cholyl-putrescine, -cadaverine, -N-acetylputrescine) as a previously underappreciated modification class.

## Book

- **[Hagey-Intro]** / **[Hagey-Annex]** / **[Hagey-Mammals]** / **[Hagey-Fishes]** / **[Hagey-Birds]** / **[Hagey-Reptiles]** / **[Hagey-Amphibians]** — Hagey LR. "A Study on the Evolution and History of Bile Acids" (working title), unpublished book manuscript, July 20 2026 draft. Located in `The great book from Lee Hagey (July 20, 2026)/`. Covers 1554 vertebrate species / 2955 individuals. `Introduction.pdf` defines the nomenclature/shorthand system used throughout; `Annexes.pdf` covers mechanistic/evolutionary topics (hydroxyl-position determinants, microbiome biotransformation, etc.); taxon volumes (`Mammals`, `Fishes`, `Birds`, `Reptiles`, `Amphibians`) give species-level structural/taxonomic priors.

## Lab notebook (hand-transcribed)

- **[Notebook]** — "Bile Acid Overview" lab notebook, transcribed to `Bile Acid Converted Files/bile_acid_overview.txt` (source scan: `Bile Acid PDF Scans/Bile Acid Overview.pdf`). Handwritten/typed research notes from the same specialist interviewed in the transcripts below; pages 14–43 contain the core steroid/bile-acid fragmentation chemistry (the "157/159/161 fragment cluster" and related diagnostic-ion families) referenced extensively in `hydroxylation_position_rules.md` and `diagnostic_core_ions.md`. Cite specific pages as `[Notebook p.NN]`. Many structures in this source are marked `[best-effort]` or unverified in the original transcription — when citing, preserve that confidence flag; do not treat unverified structures as confirmed.

- **[Notebook-BAXPlate]** — "Bile Acid Summary - BAX Plate Extractions" notebook, source scan bundled at `assets/bax-plate-extractions/Bile Acid Summary - BAX Plate Extractions.pdf`, with prior hand-transcribed CSVs in `assets/bax-plate-extractions/output/` (`BAXplate23_manual_review.csv`, `BAXplate23_summary.csv`, `page2_cat_feces_note.csv`, `page3_species_list.csv`). Same specialist/study as [Notebook]. This is a BAXplate well/sample manifest — maps BAX sample IDs to species and extraction metadata, not diagnostic-ion chemistry. Use it to confirm which species a BAX-numbered sample corresponds to, not as a source of fragmentation rules.

- **[Notebook-PrecursorTables]** — "Bile Acid Summary - Precursor Tables" notebook, source scan bundled at `assets/precursor-tables/Bile Acid Summary - Precursor Tables.pdf`, with prior hand-transcribed CSVs in `assets/precursor-tables/Transcription/` (`page1_isotope_reference_tables.csv`, `page2_elemental_exact_masses_and_gnps_notes.csv`, `precursor_mz_master_table_pages3-10.csv`, `lysoPC_lysoPE_stereochemistry_pages11-12.csv`). Same specialist/study as [Notebook]. Contains the specialist's precursor-mass lookup tables: taurine-conjugated di/tri/tetrahydroxy C23–C29 "oic" ladders (precursor m/z and, for those ladder sections specifically, a secondary fragment m/z equal to precursor mass minus water plus one hydrogen — see that CSV's own column-guide row before assuming the same relationship elsewhere in the file), bile-alcohol sulfate ladders, amino-acid-conjugated bile acid masses, PEG/surfactant contaminant reference masses, a LysoPC/LysoPE Sn1-vs-Sn2 stereochemistry-diagnostic fragment table, and elemental exact-mass constants. Many rows in `precursor_mz_master_table_pages3-10.csv` carry inline uncertainty flags in their own `Notes` column (obscured/scribbled values, ambiguous ink, struck-through entries) preserved verbatim from the original transcription — treat any row flagged there as unconfirmed and do not cite it as a settled value without checking that column first.

## Interview transcripts (specialist reasoning, not peer-reviewed)

- **[Transcript-UCSD5]**…**[Transcript-UCSD9]** — `transcripts/UC San Diego 5.txt` through `9.txt`.
- **[Transcript-STE003]**, **[Transcript-STE004]** — `transcripts/STE-003.txt`, `STE-004.txt` (fuller versions; a shorter duplicate of STE-003 exists in `transcripts-aug3/`).
- **[Transcript-STE007]**…**[Transcript-STE010]** — `transcripts-aug3/STE-007.txt` through `STE-010.txt`.
  All are interviews with an (unnamed in transcript, elderly) bile acid MS/MS specialist explaining his diagnostic reasoning to lab members, recorded/transcribed 2026. Treat claims from these as **specialist heuristic** confidence unless corroborated by [Mohanty2026-AC], [Mohanty2024-Cell], or [Notebook] — the specialist himself repeatedly flags many of his own rules as provisional ("I don't have enough standards to prove all these things").

## Specialist revisions relayed by the skill owner

- **[Specialist heuristic — Revision-2026-09-21]** — expert diagnostic rules dictated to the skill owner and relayed for incorporation on 2026-09-21: the dust-region consistency test (window, odd-mass rule, ≥7-ion count, "pair present, dust absent" rule), mass-defect outlier handling (leak vs. cargo), the ammonium-adduct / blocked-carboxylate inference, and the note that most expert information was gathered in positive mode. Collected in `references/dust_region_rules.md`. **The original speaker is not recorded** — treat as `[Specialist heuristic]`, i.e. usable as supporting evidence, never above `probable`, and never `confirmed`. Two of its numeric values (the ≥7 ion count, the 1% dust-ion intensity floor) are working defaults chosen when the rules were written into the skill, not values the specialist stated precisely ("at least like 7"); they are configurable in `scripts/dust_region.py`. No real acquisition has validated these rules yet (see `scripts/README.md`, Tests).

## Supporting reference files (this project)

- **[Structures]** — `assets/structures.pdf` (**bundled with this skill**; originally at the top level of `ba-agent/`): generic bile-acid-core skeleton diagrams (C23, C24, C24-alkamine, 3-aceto-C24-dihydroxy/C26, C27, C28 side-chain variants) with substitutable-position key (X1–X5 = H/OH, R = OH/Tau/Gly/amine).
- **[TrackSheet]** — `BA track sheet - PostMN MassQL table.tsv` (now at `scripts/rules/` inside this skill; originally at the top level of `ba-agent/`): 25-row MassQL query table extending the [Mohanty2026-AC] hydroxylation-count queries across the full C23–C29 homolog series (nonhydroxy through pentahydroxy), plus C24-alkylamine and C28-alcohol query families.

## Confidence tiers used throughout these reference files

- **Confirmed (paper-validated)** — reported with FDR/FNR or exact-mass verification in [Mohanty2026-AC] or [Mohanty2024-Cell], or RDKit-verified in [Notebook].
- **Confirmed (notebook-verified)** — exact mass independently checked against a proposed formula/SMILES in [Notebook], but not published/peer-reviewed.
- **Specialist heuristic** — stated by the specialist in transcripts, often without a formal error-rate estimate; usable as supporting evidence, not standalone proof.
- **Best-effort / unresolved** — flagged as uncertain in the source itself (illegible scan, ambiguous ring-fusion, not mass-confirmed). Never present these as confirmed identifications.
