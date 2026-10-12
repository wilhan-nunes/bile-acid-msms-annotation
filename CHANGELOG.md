# Changelog — bile-acid-msms-annotation

Versions follow the skill releases tested in claude.ai (`bile-acid-msms-annotation-vN`, with
minor revisions as `vN.M`).
Each entry records the rule change, the expert reasoning behind it, the report that
prompted it, and the files touched.

## v3.1 — 2026-10-12 (in progress, not yet pushed)

### Rule change: ammonium adducts flag a free carboxylic acid — use it to rank candidates

**Source.** `[Specialist heuristic — Revision-2026-10-12]`, feedback on the v3 report for
scan 5499 of `20240909_Erin_CirMiceBApos_771_StomachConts_618_T8.mzML`
(precursor 669.4142 `[M+H]+`, C35H60N2O8S, cholyl-Met-[C6H13NO3]).

**What the v3 report did.** It found no `[M+NH4]+` (expected 686.4408) among the co-eluting
MS1 ions — even though `[M+Na]+` and `[M+K]+` were present in the same scan, so the MS1
could have shown it — and listed this as a tentative exclusionary row (X10). But in
"Unresolved aspects" it still wrote, for the C6H13NO3 unit, that hydroxy-leucine/isoleucine,
hydroxy-norleucine, threonine ethyl ester and serine propyl ester were equally possible —
"none is supported over the others by a tabulated rule".

**Expert reasoning.** The general rule is that **ammonium adducts are seen when a free
carboxylic acid is present**. In this molecule the cholic C-24 COOH and the Met COOH are both
amidated, so the only possible free carboxyl is on the C6H13NO3 unit. With no `[M+NH4]+`
among the co-eluting ions, a free carboxylic acid is unlikely: the free hydroxy-amino acids
(hydroxy-leucine/isoleucine, hydroxy-norleucine) can be ruled out, and an **ester** (e.g.
threonine ethyl ester, serine propyl ester) is favoured.

**New rule (written into the skill).**
1. The specialist's general rule — free carboxylic acid → ammonium adduct seen — is now the
   default reading of the ammonium check; the older "some bile acids don't form ammonium
   salts" note (Notebook p.24) is kept as the competing explanation that caps the tier.
2. Whenever a formula (of the molecule, a cargo or a cargo sub-unit) leaves several candidate
   identities, the ammonium result **must be applied to the candidate list** before the
   candidates are called indistinguishable. Count free acidic groups (free –COOH, –SO3H,
   glucuronide –COOH, phosphate) on each **whole intact candidate**, then:

   | Ammonium state | Mobile phase NH4+ | Free-acid candidates | Blocked candidates (esters, amides, lactones) | Tier |
   |---|---|---|---|---|
   | absent, informative | yes | ruled out | favoured | `probable` (no free COOH) |
   | absent, informative | unknown | disfavoured | favoured | `tentative`; ask the user |
   | absent | no | not affected | not affected | nothing inferred |
   | present | any | favoured (unless a group shared by all candidates explains it) | disfavoured | `tentative` |
   | ambiguous / not assessable | — | not affected | not affected | nothing inferred |

3. The rule ranks candidates but never names the blocking group; choosing among blocked
   candidates (ethyl vs propyl ester, etc.) still needs fragment evidence.
4. Reports must state the ranking — in the new Section 4 cargo-evidence table (below) — instead
   of "none is supported over the others" whenever the ammonium result is informative.

**Expected effect on the scan-5499 report.** The C6H13NO3 row would read: *"an ester (e.g.
threonine ethyl ester or serine propyl ester) is favoured over a free hydroxy-amino acid
(hydroxy-leucine/isoleucine, hydroxy-norleucine) because no `[M+NH4]+` is seen among the
co-eluting ions; which ester is not determined"* — `tentative` with the mobile phase unknown,
`probable` if the mobile phase is confirmed to contain ammonium.

### Report template change: new "Cargo evidence" table in Section 4

**Source.** User review of the scan-5499 report (2026-10-12): cargo possibilities were split
between Section 3 (Proposed annotation) and Section 6 (Unresolved aspects). All of them should
be organised in one dedicated table. Approved from a preview of the scan-5499 report; the
"residue bound to the bile acid" group was then simplified by dropping ruled-out candidates.

**What changes in the report.**
1. Section 4 keeps the confirmatory and exclusionary tables unchanged and adds a third table,
   **Cargo evidence — what is attached to the bile acid**, after the exclusionary table.
2. It is grouped by the question the cargo raises (composition; residue bound to the bile acid;
   bond to the bile acid; bond between units; identity of each unresolved unit). Each group
   header carries the call and tier.
3. One row per candidate, `A1…`: candidate (+ formula / free-acid count), evidence for and
   evidence against (short reason + chips linking to the C/X rows), status (`supported`,
   `favoured`, `possible`, `disfavoured`, `unresolved`) and tier.
4. **Only candidates still in play are listed.** Ruled-out candidates (e.g. MetO-Leu, plain
   cholyl-Met, taurine/glycine/… for scan 5499) stay in the exclusionary table only; the
   renderer rejects `status: ruled_out` in the cargo table.
5. Section 3 gives one call per cargo aspect and points to the A rows; Section 6 lists only what
   stays open and what would settle it. Section 9 tree leaves may cite A ids.

### Rule change: check the diet when a compound is typical of another clade (Section 7)

**Source.** `[User feedback — Revision-2026-10-12 (diet)]`, review of the v3 report for scan 3407
of `20240909_Erin_CirMiceBApos_004_IlealCont_134_T12__1_.mzML` (cholyl-cysteinolic acid,
C27H47NO8S, `[M+NH4]+` 563.3360).

**What the v3 report did.** The annotation was correct, and Section 7 correctly noted that
cysteinolic-acid amides are documented in marine fish `[Hagey-Fishes]`. But it ended with
"whether this conjugate is host-made, microbial or diet-derived cannot be judged from MS/MS".

**Expert reasoning.** The open question was how a fish-type compound gets into mice. The study
fed LabDiet 5010, whose 4th ingredient is **Fish Meal** (verified on the manufacturer's page,
2026-10-12). Fish meal is made from whole fish, so a fish bile acid in mouse gut contents is
expected if it is diet-derived.

**New rule (written into the skill).**
1. When the annotated compound is documented mainly in another clade (fish, sharks, birds,
   reptiles), Section 7 checks the **diet** before calling the origin unknown.
2. Diet is an optional input. If it is missing, the skill **does not ask** — it states in
   Sections 6 and 7 that the diet was not provided and is the first thing to check.
3. Section 7 is written in three parts, always in this order: **host prior**, **expected
   producer** (clade + citation), **plausible route** (diet-derived plausible / diet checked,
   no match / diet not provided / not needed), followed by follow-ups that would test the route:
   run the chow; purified fish-free diet control; stomach → small intestine → faeces gradient;
   co-occurring markers of the same source; germ-free/antibiotic animals.
4. Context only: it never changes a tier and never rescues a weak spectral call.
5. A verified-chow table records checked diets; a chow not in it is *unknown*, not fish-free.
   Seeded with LabDiet 5010 only (Fish Meal 4th, Porcine Animal Fat 10th).
6. The same question is raised for unusual conjugates in **stomach contents** (e.g. scan 5499).

### Files changed (all of v3.1; full test suite: 125 passed)
- `references/source_and_diet_context.md` — **new**: when to apply the diet check, diet as an
  optional input, verified-chow table, three-part Section 7, follow-ups, scan-3407 worked example.
- `references/nomenclature_glossary.md` — taxonomic priors point to the diet check.
- `references/citations.md` — new tags `[User feedback — Revision-2026-10-12 (diet)]` and
  `[LabDiet-5010]`.
- `SKILL.md` — reference-file table, input handling (optional diet), Section 7 description,
  placement table and "When to ask the user" (diet is noted, not asked for).
- `scripts/report_template/report_template.html` / `render_report.py` — Section 7 renders
  `species_context_rows` (Host prior / Expected producer / Plausible route, order enforced) and
  `species_context_followups`; the free-text `species_context_text` stays as the lead line.
- `scripts/report_template/example_context.json` (+ regenerated `example_rendered.html/.pdf`) —
  example Section 7 in the three-part form.
- `scripts/tests/test_report.py` — 3 new tests for Section 7.
- `scripts/report_template/report_template.html` — cargo-evidence table markup and styles;
  Section 9 note mentions A chips.
- `scripts/report_template/render_report.py` — validates `cargo_evidence_groups` (required
  fields, allowed statuses, no `ruled_out`, unique ids, cited C/X ids exist), colors the A chips
  from the palette, and lets tree nodes cite A ids.
- `scripts/report_template/example_context.json` (+ regenerated `example_rendered.html/.pdf`) —
  the scan-2588 taurine example now has a two-group cargo table and its Section 3 row points to it.
- `scripts/tests/test_report.py` — 6 new tests for the cargo table.
- `references/dust_region_rules.md` — §5 restates the general rule; new **§5a** "Using the
  ammonium result to rank candidate structures" (procedure, tier table, scan-5499 worked
  example, now pointing to the cargo-evidence table); §5 outcome and supersession wording updated. — §5 restates the general rule; new **§5a** "Using the
  ammonium result to rank candidate structures" (procedure, tier table, scan-5499 worked
  example); §5 outcome and supersession wording updated.
- `references/conjugate_fragments.md` — §"Ammonium adducts": adds the 2026-10-12 general rule
  and the instruction to rank candidates rather than only report absence.
- `references/citations.md` — new source tag `[Specialist heuristic — Revision-2026-10-12]`.
- `SKILL.md` — Step 3 applies the ammonium ranking to unresolved cargo candidates and records
  them in the cargo-evidence table; Output-format Sections 3, 4 and 6 describe the new table;
  pre-pass reading notes, placement table and "When to ask the user" updated; reference-file
  table points Step 3 to §5a.
- `scripts/adduct_context.py` — new `free_acid_candidates` field
  (`ruled_out` / `disfavoured` / `favoured` / `not_affected`) and inference text naming the
  free carboxylic acid and the ranking.
- `scripts/annotate_spectrum.py` — Markdown pre-pass output prints `free_acid_candidates`.
- `scripts/README.md` — documents the new field.
- `SKILL.md` frontmatter — `description` is now quoted; unquoted, its `: ` made the YAML invalid and the skill failed packaging validation.
- `scripts/tests/test_dust_gnps2.py` — 4 new tests for the ranking states.

## v3 — baseline

State of `master` at commit `1dd37bd` (dust-region test, ammonium-adduct inference
`[Specialist heuristic — Revision-2026-09-21]`, GNPS2 context, RT-order corroboration, PDF
report template).
