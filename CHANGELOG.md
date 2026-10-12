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

### Files changed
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
- `scripts/tests/test_dust_gnps2.py` — 4 new tests for the ranking states (full suite with the template tests: 122 passed).

## v3 — baseline

State of `master` at commit `1dd37bd` (dust-region test, ammonium-adduct inference
`[Specialist heuristic — Revision-2026-09-21]`, GNPS2 context, RT-order corroboration, PDF
report template).
