# Fragment-Pattern Fingerprints — Relative-Intensity Matching Within the Dust

Source: **[Notebook-FragmentPatterns]** (see `citations.md`) — a digitized freehand diagnostic-pattern reference grid, source-labeled `"Bile Acid Summary.pdf"`. Data file: `references/diagnostic_fragment_patterns.json` (bundled with this skill). Confidence ceiling for any call sourced only from this file: **`tentative`** — see "Confidence" below.

## What this is

The specialist keeps a personal library of small freehand sketches, each one a "fingerprint" of the **relative height pattern** of a cluster of diagnostic fragment ions for one hydroxyl/ketone position-and-stereochemistry combination (e.g. `3α,6α` vs `3α,6β`, `3α,7α` vs `3α,7β`, `3α,12α` vs `3α,12-keto`, `3α,23R` vs `3α,23S`). This is the same *kind* of material already summarized in prose in `hydroxylation_position_rules.md` §A ("Per-position/stereo grid," sourced to `[Notebook p.15]`) — a small cluster of ions (dominated by the 157/159/161 A/B-ring carbocation triplet, §A) whose *shape*, not just presence/absence, encodes the position/stereo call. `diagnostic_fragment_patterns.json` is a more granular, peak-by-peak digitization of that same class of grid: each entry gives an ordered list of peaks with a labeled `mz` where legible, a visual `rank` (1 = tallest), and an intensity `tier`.

**Relationship to §A's existing grid is not confirmed** — this JSON's `"source"` field names a different scan (`"Bile Acid Summary.pdf"`) than `[Notebook]`'s `"Bile Acid Overview.pdf"` (p.14–15). Treat them as two independently sourced references describing the same *kind* of specialist material, not as duplicates of the same page. See "Known discrepancy" below for a concrete case where they disagree.

## Schema (see the JSON's own `schema_notes` for the authoritative version)

Each pattern entry: `id`, `label` (e.g. `"3α,6α"`), `sketched` (false = label-only placeholder, no pattern drawn yet — never infer a shape for these), `peaks[]` (`order`, `mz` — only when actually handwritten next to that bar, `rank`, `tier`: `max` > `relative max` > `major` > `minor` > `trace` > `unclear`), `annotator_text_notes` (kept separate from peak reads), `ambiguous_marks` (scribbles/overlapping ink/duplicate labels — flagged, never silently resolved), and `confidence` (this digitization's confidence in the visual read: low / low-medium / medium — **not** the specialist's confidence in the underlying chemistry).

## Matching procedure

This mirrors the method used by the companion pattern-matching skill that maintains this same library (cited here rather than restated, to avoid the two drifting apart):

1. Take the query spectrum's peaks in the same m/z neighborhood as the pattern's peaks.
2. Convert the query's relative intensities into the same order/rank/tier representation used by the library.
3. Compare against entries that share at least one labeled m/z anchor (e.g. a query spectrum with a strong 161 lines up first against every `base_peak: 161`-type entry).
4. Compare the **shape** — which position is base, which are suppressed/enhanced relative to that anchor — not just whether an anchor ion is present. Several different position/stereo entries share the same base peak (e.g. 161 is `max` in `3a6a`, `3a6b`, `3a7b`, `3b6a`, `3b12a`), so the anchor alone does not discriminate.
5. Weight a match against a `medium`-confidence entry more heavily than a `low`- or `low-medium`-confidence one, and say so when reporting the match.
6. `sketched: false` entries (e.g. `3b6a`, `3k6k`, `3k6a`, `3k7a`, `3b7k`, `3b12k`) are labels only — there is no pattern to match against yet.

## Where this feeds the workflow

- **Step 1** (`dust_region_rules.md`) establishes *whether* the dust region is present and passable (≥7 odd-mass ring ions) — it does not interpret shape.
- **Step 5** (`hydroxylation_position_rules.md` §A) and **Step 6** (`stereochemistry_and_caveats.md` §1) are where this file's fingerprints actually get used: once the 157/159/161-region ions are read from a bile-acid-consistent spectrum, compare their shape against both §A's prose grid and this JSON library. Agreement between the two independent sources is corroborating (strengthens a `tentative`/`probable` call within the tiers those files already allow — never to `confirmed`); disagreement is reported as a conflict in Section 6 (Unresolved), not resolved in favor of either source.
- This library **never overrides** a paper-validated MassQL tree call (`hydroxylation_position_rules.md` §B, `[Mohanty2026-AC]`). It is supplementary evidence for calls the published tree doesn't reach on its own (e.g. `23R` vs `23S`, `3α,16α`, `3α,Δ5`) or a secondary corroboration/conflict check alongside it.

## Confidence

Same footing as `hydroxylation_position_rules.md` §A's existing grid: transcribed from a small freehand sketch, not independently re-verified against a spectral library, and — per the specialist's own repeated caveat (`stereochemistry_and_caveats.md` §1) — "these are where I'm still learning. I don't have enough standards to prove all these things." **Cap any call sourced only from this file at `tentative`.** Always surface an entry's `ambiguous_marks` when citing it, the same way `[Notebook-PrecursorTables]`'s flagged rows are handled (`citations.md`) — do not present an ambiguous-marked entry as a clean match.

## Known discrepancy (worked example, not resolved)

`hydroxylation_position_rules.md` §A's prose grid states `3α,12β` shows "enhanced 161." This JSON's `3a12b` entry instead has **159** as the base peak (`rank: 1, tier: max`) with no 161 label on any peak at all. This is exactly the kind of conflict "Where this feeds the workflow" above describes: do not pick one source over the other silently — report both, note the conflict, and cap the call at `tentative`/unresolved rather than asserting "enhanced 161" as settled.
