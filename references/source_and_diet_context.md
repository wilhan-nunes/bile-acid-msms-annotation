# Source and Diet Context (Section 7) — why a compound may be in this sample

*Added in v3.1 (2026-10-12) from user feedback on the scan-3407 report — `[User feedback — Revision-2026-10-12 (diet)]`.*

Section 7 used to stop at the host prior: does the sample's species favour or argue against
the call? That leaves a gap when the spectrum gives a confident call for a compound that is
**documented mainly in another group of animals** — the report could only say the origin
"cannot be judged". This file adds a third possible origin, **diet**, and a fixed structure
for Section 7.

Everything here is **context, never evidence**. It does not raise or lower any tier, and it
is never used to rescue a weak spectral call: the annotation must stand on the spectrum
alone, otherwise the reasoning becomes circular ("it is a fish bile acid because the chow has
fish, and the chow matters because it is a fish bile acid").

## 1. When to apply it

Apply the diet check when the annotated compound — its core, its cargo, or the combination —
is **atypical for the host**, i.e. documented mainly in another clade. Typical triggers in a
rodent or human sample:

- conjugates documented in fish, e.g. **cysteinolic-acid amides** `[Hagey-Fishes]`;
- C27 bile alcohols and their sulfates (e.g. scymnol, characteristic of sharks/elasmobranchs —
  `nomenclature_glossary.md` §"Taxonomic/phylogenetic priors");
- cores or side-chain patterns the glossary assigns to birds or reptiles (16α-OH with a strong
  208.0635 D-ring marker; C27 acids in "older" lineages).

Where the expected producer comes from: `nomenclature_glossary.md` §"Taxonomic/phylogenetic
priors", the Hagey taxon volumes when present, or the separate `bile-acid-taxonomy` skill when
it is installed. Cite whichever was used; if none covers the compound, say so and skip the
"expected producer" part rather than guessing.

## 2. Diet as an input — mention it, do not ask

Diet (chow product name, or its ingredient list) is an **optional input**, like the
mobile-phase ammonium. If it was not supplied and the compound is atypical for the host,
**do not stop to ask** — write in Section 7 that the diet was not provided and that it is the
first thing to check (and list it in Section 6). If the diet *is* given and web access is
available, look up the manufacturer's ingredient list, cite the page, and record the
ingredient's position (ingredients are listed in descending order by weight).

Animal-derived ingredients that can carry another clade's bile acids: **fish meal** (whole
fish, gallbladder included), poultry/meat meals and by-products, animal fats, bone meal.

### Reference table — chows already verified

Only chows whose ingredient list has been checked against the manufacturer's page go here.
Add a row only after verifying it; record the date.

| Diet | Animal-derived ingredients (position in list) | Fish-derived? | Verified | Source |
|---|---|---|---|---|
| LabDiet 5010 Laboratory Autoclavable Rodent Diet | Fish Meal (4th); Porcine Animal Fat (10th) | **Yes** | 2026-10-12 | labdiet.com/product/detail/5010-laboratory-autoclavable-rodent-diet |

A chow not in the table is **unknown**, not "fish-free" — look it up or say it was not checked.

## 3. Section 7 structure (three parts)

Write Section 7 as three labelled parts, always all three and in this order (template field
`species_context_rows`, rendered as a small table, then `species_context_followups` as a list;
keep `species_context_text` for a one-line lead such as "Prior, not evidence."):

1. **Host prior** — what the filename/metadata says about the host and sample site, and what
   the host's usual profile predicts (e.g. mouse → taurine conjugation, muricholic cores).
2. **Expected producer** — the clade in which the annotated compound is documented, with its
   citation; or "typical for the host" when nothing points elsewhere.
3. **Plausible route** — one of:
   - *diet-derived plausible*: the diet contains material from the expected producer (quote the
     ingredient and its position, cite the page);
   - *diet checked, no matching ingredient*: origin open (host, microbial, other exposure);
   - *diet not provided*: say so and that it is the first thing to check — origin open;
   - *not needed*: the compound is typical for the host (a diet note may still be added).

Then list the follow-ups (§4) that would test the route.

## 4. Follow-ups that would test a dietary origin

Offer the ones that fit the data at hand:

- **Run the chow itself** — extract it and look for the same feature (m/z, RT, MS2).
- **Purified, fish-free diet control** — animals on an AIN-93-type purified diet should lose
  the feature if it is diet-derived.
- **Gut-site gradient** — a diet-derived compound should be richest in stomach contents and
  fall off along the tract (stomach → small intestine → caecum → faeces); a host- or
  microbe-made one usually does not follow that order. Use the sample-site part of the filename
  and any other runs of the same study.
- **Co-occurring markers of the same source** — other compounds typical of the expected
  producer in the same run (e.g. other cysteinolic conjugates, C27 bile alcohols) strengthen a
  dietary origin; their absence does not exclude it.
- **Germ-free / antibiotic-treated animals** — separate a dietary origin from microbial
  formation in the gut (`[Mohanty2024-Cell]` uses antibiotic-treated mice to argue against
  non-enzymatic amidation during sample preparation).

## 5. Worked example — scan 3407 (`20240909_Erin_CirMiceBApos_004_IlealCont_134_T12__1_.mzML`)

Annotation: cholyl-cysteinolic acid (C27H47NO8S, measured `[M+NH4]+` 563.3360).

| Part | Finding |
|---|---|
| Host prior | Mouse ileal contents ("CirMice … IlealCont"); mouse priors favour taurine conjugation and muricholic cores — neither seen here. |
| Expected producer | Cysteinolic-acid amides are documented in marine fish `[Hagey-Fishes]`. |
| Plausible route | **Diet-derived plausible**: the study used LabDiet 5010, whose 4th ingredient is Fish Meal (verified 2026-10-12). |
| Follow-ups | Run the chow; compare with a purified fish-free diet; compare stomach vs ileal vs faecal levels in the same study; look for other fish-type conjugates in the run. |

Tier of the annotation is unchanged by any of this; the report states only that the presence
of a fish-type conjugate in a mouse is *expected if diet-derived*.

## 6. Same question for other unusual conjugates

The check is not specific to fish. Any unusual conjugate found in **stomach contents**
(e.g. the cholyl-Met-C6H13NO3 conjugate of scan 5499) may come from the chow; note the sample
site and, when the diet is known, whether it contains a plausible source. Without a matching
ingredient this stays a follow-up suggestion, not a claim.
