"""Ammonium-adduct check among co-eluting ions (positive mode).

Rule [Specialist heuristic -- Revision-2026-09-21], `references/dust_region_rules.md` §5:
a carboxylate (more generally an acidic anionic group) is more likely to be detected as
an ammonium adduct; if the ammonium adduct is not seen among the ions that co-elute, the
group may be blocked (e.g. methyl ester, another substituent). "What we don't see is
informative as well."

The hard part is *when absence counts*. Absence only says something if the data could
have shown the adduct, so this module returns one of:

  present         an ammonium adduct of this compound was found (or the precursor is one)
  absent          it was searched for, in data able to show it, and not found
  ambiguous       only the partner 17.0265 BELOW the precursor was found -- the precursor
                  may itself be the ammonium adduct, or the lower ion may be an in-source
                  fragment; neither claim is made
  not_assessable  no MS1 and no feature table (or the precursor's own feature could not be
                  located), so nothing can be inferred
  not_applicable  negative mode -- this rule is positive-only

and, for `absent`, whether the absence is informative at all: it is not when the mobile
phase supplies no ammonium (`mobile_phase_ammonium="no"`); with "unknown" the caveat is
carried into the report.

Rule [Specialist heuristic -- Revision-2026-10-12], `references/dust_region_rules.md` §5a:
"we see ammonium adducts when a free carboxylic acid is present". The result is therefore
also returned as `free_acid_candidates`, the action to take on candidate structures that
carry a free acidic group (free -COOH, -SO3H, ...), counted on the whole intact molecule:

  ruled_out     absent, informative, mobile phase confirmed to contain ammonium
  disfavoured   absent, informative, mobile-phase ammonium unknown
  favoured      present (unless a group common to all candidates explains the adduct)
  not_affected  absent but uninformative, ambiguous, not assessable, not applicable

Blocked candidates (esters, amides, lactones) move the opposite way. An unstated mobile phase ("unknown") is
assumed to contain some ammonium [report reviewers, Oct 12 2026]. The inference on
its own is `tentative`; the §5a table gives the tier of the ranking. It never names a
substituent -- choosing among blocked candidates needs fragment evidence.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

import numpy as np

import gnps2_io
import ms1_context
from spectrum_io import Spectrum

# [M+NH4]+ minus [M+H]+ = NH3.
NH3_SHIFT = 18.033823 - 1.00727646677


@dataclass
class AmmoniumAssessment:
    state: str
    informative: Optional[bool] = None
    inference: Optional[str] = None
    confidence: Optional[str] = None
    evidence: list = field(default_factory=list)
    searched: dict = field(default_factory=dict)
    mobile_phase_ammonium: str = "unknown"
    area_ratio: Optional[dict] = None
    caveats: list = field(default_factory=list)
    # dust_region_rules.md §5a: action on candidates with a free acidic group
    free_acid_candidates: str = "not_affected"

    def to_dict(self) -> dict:
        return dict(self.__dict__)


def _quant_evidence(quant, row, precursor_mz, mz_tol, rt_tol_min):
    """Partners of the precursor's feature: up (+NH3, ammonium adduct) and down (-NH3)."""
    up, down = [], []
    for other in quant.coeluting_with(row, rt_tol_min):
        if abs(other.mz - (precursor_mz + NH3_SHIFT)) <= mz_tol:
            up.append(other)
        elif abs(other.mz - (precursor_mz - NH3_SHIFT)) <= mz_tol:
            down.append(other)
    return up, down


def assess_ammonium(precursor_mz: Optional[float],
                    polarity: Optional[str] = None,
                    ion_form_adduct: Optional[str] = None,
                    ms1: Optional[Spectrum] = None,
                    quant: Optional[gnps2_io.QuantTable] = None,
                    feature_id: Optional[int] = None,
                    rt_seconds: Optional[float] = None,
                    mobile_phase_ammonium: str = "unknown",
                    mz_tol: float = 0.01, rt_tol_min: float = 0.1,
                    ms1_min_relative_intensity: float = 0.005) -> AmmoniumAssessment:
    """See the module docstring for the states. `ion_form_adduct` is a normalized label."""
    result = AmmoniumAssessment(state="not_assessable", mobile_phase_ammonium=mobile_phase_ammonium)

    if polarity == "negative":
        result.state = "not_applicable"
        result.inference = ("Ammonium-adduct inference is positive-mode only; the negative-mode analogue "
                            "([M-H]-, formate/acetate adducts) has no rule written yet.")
        return result
    if precursor_mz is None:
        result.inference = "no precursor m/z"
        return result
    if polarity is None:
        result.caveats.append("polarity not stated; positive mode assumed")

    # ---- what can be searched -------------------------------------------------
    ms1_searchable = False
    if ms1 is not None and ms1.mz.size:
        anchor = ms1_context.find_peak(ms1, precursor_mz, mz_tol)
        ms1_searchable = anchor is not None
        result.searched["ms1"] = (f"MS1 scan {ms1.scan}: precursor found, searchable" if ms1_searchable
                                  else f"MS1 scan {ms1.scan}: precursor not found in it, so its adducts "
                                       "cannot be judged from it")
    else:
        result.searched["ms1"] = "no MS1 scan"

    row = None
    quant_searchable = False
    if quant is not None:
        if feature_id is not None:
            row = quant.by_id(feature_id)
        if row is None:
            rt_min = None if rt_seconds is None else rt_seconds / 60.0
            found = quant.find(precursor_mz, rt_min, mz_tol=mz_tol, rt_tol_min=rt_tol_min)
            row = found[0] if len(found) == 1 else None
        quant_searchable = row is not None
        result.searched["quant"] = (f"feature {row.row_id} located, searchable" if row is not None
                                    else "the precursor's own feature was not found (or matched several), "
                                         "so co-eluting features cannot be judged")
    else:
        result.searched["quant"] = "no feature table"

    # ---- evidence -------------------------------------------------------------
    present, reverse = [], []

    if ion_form_adduct == "[M+NH4]+":
        present.append({"source": "ion form", "detail": "the MS1 ion-form assessment identified the precursor "
                                                        "itself as [M+NH4]+"})

    if ms1_searchable:
        base = float(ms1.intensity.max())
        for label, target, bucket in (("+NH3 above precursor", precursor_mz + NH3_SHIFT, present),
                                      ("-NH3 below precursor", precursor_mz - NH3_SHIFT, reverse)):
            hit = ms1_context.find_peak(ms1, target, mz_tol)
            if hit is not None and hit[1] >= base * ms1_min_relative_intensity:
                bucket.append({"source": "MS1", "detail": f"peak at m/z {hit[0]:.4f} ({label}; expected "
                                                          f"{target:.4f}), MS1 scan {ms1.scan}"})

    if quant_searchable:
        if row.best_ion == "[M+NH4]+":
            present.append({"source": "feature table",
                            "detail": f"feature {row.row_id} is labelled [M+NH4]+ by ion-identity/adduct annotation"})
        up, down = _quant_evidence(quant, row, precursor_mz, mz_tol, rt_tol_min)
        for other in up:
            present.append({"source": "feature table",
                            "detail": f"co-eluting feature {other.row_id} at m/z {other.mz:.4f} "
                                      f"(+NH3 above precursor), RT {other.rt_min:.3f} min"})
        for other in down:
            reverse.append({"source": "feature table",
                            "detail": f"co-eluting feature {other.row_id} at m/z {other.mz:.4f} "
                                      f"(-NH3 below precursor), RT {other.rt_min:.3f} min"})
        if up:
            areas_precursor = quant.areas_for(row.row_id)
            areas_partner = quant.areas_for(up[0].row_id)
            if areas_precursor is not None and areas_partner is not None and areas_precursor.sum() > 0:
                both = (areas_precursor > 0) & (areas_partner > 0)
                result.area_ratio = {
                    "definition": "sum(area of +NH3 partner) / sum(area of precursor), all samples",
                    "ratio": round(float(areas_partner.sum() / areas_precursor.sum()), 4),
                    "samples_with_both": int(both.sum()),
                    "note": "abundance context only; areas are not comparable across samples' ionization",
                }

    result.evidence = present + reverse

    # ---- state ----------------------------------------------------------------
    if present:
        result.state = "present"
        result.informative = True
        result.inference = ("An ammonium adduct is present among the co-eluting ions: a free carboxylic "
                            "acid (or another acidic anionic group able to pair with NH4+) is plausible. "
                            "Candidate structures with a free acidic group are favoured over blocked ones "
                            "(esters, amides), unless a group shared by all candidates explains the adduct "
                            "(dust_region_rules.md §5a).")
        result.confidence = "tentative"
        result.free_acid_candidates = "favoured"
    elif reverse:
        result.state = "ambiguous"
        result.inference = ("Only an ion 17.0265 BELOW the precursor was found. The precursor may itself be "
                            "the ammonium adduct, or the lower ion may be an in-source fragment; no claim "
                            "is made.")
    elif ms1_searchable or quant_searchable:
        result.state = "absent"
        if mobile_phase_ammonium == "no":
            result.informative = False
            result.inference = ("No ammonium adduct among the co-eluting ions, but the mobile phase supplies "
                                "no ammonium, so this absence is NOT informative.")
        else:
            result.informative = True
            result.confidence = "tentative"
            result.inference = ("No ammonium adduct among the co-eluting ions although the data could have "
                                "shown one: no free carboxylic acid is expected -- the acidic group that would "
                                "pair with NH4+ is probably blocked or absent (e.g. an ester, an amide, another "
                                "substituent). Use this to rank candidates: those with a free -COOH are "
                                + ("ruled out" if mobile_phase_ammonium == "yes" else "disfavoured")
                                + ", blocked ones favoured (dust_region_rules.md §5a). The substituent is "
                                "not identified.")
            result.free_acid_candidates = ("ruled_out" if mobile_phase_ammonium == "yes" else "disfavoured")
            if mobile_phase_ammonium == "unknown":
                result.caveats.append(
                    "mobile-phase ammonium not stated: assumed present (most acetonitrile-containing "
                    "buffers carry some) -- say so in the report; if the mobile phase in fact lacks "
                    "ammonium, this absence means nothing")
        if quant_searchable and not ms1_searchable:
            result.caveats.append("searched the feature table only (no usable MS1)")
    else:
        result.state = "not_assessable"
        result.inference = ("Not assessable: no MS1 scan containing the precursor and no feature table entry "
                            "for it. Nothing is inferred from the absence of an ammonium adduct.")
    return result


# --------------------------------------------------------------------------
# Consistency check against the annotation (dust_region_rules.md §5 item 5)
# [report reviewers, Oct 12 2026]: a present [M+NH4]+ suggests a group that can carry a
# negative charge (free carboxylate, taurine SO3-, other sulfonate, sulfate, phosphate);
# an absent one suggests none. A trend used as a consistency check, never as proof.
# --------------------------------------------------------------------------

ACIDIC_GROUPS = ("free_carboxylate", "taurine", "sulfonate", "sulfate", "phosphate")


def ammonium_consistency(assessment: AmmoniumAssessment, acidic_groups) -> dict:
    """Compare the ammonium state with the acidic groups in the proposed annotation.

    `acidic_groups`: iterable of names from ACIDIC_GROUPS present in the annotated structure
    (empty when every acidic group is blocked). Returns {"status", "message"} where status is
    "flag" (inconsistency to look at), "note" (taurine exception), "consistent" or
    "not_applicable". Never changes a tier.
    """
    groups = set(acidic_groups)
    unknown = groups - set(ACIDIC_GROUPS)
    if unknown:
        raise ValueError(f"unknown acidic group(s) {sorted(unknown)}; use {ACIDIC_GROUPS}")

    if assessment.state == "absent" and assessment.informative:
        flagged = groups & {"free_carboxylate", "sulfonate", "sulfate", "phosphate"}
        if flagged:
            return {"status": "flag",
                    "message": ("No [M+NH4]+ among the co-eluting ions, but the annotation carries "
                                + ", ".join(sorted(flagged)) + ", which would usually show one. "
                                "Inconsistency to look at (a trend, not proof); no tier change.")}
        if "taurine" in groups:
            return {"status": "note",
                    "message": ("No [M+NH4]+ for a taurine conjugate: taurine conjugates do not always "
                                "show NH4+ adducts (Notebook p.24). Noted, not flagged.")}
        return {"status": "consistent",
                "message": "No [M+NH4]+ and no free acidic group in the annotation: consistent."}
    if assessment.state == "present":
        if not groups:
            return {"status": "flag",
                    "message": ("[M+NH4]+ present, but every acidic group in the annotation is blocked. "
                                "Inconsistency to look at (a trend, not proof); no tier change.")}
        return {"status": "consistent",
                "message": "[M+NH4]+ present and the annotation carries a group that can hold a negative charge."}
    return {"status": "not_applicable",
            "message": "Ammonium result not informative here; no consistency check."}


# --------------------------------------------------------------------------
# Cache summary (adduct_context.py --summary): ready-to-paste report rows.
# Formatting only -- the state comes from assess_ammonium, exactly as in the pre-pass.
# --------------------------------------------------------------------------

AMMONIUM_SOURCE = "dust_region_rules.md §5 / §5a — [Specialist heuristic — Revision-2026-10-12]"


def _sci(x: float) -> str:
    return f"{x:.1e}".replace("e+0", "e").replace("e+", "e")


def chromatography_rows(cache_meta: dict) -> list:
    """Section 8 rows from the cached whole-run XICs: one per adduct trace."""
    target_rt = (cache_meta["target"].get("rt_seconds") or 0) / 60.0
    rows = []
    for trace in cache_meta["xic"]["traces"]:
        peaks = trace["peaks"]
        if not peaks:
            text = "no peak above 2% of the trace maximum (trace empty)"
        else:
            parts = []
            for p in peaks:
                mark = " ← this scan" if abs(p["rt_min"] - target_rt) <= 0.1 else ""
                parts.append(f"{p['rt_min']:.2f} ({_sci(p['height'])}){mark}")
            text = ", ".join(parts)
        label = f"{trace['mz']:.4f} {trace['label']}" + (" (precursor)" if trace["is_precursor_form"] else "")
        rows.append({"trace": label, "peaks": text})
    return rows


def ammonium_report_row(assessment: AmmoniumAssessment, cache_meta: dict) -> dict:
    """The Section 4 row for the ammonium result: {"table": confirmatory|exclusionary|unresolved, "row": {...}}.

    The text restates assess_ammonium's state, inference and caveats; it adds no rule."""
    ion_form = cache_meta.get("ion_form") or {}
    best = ion_form.get("best") or {}
    precursor = cache_meta["target"]["precursor_mz"]
    nh4_mz = precursor + NH3_SHIFT if best.get("adduct") in (None, "[M+H]+") else None
    partners = ", ".join(f"{c['adduct']} {c['observed_mz']:.4f}" for c in best.get("corroborating_ions", []))
    ms1 = ion_form.get("ms1_scan")
    where = f"MS1 scan {ms1}" if ms1 is not None else "the co-eluting ions"
    caveats = "".join(f" Caveat: {c}." for c in assessment.caveats)
    if assessment.state == "absent" and assessment.informative:
        action = {"ruled_out": "ruled out", "disfavoured": "disfavoured"}.get(assessment.free_acid_candidates,
                                                                              assessment.free_acid_candidates)
        observed = (f"[M+NH4]+ {nh4_mz:.4f} absent from {where}" if nh4_mz else f"No [M+NH4]+ among {where}")
        if partners:
            observed += f", although {partners} were found in it (the MS1 could have shown the adduct)"
        return {"table": "exclusionary", "row": {
            "role": "cargo", "not_observed": observed,
            "rules_out": (f"Candidates with a free acidic group (free –COOH, –SO3H …) are {action}; "
                          "blocked candidates (esters, amides, lactones) favoured. Tentative; names no substituent."
                          + caveats),
            "source": AMMONIUM_SOURCE}}
    if assessment.state == "absent":
        return {"table": "exclusionary", "row": {
            "role": "cargo", "not_observed": f"No [M+NH4]+ among {where}",
            "rules_out": "Nothing: " + assessment.inference + caveats, "source": AMMONIUM_SOURCE}}
    if assessment.state == "present":
        detail = "; ".join(e["detail"] for e in assessment.evidence)
        return {"table": "confirmatory", "row": {
            "role": "cargo", "mz": f"{nh4_mz:.4f}" if nh4_mz else "—", "pct_base": "—",
            "assignment": "[M+NH4]+", "calc": f"{nh4_mz:.4f}" if nh4_mz else "—", "ppm": "—",
            "interpretation": "Ammonium adduct present among the co-eluting ions (" + detail + "): free-acid "
                              "candidates favoured (tentative)." + caveats,
            "source": AMMONIUM_SOURCE}}
    return {"table": "unresolved", "row": {
        "title": f"Ammonium adduct: {assessment.state.replace('_', ' ')}.",
        "text": (assessment.inference or "") + caveats}}


def summarize_cache(cache, mobile_phase_ammonium: str = "unknown") -> dict:
    """Ammonium state (computed as in annotate_spectrum.annotate) plus the paste-ready rows."""
    meta = cache.meta
    spectrum = cache.target
    best = (meta.get("ion_form") or {}).get("best")
    ms1 = ms1_context.nearest_ms1(cache.ms1_spectra, spectrum.rt_seconds, spectrum.scan)
    assessment = assess_ammonium(
        spectrum.precursor_mz, polarity=spectrum.polarity,
        ion_form_adduct=best["adduct"] if (meta.get("ion_form") or {}).get("available") and best else None,
        ms1=ms1, rt_seconds=spectrum.rt_seconds, mobile_phase_ammonium=mobile_phase_ammonium)
    return {"ammonium": assessment.to_dict(),
            "ammonium_row": ammonium_report_row(assessment, meta),
            "chromatography_rows": chromatography_rows(meta),
            "xic_basis": meta["xic_basis"]}


def main(argv=None) -> int:
    import argparse
    import json

    import context_cache

    parser = argparse.ArgumentParser(description="Ammonium state and XIC peak table from an extract_context cache.")
    parser.add_argument("--context", required=True, help="context_<scan>.json from extract_context.py")
    parser.add_argument("--summary", action="store_true", help="print the paste-ready summary (default)")
    parser.add_argument("--mobile-phase-ammonium", choices=["yes", "no", "unknown"], default="unknown")
    parser.add_argument("--json", action="store_true", help="print JSON instead of text")
    args = parser.parse_args(argv)
    out = summarize_cache(context_cache.ContextCache(args.context), args.mobile_phase_ammonium)
    if args.json:
        print(json.dumps(out, indent=2))
        return 0
    amm = out["ammonium"]
    print(f"Ammonium adduct: {amm['state']} (informative: {amm['informative']}; mobile phase: "
          f"{amm['mobile_phase_ammonium']}; free-acid candidates: {amm['free_acid_candidates']})")
    print(f"  {amm['inference']}")
    for c in amm["caveats"]:
        print(f"  caveat: {c}")
    print(f"\nSection 4 {out['ammonium_row']['table']} row:")
    print("  " + json.dumps(out["ammonium_row"]["row"], ensure_ascii=False))
    basis = out["xic_basis"]
    print(f"\nSection 8 chromatography_rows (M = {basis['neutral_mass']} from {basis['adduct']}, {basis['source']}):")
    for row in out["chromatography_rows"]:
        print(f"  {row['trace']:<28} {row['peaks']}")
    return 0


if __name__ == "__main__":
    import os
    import sys

    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    raise SystemExit(main())
