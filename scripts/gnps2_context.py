"""Assemble GNPS2 context (quant table, library matches, network) for one spectrum.

Everything returned is CONTEXT for the report. In particular a library match is a
hypothesis: this module records whether it agrees with the skill's own verdict and
whether its adduct and precursor are consistent -- it never adopts the library name as
the annotation, and a high cosine never raises a confidence tier.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Optional

import numpy as np

import gnps2_io
import network_analogs
import verdict as verdict_mod
from spectrum_io import Spectrum


@dataclass
class GNPS2Inputs:
    quant: Optional[gnps2_io.QuantTable] = None
    library_hits: Optional[dict] = None
    network: Optional[gnps2_io.Network] = None
    feature_id: Optional[int] = None

    @property
    def any(self) -> bool:
        return self.quant is not None or bool(self.library_hits) or self.network is not None


# A transparent, deliberately narrow name heuristic. It is NOT a chemistry classifier: it
# only says whether a library *name* claims to be a bile acid, so agreement/conflict can be
# recorded. "chol" alone is not used -- it would match cholesterol and phosphocholines.
_BILE_ACID_NAME = re.compile(
    r"cholic|cholate|cholan|cholenoic|deoxychol|chenodeoxy|lithochol|ursodeoxy|muricholic|"
    r"hyocholic|hyodeoxy|bile (?:acid|salt)|\b[TG]?(?:UDCA|CDCA|DCA|LCA|HDCA)\b",
    re.IGNORECASE)


def name_suggests_bile_acid(name: Optional[str]) -> Optional[bool]:
    if not name:
        return None
    return bool(_BILE_ACID_NAME.search(name))


def _reconcile(verdict_label: str, name_claims_bile_acid: Optional[bool]) -> tuple:
    """(outcome, plain-language meaning) for one library hit against the skill's verdict."""
    if name_claims_bile_acid is None:
        return "no_library_name", "the library hit carries no compound name"
    skill_bile_acid = verdict_label in (verdict_mod.BILE_ACID, verdict_mod.BILE_ACID_LIKE_DUST_ONLY,
                                        verdict_mod.BILE_ACID_LIKE_STEP0)
    if verdict_label == verdict_mod.UNRESOLVED:
        return "cannot_reconcile", ("the skill's own verdict is unresolved, so there is nothing to agree or "
                                    "disagree with")
    if skill_bile_acid and name_claims_bile_acid:
        return "class_consistent", ("library name and the skill both point to a bile acid; the specific name "
                                    "must still be compared with the skill's evidence (SKILL.md Step 9) and "
                                    "is not adopted")
    if skill_bile_acid and not name_claims_bile_acid:
        return "conflict_library_not_bile_acid", ("the skill finds bile-acid evidence but the library name is "
                                                  "not a bile acid -- examine both before trusting either "
                                                  "(a contaminant class such as PEG can score a high cosine)")
    if not skill_bile_acid and name_claims_bile_acid:
        return "conflict_library_claims_bile_acid", ("the library names a bile acid but the skill finds no "
                                                     "supporting evidence -- the library match is not "
                                                     "accepted as ground truth")
    return "agree_not_bile_acid", "neither the library name nor the skill's evidence points to a bile acid"


def build_gnps2_context(inputs: GNPS2Inputs, spectrum: Spectrum, verdict: verdict_mod.Verdict,
                        ion_form_adduct: Optional[str] = None,
                        skill_isomer_call: Optional[str] = None,
                        mgf_scan: Optional[int] = None,
                        mz_tol: float = 0.01, rt_tol_min: float = 0.1,
                        coelution_rt_tol_min: float = 0.05,
                        resolution: Optional[gnps2_io.FeatureResolution] = None,
                        query_ion_form: Optional[str] = None) -> dict:
    """Report-ready dict. Sections are omitted (not faked) when their input was not supplied."""
    if not inputs.any:
        return {"supplied": False}

    if resolution is None:
        resolution = gnps2_io.resolve_feature(
            spectrum.precursor_mz, spectrum.rt_seconds, quant=inputs.quant, network=inputs.network,
            library_hits=inputs.library_hits, feature_id=inputs.feature_id, mgf_scan=mgf_scan,
            mz_tol=mz_tol, rt_tol_min=rt_tol_min)
    out = {
        "supplied": True,
        "inputs": {"quant_table": inputs.quant is not None,
                   "library_hits": bool(inputs.library_hits),
                   "network": inputs.network is not None},
        "feature_resolution": resolution.to_dict(),
        "note": ("Context only. Library matches are hypotheses, network neighbours are hypotheses about "
                 "relatedness, and peak areas say how much, not what."),
    }
    if resolution.status != "matched":
        return out
    fid = resolution.feature_id

    # ---- quant table ----------------------------------------------------------
    if inputs.quant is not None:
        row = inputs.quant.by_id(fid)
        if row is None:
            out["quant"] = {"available": False, "reason": f"feature {fid} is not in the quant table"}
        else:
            areas = inputs.quant.areas_for(fid)
            coeluting = inputs.quant.coeluting_with(row, coelution_rt_tol_min)
            coeluting.sort(key=lambda r: abs(r.rt_min - row.rt_min))
            out["quant"] = {
                "available": True,
                "feature": row.to_dict(),
                "samples_total": len(inputs.quant.sample_names),
                "samples_detected": int((areas > 0).sum()) if areas is not None else None,
                "coeluting_features": [
                    {"row_id": r.row_id, "mz": round(r.mz, 4), "rt_min": round(r.rt_min, 3),
                     "best_ion": r.best_ion, "is_isf": r.is_isf,
                     "delta_mz_vs_precursor": round(r.mz - row.mz, 4),
                     "same_correlation_group": (row.correlation_group is not None
                                                and r.correlation_group == row.correlation_group)}
                    for r in coeluting[:15]],
                "n_coeluting_features": len(coeluting),
            }

    # ---- network --------------------------------------------------------------
    if inputs.network is not None:
        node = inputs.network.node(fid)
        if node is None:
            out["network"] = {"available": False, "reason": f"node {fid} is not in the network",
                              "source": inputs.network.source, "fields_used": inputs.network.fields_used}
        else:
            # Every delta below is computed from the graphml's node m/z (network_analogs.py);
            # the edge's stored value is kept only as `mass_difference_attr`.
            neighbours = inputs.network.neighbors(node.node_id)
            analogs = network_analogs.build_analogs(inputs.network, node.node_id,
                                                    query_ion_form or ion_form_adduct)
            listed = []
            for n, e in neighbours:
                d = inputs.network.signed_delta(node.node_id, e)
                listed.append({"node_id": n.node_id, "cosine": e.cosine, "delta": d["delta"],
                               "delta_sign": d["sign"], "mass_difference_attr": e.mass_difference,
                               "mz": n.mz, "library_name": n.library_name})
            out["network"] = {
                "available": True,
                "source": inputs.network.source,
                "fields_used": inputs.network.fields_used,
                "mass_data": inputs.network.mass_data,
                "node": node.to_dict(),
                "component_size": inputs.network.component_size(node.node_id),
                "edges_filtered_to_focus": inputs.network.edges_filtered,
                "neighbours": listed,
                "n_neighbours": len(neighbours),
                "analogs": analogs,
                "note": "a neighbour's library name is a hypothesis about relatedness, not an annotation of this node",
            }

    # ---- library hits -------------------------------------------------------------
    hits = list((inputs.library_hits or {}).get(fid, []))
    if not hits and inputs.network is not None:
        node_hit = inputs.network.library_hit(fid)
        if node_hit is not None:
            hits = [node_hit]
    if inputs.library_hits is not None or inputs.network is not None:
        entries = []
        for hit in hits:
            claims = name_suggests_bile_acid(hit.name)
            outcome, meaning = _reconcile(verdict.label, claims)
            entry = hit.to_dict()
            entry.update({
                "name_suggests_bile_acid": claims,
                "name_heuristic": "regex on the library name only; not a chemistry classifier",
                "adduct_agrees_with_ion_form": (None if not (hit.adduct and ion_form_adduct)
                                                else hit.adduct == ion_form_adduct),
                "precursor_delta_mz": (None if hit.query_precursor_mz is None or spectrum.precursor_mz is None
                                       else round(hit.query_precursor_mz - spectrum.precursor_mz, 4)),
                "reconciliation": outcome,
                "reconciliation_meaning": meaning,
            })
            entries.append(entry)
        out["library"] = {
            "available": bool(entries),
            "reason": None if entries else f"no library hit for feature {fid}",
            "hits": entries,
            "skill_verdict": verdict.label,
            "skill_isomer_call": skill_isomer_call,
            "policy": ("A library match is a hypothesis, not ground truth. The annotation is the skill's own "
                       "rationale; cosine is context and never raises a confidence tier."),
        }
    return out
