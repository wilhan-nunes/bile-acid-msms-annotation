#!/usr/bin/env python3
"""Deterministic bile-acid annotation for a single MS2 spectrum.

Runs the core-class screening queries and the isomer catalog against one
spectrum, walks the classification tree, and -- when the input is an mzML --
assigns the ion form from the MS1 scan at the same retention time.

    python annotate_spectrum.py --context out/context_1234.json --json-out out/prepass.json --md-out out/prepass.md
    python annotate_spectrum.py --mzml run.mzML --scan 1234
    python annotate_spectrum.py --mgf specs.mgf --scan 12
    python annotate_spectrum.py --peaks spectrum.tsv --precursor 391.2843
    python annotate_spectrum.py --context out/context_1234.json --engine both   # borderline calls only

--engine pure (the transparent evaluator) is the default. Use --engine both only when a tree
call is borderline (an observed ratio within 10% of a bound) or the user asks for it.

Optional GNPS2 context (a feature/quant table, library matches, a network graphml) can
be supplied with --quant / --library-hits / --graphml. It is context only: library
matches are hypotheses and are never adopted as the annotation.

This covers only the deterministic part of annotation: the bile-acid consistency
verdict (diagnostic pair + dust region), hydroxylation count, core class, and the isomer
bin the published rules reach. Conjugate/cargo identification, stereochemistry, and the
final structural description remain literature reasoning in SKILL.md.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import adduct_context
import core_loss_screen
import dust_region
import gnps2_context
import gnps2_io
import ms1_context
import msql_eval
import network_analogs
import query_catalog
import spectrum_io
import tree_classifier
import verdict as verdict_mod



# Dust rules were characterised at NCE ~44-45; below this the dust is still read, with a caveat.
LOW_COLLISION_ENERGY = 44.0

_CORE_HIT_RE = re.compile(r"^C(\d+) - (Non|Mono|Di|Tri|Tetra|Penta)hydroxy$")
_OH_WORDS = {"Non": 0, "Mono": 1, "Di": 2, "Tri": 3, "Tetra": 4, "Penta": 5}


def _core_hint(core_hits, step0) -> list | None:
    """What the core-class queries (C23/C24/C27 x n-hydroxy) or, failing them, the Step 0 core-loss
    ladder say about the core: [{carbons, hydroxyls, source}], for dust_region.classify_precursor.
    Alkamine, aceto and bile-alcohol queries are not acid cores and give no hint."""
    hints = []
    for name in core_hits:
        m = _CORE_HIT_RE.match(name)
        if m:
            hints.append({"carbons": int(m.group(1)), "hydroxyls": _OH_WORDS[m.group(2)],
                          "source": f"core pair {name}"})
    if not hints:
        best = (step0.get("core_loss") or {}).get("best")
        if best:
            hints.append({"carbons": best["carbons"], "hydroxyls": best["hydroxyls"],
                          "source": f"Step 0 core loss C{best['carbons']} {best['hydroxyls']} OH "
                                    f"(residual {best['observed_mz']})"})
    return hints or None


def annotate(spectrum, ms1_spectra=None, ms2_spectra=None,
             rt_window_seconds: float = 10.0,
             gnps2: "gnps2_context.GNPS2Inputs" = None,
             mobile_phase_ammonium: str = "unknown",
             mgf_scan=None,
             dust_params: "dust_region.DustParams" = None) -> dict:
    """Run the full deterministic pipeline on one spectrum."""
    core_queries = query_catalog.load_core_screen_queries()
    isomer_queries = query_catalog.load_isomer_queries()
    tree = query_catalog.load_tree()

    core_results = msql_eval.evaluate_catalog(core_queries, spectrum)
    isomer_results = msql_eval.evaluate_catalog(isomer_queries, spectrum)

    core_hits = msql_eval.passed_query_names(core_results)
    isomer_hits = msql_eval.passed_query_names(isomer_results)

    classification = tree_classifier.check_classification_paths(isomer_hits, tree)

    if ms1_spectra:
        ion_form = ms1_context.assess_ion_form(spectrum, ms1_spectra)
    else:
        ion_form = ms1_context.IonFormAssessment(
            available=False,
            reason=(
                "no MS1 data in this input -- supply an mzML with --scan to have the "
                "ion form determined rather than assumed"
            ),
            precursor_mz=spectrum.precursor_mz,
        )

    coelution = (
        ms1_context.coeluting_ms2(ms2_spectra, spectrum, rt_window_seconds)
        if ms2_spectra else
        {"available": False, "reason": "no other MS2 scans in this input",
         "same_precursor": [], "other_precursors": []}
    )

    ion_form_adduct = ion_form.best.adduct if (ion_form.available and ion_form.best) else None
    gnps2 = gnps2 or gnps2_context.GNPS2Inputs()

    # -- GNPS2 feature resolution (also gives the outlier policy its co-eluting features) --
    resolution = None
    coeluting_features = None
    if gnps2.any:
        resolution = gnps2_io.resolve_feature(
            spectrum.precursor_mz, spectrum.rt_seconds, quant=gnps2.quant, network=gnps2.network,
            library_hits=gnps2.library_hits, feature_id=gnps2.feature_id, mgf_scan=mgf_scan)
        if resolution.status == "matched" and gnps2.quant is not None:
            row = gnps2.quant.by_id(resolution.feature_id)
            if row is not None:
                near = sorted(gnps2.quant.coeluting_with(row), key=lambda r: abs(r.rt_min - row.rt_min))
                coeluting_features = [{"row_id": r.row_id, "mz": round(r.mz, 4),
                                       "rt_min": round(r.rt_min, 3), "is_isf": r.is_isf} for r in near[:5]]

    # -- bile-acid consistency: diagnostic pair + dust region (dust_region_rules.md) --
    polarity = spectrum.polarity
    dust = dust_region.analyze_dust(spectrum, dust_params or dust_region.DustParams(), polarity)
    class_adduct, class_adduct_source = ion_form_adduct, ("MS1 ion-form assessment" if ion_form_adduct else None)
    if class_adduct is None and resolution is not None and resolution.status == "matched" and gnps2.quant is not None:
        table_row = gnps2.quant.by_id(resolution.feature_id)
        if table_row is not None and table_row.best_ion:
            class_adduct, class_adduct_source = table_row.best_ion, "feature-table ion-identity annotation"
    # -- Step 0: ion-form and core neutral-loss screen (adduct-agnostic evidence) --
    ms1 = ms1_context.nearest_ms1(ms1_spectra, spectrum.rt_seconds, spectrum.scan) if ms1_spectra else None
    step0 = core_loss_screen.screen(spectrum, ms1, polarity)
    precursor_class = dust_region.classify_precursor(spectrum.precursor_mz, class_adduct,
                                                     core_hint=_core_hint(core_hits, step0))
    precursor_class.adduct_source = class_adduct_source
    outlier_actions = dust_region.apply_outlier_policy(dust, precursor_class, coeluting_features)
    pair_present = bool(core_hits)
    pair_gate = _pair_gate(core_hits, core_results)
    if polarity == "negative":
        verdict = verdict_mod.negative_mode_verdict(step0["bile_acid_evidence"])
    elif not dust.applicable:
        verdict = verdict_mod.not_assessable_verdict(dust.reason or "dust region not assessable")
    else:
        verdict = verdict_mod.decide_verdict(pair_present, dust.passes, step0["core_loss"]["hit"],
                                             pair_relaxed=pair_gate == "relaxed")

    # -- ammonium adduct among co-eluting ions -----------------------------------
    feature_for_quant = (resolution.feature_id if resolution is not None and resolution.status == "matched"
                         else None)
    ammonium = adduct_context.assess_ammonium(
        spectrum.precursor_mz, polarity=polarity, ion_form_adduct=ion_form_adduct, ms1=ms1,
        quant=gnps2.quant, feature_id=feature_for_quant, rt_seconds=spectrum.rt_seconds,
        mobile_phase_ammonium=mobile_phase_ammonium)

    gnps2_ctx = gnps2_context.build_gnps2_context(
        gnps2, spectrum, verdict, ion_form_adduct=ion_form_adduct,
        skill_isomer_call=classification.call, mgf_scan=mgf_scan, resolution=resolution,
        query_ion_form=ion_form_adduct or step0["ion_forms"].get("chosen"))

    report = {
        "input": spectrum.summary(),
        "bile_acid_verdict": {
            **verdict.to_dict(),
            "diagnostic_pair_present": pair_present,
            "pair_gate": pair_gate,
            "dust_passes": dust.passes if dust.applicable else None,
            "core_class_hits": core_hits,
        },
        "dust_region": {**dust.to_dict(), "precursor_class": precursor_class.to_dict(),
                        "outlier_actions": outlier_actions},
        "ammonium_adduct": ammonium.to_dict(),
        "gnps2": gnps2_ctx,
        "ion_form": ion_form.to_dict(),
        "core_loss_screen": step0,
        "coeluting_ms2": coelution,
        "core_class_screen": {
            "hits": core_hits,
            "results": {name: r.to_dict() for name, r in core_results.items()},
        },
        "isomer_queries": {
            "hits": isomer_hits,
            "results": {name: r.to_dict() for name, r in isomer_results.items()},
        },
        "classification": classification.to_dict(),
        "unresolved": _unresolved(spectrum, core_hits, classification, ion_form,
                                  verdict=verdict, dust=dust, ammonium=ammonium,
                                  outlier_actions=outlier_actions, gnps2_ctx=gnps2_ctx,
                                  pair_gate=pair_gate, core_results=core_results),
    }
    return report


def _pair_gate(core_hits, core_results) -> str | None:
    """'published' when some core hit meets the published 5 % floor on every ion (or is a query the
    adaptation does not touch), 'relaxed' when every hit needs the adapted 1 % floor
    ([Adaptation-2026-10-18]), None when no core query passed."""
    if not core_hits:
        return None
    for name in core_hits:
        if name not in query_catalog.PAIR_FLOOR_ADAPTED:
            return "published"
        pcts = [c["matched_intensity_percent"] for c in core_results[name].to_dict()["conditions"]
                if c["kind"] != "MS2PREC" and c["matched_mz"]]
        if pcts and min(pcts) >= query_catalog.PUBLISHED_PAIR_FLOOR_PCT:
            return "published"
    return "relaxed"


def _min_pair_pct(core_hits, core_results) -> float | None:
    """Weakest pair-ion intensity (% of base) of the strongest core hit, or None."""
    best = None
    for name in core_hits or []:
        result = (core_results or {}).get(name)
        if result is None:
            continue
        pcts = [c["matched_intensity_percent"] for c in result.to_dict()["conditions"]
                if c["kind"] != "MS2PREC" and c["matched_mz"] and c["matched_intensity_percent"] is not None]
        if pcts and (best is None or min(pcts) > best):
            best = min(pcts)
    return best


def _unresolved(spectrum, core_hits, classification, ion_form, verdict=None, dust=None,
                ammonium=None, outlier_actions=None, gnps2_ctx=None, pair_gate=None,
                core_results=None) -> list[str]:
    """Everything this deterministic pass could NOT establish, stated plainly."""
    notes: list[str] = []
    label = verdict.label if verdict is not None else None

    if not core_hits:
        if label == verdict_mod.BILE_ACID_LIKE_DUST_ONLY:
            notes.append(
                "No core-class screening query matched. The bile-acid-like call rests on the dust region "
                "alone (tentative at most); the bile-alcohol and non-bile-acid-steroid checks in "
                "diagnostic_core_ions.md §3 must be done before it is reported."
            )
        elif label == verdict_mod.BILE_ACID_LIKE_STEP0:
            notes.append(
                "No core-class screening query matched. The bile-acid-like call rests on the Step 0 screen "
                "(core neutral loss or cargo anion) and is tentative at most; check the hydroxyl count "
                "against Step 2 and name a cargo only with >= 2 independent ions."
            )
        elif label == verdict_mod.NOT_CONSISTENT:
            notes.append(
                "No core-class screening query matched and the dust region does not support a bile acid. "
                + (verdict.message or verdict_mod.NOT_CONSISTENT_MESSAGE)
            )
        else:
            notes.append(
                "No core-class screening query matched -- this spectrum shows no recognized bile-acid core "
                "ion pair. Do not annotate it as a bile acid on the strength of the isomer queries alone."
            )
    elif len(core_hits) > 1:
        notes.append(
            "More than one core class matched (" + ", ".join(core_hits) +
            "); the core carbon count / hydroxylation count is ambiguous."
        )

    if not classification.matched:
        weakest = _min_pair_pct(core_hits, core_results)
        if core_hits and (pair_gate == "relaxed"
                          or (weakest is not None and weakest < query_catalog.PUBLISHED_PAIR_FLOOR_PCT)):
            notes.append(
                "No classification-tree path was satisfied, so no MassQL isomer bin is assigned: the pair "
                + (f"(weakest ion {weakest:.2g} % of base) " if weakest is not None else "")
                + "sits below the tree's own floors (stage1 queries need >= 2 %, Dihydroxy_stage2 >= 5 %). "
                "This does not end the position step: continue with the fingerprint / dust-ratio fallback "
                "(SKILL.md Step 5, fragment_pattern_fingerprints.md, hydroxylation_position_rules.md §A), "
                "graded on its own evidence (never above tentative), then Steps 6-10."
            )
        else:
            notes.append("No classification-tree path was satisfied; no isomer bin can be assigned."
                         + (" Still try the fingerprint / dust-ratio fallback for the position (SKILL.md "
                            "Step 5), never above tentative."
                            if label in (verdict_mod.BILE_ACID, verdict_mod.BILE_ACID_LIKE_DUST_ONLY,
                                         verdict_mod.BILE_ACID_LIKE_STEP0) else ""))
    else:
        for match in classification.matched:
            if not match.is_leaf:
                notes.append(
                    f"{match.category}: narrowed only to '{match.terminal}'. "
                    "Further discrimination would need "
                    + ", ".join(match.unresolved_children) + ", none of which matched."
                )
            if "|" in match.terminal:
                notes.append(
                    f"'{match.terminal}' is an ambiguity bin covering "
                    + " and ".join(match.terminal.split("|"))
                    + " -- these are not distinguished by the rules that matched."
                )

    if classification.chimeric:
        notes.append(
            "Paths in more than one hydroxylation category were satisfied ("
            + ", ".join(m.category for m in classification.matched)
            + "), which usually indicates a chimeric or co-isolated spectrum."
        )

    if not ion_form.available:
        notes.append("Ion form (adduct/charge): " + (ion_form.reason or "not determined") + ".")
    elif ion_form.best is None:
        notes.append("Ion form (adduct/charge): " + (ion_form.reason or "not resolvable from MS1") + ".")
    elif ion_form.inferred_charge is None:
        notes.append("Charge could not be read from the isotope envelope.")

    if spectrum.precursor_mz is None:
        notes.append(
            "No precursor m/z: every stage2 query (which needs MS2PREC) automatically fails, "
            "so the classification cannot progress past stage1."
        )

    if spectrum.collision_energy is None:
        notes.append(
            "Collision energy unknown -- the dust-region intensity ratios are "
            "collision-energy dependent, so ratio-based isomer calls carry extra uncertainty."
        )
    else:
        try:
            energy = float(spectrum.collision_energy)
        except (TypeError, ValueError):
            energy = None
        if energy is not None and energy < LOW_COLLISION_ENERGY:
            notes.append(
                f"Collision energy {energy:g} is below the NCE ~44-45 at which the dust rules were "
                "characterised. The dust region was still evaluated: expect fewer and weaker dust ions "
                "and some ratio shift; report what is there with this caveat. Lower energy alone does "
                "not lower a tier (stereochemistry_and_caveats.md §4)."
            )

    if verdict is not None and core_hits and pair_gate == "relaxed":
        notes.append("The diagnostic pair passed only under the adapted 1 % floor; the published floor is "
                     "5 % ([Adaptation-2026-10-18]). Relaxed-gate pass: the core (bile-acid) call and the "
                     "overall tier are tentative at most, and the published FDR/FNR do not apply to them. "
                     "This does not stop the analysis: hydroxyl count, cargo, carbon number, position "
                     "(tree or fallback) and the Section 10 final structures continue as after a "
                     "published-floor pass, each graded on its own evidence.")
    if verdict is not None and label == verdict_mod.UNRESOLVED:
        notes.append("Bile-acid consistency verdict: unresolved -- " + verdict.reason
                     + (". " + verdict.message if verdict.message else "."))
    if core_hits and dust is not None and dust.applicable and not dust.passes:
        notes.append(
            f"Diagnostic pair present but the dust region did not pass ({dust.ring_count} ring-derived ion(s) "
            f"in m/z {dust.params.mz_min:g}-{dust.params.mz_max:g}, {dust.params.min_ions} required): still a "
            "bile acid by the pair, but every dust-ratio rule (157/159/161 cluster, 201/211, D-ring markers) "
            "cannot fire, so position-level calls are unresolved."
        )
    for action in outlier_actions or []:
        notes.append(f"Mass-defect outlier at m/z {action['mz']}: {action['action'].replace('_', ' ')} -- "
                     f"{action['why']}.")
    if dust is not None and dust.nitrogen_sulfur_ions:
        notes.append(
            "Even-mass / nitrogen-or-sulfur-bearing ion(s) in the dust window ("
            + ", ".join(str(i["mz"]) for i in dust.nitrogen_sulfur_ions[:6])
            + ") were set aside as cargo-like and not counted; identify them in Step 3 (conjugate_fragments.md)."
        )
    if ammonium is not None:
        if ammonium.state == "absent" and ammonium.informative:
            notes.append("Ammonium adduct: " + ammonium.inference
                         + "".join(f" [{c}]" for c in ammonium.caveats))
        elif ammonium.state == "absent":
            notes.append("Ammonium adduct: " + ammonium.inference)
        elif ammonium.state in ("ambiguous", "not_assessable"):
            notes.append("Ammonium adduct: " + (ammonium.inference or ammonium.state))
    if gnps2_ctx and gnps2_ctx.get("supplied"):
        resolution = gnps2_ctx["feature_resolution"]
        if resolution["status"] != "matched":
            notes.append("GNPS2 inputs were supplied but not tied to this spectrum: " + resolution["detail"] + ".")
        for hit in (gnps2_ctx.get("library") or {}).get("hits", [])[:1]:
            if hit["reconciliation"].startswith("conflict"):
                notes.append(f"Library match '{hit['name']}' (cosine {hit['cosine']}) conflicts with the "
                             f"skill's own evidence: {hit['reconciliation_meaning']}.")

    return notes


# --------------------------------------------------------------------------
# Rendering
# --------------------------------------------------------------------------

def _render_verdict_sections(report: dict) -> list[str]:
    """Bile-acid consistency verdict, dust region, ammonium adduct and GNPS2 context."""
    lines: list[str] = []
    verdict = report["bile_acid_verdict"]
    lines.append("\n## Bile-acid consistency\n")
    scope = (" (core call and overall tier only; Steps 2-10 continue, graded on their own evidence)"
             if verdict.get("cap_scope") == "core_call" else "")
    lines.append(f"- Verdict: **{verdict['label']}**  |  core-call confidence ceiling: "
                 f"**{verdict['max_tier']}**{scope}")
    if verdict.get("pair_gate"):
        lines.append(f"- Pair gate: **{verdict['pair_gate']}**")
    lines.append(f"- Diagnostic pair present: {verdict['diagnostic_pair_present']}  |  "
                 f"dust passes: {verdict['dust_passes']}")
    lines.append(f"- Reason: {verdict['reason']}")
    if verdict.get("message"):
        lines.append(f"- **{verdict['message']}**")
    for check in verdict.get("required_checks") or []:
        lines.append(f"- Required before reporting the core call: {check}")

    dust = report["dust_region"]
    lines.append("\n## Dust region\n")
    if not dust["applicable"]:
        lines.append(f"Not assessed — {dust['reason']}")
    else:
        lo, hi = dust["window_mz"]
        lines.append(f"- Window m/z {lo:g}-{hi:g}; {dust['n_peaks_in_window']} peak(s), "
                     f"{dust['n_below_intensity_floor']} below the {dust['min_relative_intensity']:.0%} floor")
        lines.append(f"- Ring-derived (odd-mass, C/H/O) ions: **{dust['ring_ion_count']}** "
                     f"(need {dust['min_ions_required']}) → passes: **{dust['passes']}**")
        if dust["ring_ions"]:
            lines.append("  - " + ", ".join(f"{i['mz']} ({i['formula']})" for i in dust["ring_ions"]))
        if dust["isotope_peaks"]:
            lines.append("- Set aside as 13C isotope peaks of a stronger ion (not fragments): "
                         + ", ".join(f"{i['mz']} (of {i['parent_mz']})" for i in dust["isotope_peaks"]))
        if dust["nitrogen_sulfur_ions"]:
            lines.append("- Set aside as nitrogen/sulfur-bearing (cargo-like): "
                         + ", ".join(f"{i['mz']} ({i['formula']})" for i in dust["nitrogen_sulfur_ions"]))
        if dust["oxygen_rich_ions"]:
            lines.append("- Oxygen-rich, not ring-derived: "
                         + ", ".join(f"{i['mz']} ({i['formula']})" for i in dust["oxygen_rich_ions"]))
        if dust.get("reason"):
            lines.append(f"- Note: {dust['reason']}")
    precursor = dust["precursor_class"]
    lines.append(f"- Precursor class: **{precursor['status']}**"
                 + (" (adduct assumed — several hypotheses tried)" if precursor["adduct_was_assumed"] else "")
                 + (f" (adduct from {precursor['adduct_source']})" if precursor["adduct_source"] else "")
                 + (f" — {precursor['reason']}" if precursor["reason"] else ""))
    for match in precursor["matches"][:4]:
        lines.append(f"  - {match['adduct']}: {match['core']}" + (f" + {match['cargo']}" if match["cargo"] else "")
                     + f" (Δ {match['error_da']} Da)"
                     + (f"; same composition as free {match['free_acid_reading']}"
                        if match.get("isobaric_with_free_acid") else "")
                     + ("; core agrees with the hint" if match.get("core_agrees_with_hint") else ""))
    if len(precursor["matches"]) > 4:
        lines.append(f"  - … {len(precursor['matches']) - 4} more in prepass.json")
    if precursor.get("core_hint"):
        lines.append("- Core hint: " + "; ".join(
            f"C{h.get('carbons') or '?'}, {h.get('hydroxyls') if h.get('hydroxyls') is not None else '?'} OH "
            f"({h.get('source', '')})" for h in precursor["core_hint"]))
    if precursor.get("residual_candidates"):
        lines.append("- Residual = precursor − core, a cargo **not in** `references/bile_acid_deltas.tsv` "
                     "(reason about it in Step 3; the table names cargos, it does not bound them):")
        for cand in precursor["residual_candidates"][:6]:
            formulas = ", ".join(f"{f['formula']} ({f['ppm']:+.1f} ppm)" for f in cand["formulas"][:3])
            nearest = ", ".join(f"{n['cargo']} ({n['diff_da']:+.4f})" for n in cand["nearest_listed"])
            extra = ""
            if cand.get("listed_pairs"):
                extra += "; two listed cargos: " + ", ".join(cand["listed_pairs"])
            if cand.get("other_tables"):
                extra += "; other tables: " + "; ".join(cand["other_tables"][:3])
            lines.append(f"  - {cand['adduct']}: {cand['core']} + {cand['residual_da']} Da → {formulas}; "
                         f"nearest listed: {nearest}{extra}")
    for action in dust["outlier_actions"]:
        lines.append(f"- Outlier m/z {action['mz']}: **{action['action'].replace('_', ' ')}** — {action['why']}")

    ammonium = report["ammonium_adduct"]
    lines.append("\n## Ammonium adduct among co-eluting ions\n")
    lines.append(f"- State: **{ammonium['state']}**"
                 + ("" if ammonium["informative"] is None else f"  |  informative: {ammonium['informative']}")
                 + f"  |  mobile-phase ammonium: {ammonium['mobile_phase_ammonium']}")
    if ammonium["inference"]:
        lines.append(f"- {ammonium['inference']}")
    if ammonium.get("free_acid_candidates", "not_affected") != "not_affected":
        lines.append(f"- Candidates with a free acidic group (free -COOH etc.): "
                     f"**{ammonium['free_acid_candidates']}** (dust_region_rules.md §5a)")
    for item in ammonium["evidence"]:
        lines.append(f"  - {item['source']}: {item['detail']}")
    for label, text in ammonium["searched"].items():
        lines.append(f"- Searched ({label}): {text}")
    if ammonium["area_ratio"]:
        lines.append(f"- Area ratio: {ammonium['area_ratio']['ratio']} "
                     f"({ammonium['area_ratio']['definition']}; {ammonium['area_ratio']['samples_with_both']} "
                     "sample(s) with both)")
    for caveat in ammonium["caveats"]:
        lines.append(f"- Caveat: {caveat}")

    gnps2 = report["gnps2"]
    if gnps2.get("supplied"):
        lines.append("\n## GNPS2 context (hypotheses and context, not annotation)\n")
        resolution = gnps2["feature_resolution"]
        lines.append(f"- Feature resolution: **{resolution['status']}**"
                     + (f" — feature {resolution['feature_id']} via {resolution['method']}"
                        if resolution["status"] == "matched" else "")
                     + f" ({resolution['detail']})")
        quant = gnps2.get("quant")
        if quant and quant["available"]:
            feature = quant["feature"]
            lines.append(f"- Quant: feature {feature['row_id']}, m/z {feature['mz']:.4f}, RT {feature['rt_min']:.3f} min, "
                         f"best ion {feature['best_ion'] or '—'}; detected in {quant['samples_detected']}/"
                         f"{quant['samples_total']} samples; {quant['n_coeluting_features']} co-eluting feature(s)")
        elif quant:
            lines.append(f"- Quant: {quant['reason']}")
        network = gnps2.get("network")
        if network and network["available"]:
            lines.append(f"- Network: component {network['node']['component']} "
                         f"({network['component_size']} nodes), {network['n_neighbours']} neighbour(s)")
            for neighbour in network["neighbours"][:5]:
                delta = "—" if neighbour["delta"] is None else f"{neighbour['delta']:+.4f}"
                lines.append(f"  - node {neighbour['node_id']}: cosine {neighbour['cosine']}, "
                             f"Δ (query − node, from node m/z) {delta}, library name {neighbour['library_name'] or '—'}")
        elif network:
            lines.append(f"- Network: {network['reason']}")
        library = gnps2.get("library")
        if library:
            lines.append(f"- Library matches (skill verdict: {library['skill_verdict']}). {library['policy']}")
            if not library["hits"]:
                lines.append(f"  - {library['reason']}")
            for hit in library["hits"][:5]:
                lines.append(f"  - **{hit['name']}** — cosine {hit['cosine']}, {hit['matched_peaks']} shared peaks, "
                             f"adduct {hit['adduct'] or '—'} → **{hit['reconciliation']}**: "
                             f"{hit['reconciliation_meaning']}")
        if network and network["available"]:
            lines.append("")
            lines += network_analogs.markdown_lines(network["analogs"])
    return lines


def _esc(text: str) -> str:
    """Escape pipes — many query names are pipe-joined ambiguity bins, which
    would otherwise split a Markdown table cell."""
    return str(text).replace("|", "\\|")


def render_markdown(report: dict) -> str:
    lines: list[str] = []
    info = report["input"]

    lines.append("# Deterministic bile-acid MassQL pre-pass\n")
    lines.append("## Input\n")
    lines.append(f"- Source: `{info['source']}`")
    lines.append(f"- Scan: {info['scan']}  |  MS level: {info['ms_level']}  |  peaks: {info['n_peaks']}")
    lines.append(f"- Precursor m/z: {info['precursor_mz']}")
    rt = info["rt_minutes"]
    lines.append(f"- Retention time: {rt} min" if rt is not None else "- Retention time: not available")
    lines.append(f"- Polarity: {info['polarity'] or 'not stated'}  |  "
                 f"collision energy: {info['collision_energy'] if info['collision_energy'] is not None else 'not stated'}")

    lines.extend(_render_verdict_sections(report))

    ion = report["ion_form"]
    lines.append("\n## Ion form\n")
    if not ion["available"]:
        lines.append(f"Not determined — {ion['reason']}")
    else:
        lines.append(f"- MS1 scan used: {ion['ms1_scan']} (Δt {ion['rt_delta_seconds']} s)")
        lines.append(f"- Charge: {ion['inferred_charge'] or 'undetermined'} ({ion['charge_source']})")
        lines.append(f"- Confidence: **{ion['confidence']}**")
        if ion["best"]:
            best = ion["best"]
            lines.append(f"- Assignment: **{best['adduct']}** → neutral monoisotopic mass "
                         f"**{best['neutral_mass']}**")
            if best["corroborating_ions"]:
                lines.append("- Corroborating ions in the same MS1 scan:")
                for hit in best["corroborating_ions"]:
                    lines.append(f"  - {hit['adduct']} expected {hit['expected_mz']}, "
                                 f"observed {hit['observed_mz']}")
        else:
            lines.append(f"- Assignment: none — {ion.get('reason', 'not resolvable')}")
            if ion["candidates"]:
                lines.append("- Candidates considered:")
                for cand in ion["candidates"][:6]:
                    lines.append(f"  - {cand['adduct']} → M = {cand['neutral_mass']} "
                                 f"({int(cand['score'])} corroborating ion(s))")

    if "core_loss_screen" in report:
        lines.append("\n## Step 0: ion-form and core neutral-loss screen\n")
        lines.extend(f"- {line}" for line in core_loss_screen.summary_lines(report["core_loss_screen"]))

    co = report["coeluting_ms2"]
    lines.append("\n## Co-eluting MS2\n")
    if not co["available"]:
        lines.append(co.get("reason", "not available"))
    else:
        lines.append(f"Within ±{co['rt_window_seconds']} s: "
                     f"{len(co['same_precursor'])} scan(s) on the same precursor, "
                     f"{len(co['other_precursors'])} on other precursors.")
        for entry in co["same_precursor"][:10]:
            lines.append(f"- scan {entry['scan']} @ {entry['rt_seconds']} s, "
                         f"CE {entry['collision_energy']}")

    lines.append("\n## Core-class screen\n")
    core_hits = report["core_class_screen"]["hits"]
    lines.append(", ".join(core_hits) if core_hits else "No core-class query matched.")

    lines.append("\n## Classification\n")
    classification = report["classification"]
    if not classification["matched"]:
        lines.append("No tree path satisfied — no isomer bin assigned.")
    else:
        for match in classification["matched"]:
            lines.append(f"- **{match['category']}** → `{' → '.join(match['path'][1:])}`")
            lines.append(f"  - terminal bin: **{match['terminal']}** "
                         f"({'leaf' if match['is_leaf'] else 'not a leaf'})")
    if classification["call"]:
        lines.append(f"\n**Putative isomer bin: {classification['call']}**")

    lines.append("\n## Evidence — queries that passed\n")
    lines.append("| Query | Ion (target → observed) | Δppm | Intensity (% base) | Ratio test |")
    lines.append("|---|---|---|---|---|")
    for name in report["isomer_queries"]["hits"]:
        result = report["isomer_queries"]["results"][name]
        for condition in result["conditions"]:
            if condition["target_mz"] is None:
                continue
            observed = ", ".join(f"{m:.4f}" for m in condition["matched_mz"]) or "—"
            ppm = f"{condition['mass_error_ppm']:.1f}" if condition["mass_error_ppm"] is not None else "—"
            pct = (f"{condition['matched_intensity_percent']:.2f}"
                   if condition["matched_intensity_percent"] is not None else "—")
            match_info = condition["intensity_match"]
            if match_info:
                ratio = match_info["observed_ratio_to_reference"]
                ratio_text = (f"obs {ratio:.3f}× vs required {match_info['required_ratio']:g}× "
                              f"±{match_info['tolerance_percent']:g}%") if ratio is not None else "—"
            elif condition["kind"] in ("MS2PREC", "X"):
                ratio_text = "precursor bound"
            elif (condition["reason"] or "").startswith("reference ion"):
                ratio_text = f"reference ion ({condition['reason'].split('; ', 1)[-1]})"
            else:
                ratio_text = "presence only"
            lines.append(f"| {_esc(name)} | {condition['target_mz']:.4f} → {observed} | "
                         f"{ppm} | {pct} | {ratio_text} |")

    lines.append("\n## Unresolved\n")
    for note in report["unresolved"]:
        lines.append(f"- {note}")
    if not report["unresolved"]:
        lines.append("- (nothing flagged)")

    if "engine_comparison" in report:
        comparison = report["engine_comparison"]
        lines.append("\n## Engine cross-check\n")
        if comparison["agree"]:
            lines.append("Pure-Python evaluator and the `massql` engine agree on every query.")
        else:
            lines.append("**Disagreement between engines — treat these calls as unverified:**")
            for item in comparison["disagreements"]:
                lines.append(f"- scan {item['scan']}: pure-only {item['pure_only']}, "
                             f"massql-only {item['massql_only']}")

    return "\n".join(lines) + "\n"


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Deterministic bile-acid MassQL annotation for a single spectrum.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--context", help="context_<scan>.json written by extract_context.py (preferred: "
                                          "the mzML is not read again)")
    source.add_argument("--mzml", help="mzML file (requires --scan; enables MS1 ion-form assignment)")
    source.add_argument("--mgf", help="MGF file (requires --scan)")
    source.add_argument("--peaks", help="TSV/CSV/whitespace peak list, or a literal peak list string")

    parser.add_argument("--scan", type=int, help="scan number within --mzml/--mgf")
    parser.add_argument("--precursor", type=float, help="precursor m/z (peak-list input only)")
    parser.add_argument("--polarity", choices=["positive", "negative"],
                        help="ion mode (peak-list input only)")
    parser.add_argument("--engine", choices=["pure", "massql", "both"], default="pure",
                        help="pure: transparent evaluator (default). "
                             "both: also run massql and report disagreements.")
    gnps = parser.add_argument_group(
        "GNPS2 context (optional; context only -- library matches are hypotheses, never the annotation)")
    gnps.add_argument("--quant", help="MZmine/IIMN feature (quant) table CSV with 'Peak area' columns")
    gnps.add_argument("--library-hits", help="GNPS2 library-match TSV/CSV")
    gnps.add_argument("--graphml", help="GNPS2 molecular-network graphml (may be large; streamed)")
    gnps.add_argument("--feature-id", type=int,
                      help="GNPS2 feature/row ID of this spectrum, if known (otherwise matched on "
                           "precursor m/z + RT)")
    parser.add_argument("--mobile-phase-ammonium", choices=["yes", "no", "unknown"], default="unknown",
                        help="does the mobile phase supply ammonium? yes = confirmed; unknown (default) = "
                             "not stated, assumed present (most acetonitrile buffers carry some) and "
                             "reported as assumed; no = known to lack ammonium, so a missing adduct "
                             "means nothing")
    parser.add_argument("--dust-min-ions", type=int, default=dust_region.DustParams.min_ions,
                        help="ring-derived ions required in the dust window (default: %(default)s)")
    parser.add_argument("--dust-min-intensity", type=float, default=dust_region.DustParams.min_relative_intensity,
                        help="dust-ion intensity floor as a fraction of the base peak (default: %(default)s)")
    parser.add_argument("--rt-window", type=float, default=10.0,
                        help="retention-time window in seconds for co-eluting MS2 (default: 10)")
    parser.add_argument("--json-out", "--json", dest="json_out", help="write the full JSON report here")
    parser.add_argument("--md-out", dest="md_out", help="write the Markdown report here (with --json-out, "
                                                        "one run gives both)")
    parser.add_argument("--markdown", action="store_true",
                        help="print the Markdown report instead of JSON")
    return parser


def _load_gnps2_inputs(args, spectrum) -> "gnps2_context.GNPS2Inputs":
    """Load whichever optional GNPS2 files were given. The graphml can be large, so when the
    feature is already known only the edges touching it are kept."""
    inputs = gnps2_context.GNPS2Inputs(feature_id=args.feature_id)
    if args.quant:
        inputs.quant = gnps2_io.load_quant_table(args.quant)
    if args.library_hits:
        inputs.library_hits = gnps2_io.load_library_hits(args.library_hits)
    if args.graphml:
        focus = None
        early = gnps2_io.resolve_feature(
            spectrum.precursor_mz, spectrum.rt_seconds, quant=inputs.quant,
            feature_id=args.feature_id, mgf_scan=args.scan if args.mgf else None)
        if early.status == "matched":
            focus = [early.feature_id]
        inputs.network = gnps2_io.load_graphml(args.graphml, focus_ids=focus)
    return inputs


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)

    ms1_spectra = None
    ms2_spectra = None

    if args.context:
        import context_cache

        cache = context_cache.ContextCache(args.context)
        if args.scan is not None and args.scan != cache.meta["scan"]:
            print(f"--scan {args.scan} does not match the cache (scan {cache.meta['scan']})", file=sys.stderr)
            return 2
        if args.rt_window != cache.meta["rt_window_seconds"]:
            print(f"--rt-window {args.rt_window} differs from the cache's {cache.meta['rt_window_seconds']} s; "
                  "re-run extract_context.py with that window", file=sys.stderr)
            return 2
        spectrum, ms1_spectra, ms2_spectra = cache.target, cache.ms1_spectra, cache.ms2_spectra
        cache_input = cache.meta.get("input", "mzml")

    elif args.mzml:
        if args.scan is None:
            print("--scan is required with --mzml", file=sys.stderr)
            return 2
        # Indexed access: only the target, the nearest MS1(s) and the MS2 scans inside the
        # co-elution window are parsed -- the same inputs the whole-file read used to yield.
        try:
            with spectrum_io.IndexedMzml(args.mzml) as reader:
                spectrum, ms1_spectra, ms2_spectra = reader.neighbourhood(args.scan, args.rt_window)
        except KeyError:
            print(f"scan {args.scan} not found in {args.mzml}", file=sys.stderr)
            return 1
        if spectrum.ms_level != 2:
            print(f"scan {args.scan} is an MS{spectrum.ms_level} scan; an MS2 scan is required",
                  file=sys.stderr)
            return 1

    elif args.mgf:
        if args.scan is None:
            print("--scan is required with --mgf", file=sys.stderr)
            return 2
        ms2_spectra = list(spectrum_io.iter_mgf(args.mgf))
        spectrum = spectrum_io.load_mgf_scan(args.mgf, args.scan)

    else:
        spectrum = spectrum_io.load_peaklist(
            args.peaks, precursor_mz=args.precursor, polarity=args.polarity
        )

    try:
        gnps2 = _load_gnps2_inputs(args, spectrum)
    except (gnps2_io.InputFormatError, OSError) as exc:
        print(f"could not read a GNPS2 input: {exc}", file=sys.stderr)
        return 2

    report = annotate(
        spectrum, ms1_spectra, ms2_spectra, rt_window_seconds=args.rt_window, gnps2=gnps2,
        mobile_phase_ammonium=args.mobile_phase_ammonium,
        mgf_scan=args.scan if args.mgf else (spectrum.scan if args.context and cache_input == "mgf" else None),
        dust_params=dust_region.DustParams(min_ions=args.dust_min_ions,
                                           min_relative_intensity=args.dust_min_intensity))

    exit_code = 0
    if args.engine in ("massql", "both"):
        import msql_backend

        queries = {
            **query_catalog.load_core_screen_queries(),
            **query_catalog.load_isomer_queries(),
        }
        scan_key = spectrum.scan if spectrum.scan is not None else 1
        pure = {scan_key: set(report["core_class_screen"]["hits"]) | set(report["isomer_queries"]["hits"])}
        comparison = msql_backend.compare_engines(queries, [spectrum], pure)
        report["engine_comparison"] = comparison
        if not comparison["agree"]:
            exit_code = 3

    if args.json_out:
        with open(args.json_out, "w", encoding="utf-8") as handle:
            json.dump(report, handle, indent=2)
    if args.md_out:
        with open(args.md_out, "w", encoding="utf-8") as handle:
            handle.write(render_markdown(report))

    if args.markdown:
        print(render_markdown(report))
    elif args.json_out or args.md_out:
        written = " and ".join(p for p in (args.json_out, args.md_out) if p)
        print(f"wrote {written} -- verdict {report['bile_acid_verdict']['label']}, "
              f"core {report['core_class_screen']['hits'] or 'none'}, "
              f"tree call {report['classification']['call'] or 'none'}"
              + (f", engines {'agree' if report['engine_comparison']['agree'] else 'DISAGREE'}"
                 if "engine_comparison" in report else ""))
    else:
        print(json.dumps(report, indent=2))

    return exit_code


if __name__ == "__main__":
    raise SystemExit(main())
