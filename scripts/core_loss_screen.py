#!/usr/bin/env python3
"""Step 0: ion-form and core neutral-loss screen (SKILL.md, "Step 0").

    python3 core_loss_screen.py --context out/context_5499.json --out-dir out/
    python3 core_loss_screen.py --mgf specs.mgf --scan 12
    python3 core_loss_screen.py --peaks spectrum.tsv --precursor 488.2858 --polarity positive

annotate_spectrum.py runs the same screen inside the pre-pass (prepass.json "core_loss_screen"),
so on the fast path there is nothing extra to run; this CLI is for peak lists and re-checks.

The pair, dust and tree rules assume a protonated ion. Many real bile-acid spectra are
sodiated, potassiated, dimers, negative mode or barely fragmented, and then the diagnostic pair
is simply absent. This screen looks for bile-acid evidence that does not depend on the ion form:

  A. Ion forms. The neutral mass under every form in ms1_context (plus [M+H-2H2O]+), kept when
     it fits a free bile acid or a listed conjugate (dust_region.CARGO_DELTAS, the cargo rows of
     references/bile_acid_deltas.tsv) within 8 ppm, with companion ions (Na+ / K+
     in the MS2, the NH3 loss for [M+NH4]+, the monomer ion for a dimer) and MS1 corroboration.
     A dimer counts only when its monomer ion is seen. One form is chosen only when it is the
     single form that fits, or the fitting forms are separated by companions / MS1; otherwise
     the ranked list stands and the [M+H]+ / [M-H]- fallback is marked as such.
  B. Core neutral-loss ladder. A fragment at precursor - L, where L is a dehydrated bile-acid
     core C(c)H(40+2(c-24))O(2+n) - H2O for n = 1-5 OH and c = 23-28, at >= 2 % of base within
     0.01 Da. The fragment is the cargo-retaining residual ion; it gets an unrestricted CHNOS
     (+Na/K) formula under each charge carrier. Adduct-agnostic: the loss is neutral.
  C. Negative mode: the cargo anions taurine 124.0074 and glycine 74.0248 (>= 2 %, 0.01 Da).
  D. Small losses (precursor minus a peak, <= 100 Da) named from the [NashDunn2024] table,
     every row within 5 ppm of the precursor m/z listed, isobaric rows together.

Benchmark support for B: [Benchmark201] (18/27 sodiated and negative-mode monomers showed the
loss, all with the right OH count; negative-mode dimers and [M+K]+ 0/10). Derived on that set,
not validated on a hold-out set, and D has not been benchmarked: every call resting on this
screen is capped at `tentative`.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from typing import Optional

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import dust_region
import formula_table
import ms1_context
import spectrum_io
from dust_region import MASS

FORM_PPM = 8.0              # neutral mass vs bile-acid / conjugate formula
PEAK_TOL_DA = 0.01          # ladder rungs, companions, cargo anions
HIT_FLOOR_PCT = 2.0         # % of base peak for a ladder rung, companion or anion
MASS_DIFF_PPM = 5.0         # [NashDunn2024] match, ppm of the precursor m/z
MAX_SMALL_LOSS = 100.0
TIER_CAP = "tentative"

_H2O = 2 * MASS["H"] + MASS["O"]
NA_ION = MASS["Na"] - dust_region.ELECTRON
K_ION = MASS["K"] - dust_region.ELECTRON
NH3 = MASS["N"] + 3 * MASS["H"]
CARGO_ANIONS = {"taurine": 124.0074, "glycine": 74.0248}
RESIDUAL_BOUNDS = {"C": 30, "H": 70, "N": 3, "O": 10, "S": 2, "Na": 1, "K": 1}
MONOMER_OF = {"[2M+H]+": "[M+H]+", "[2M+Na]+": "[M+Na]+", "[2M-H]-": "[M-H]-", "[2M-2H+Na]-": "[M-H]-"}
FALLBACK = {"positive": "[M+H]+", "negative": "[M-H]-"}
MASS_DIFF_TSV = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                             "references", "nash_dunn_2024_mass_differences.tsv")


def core_ladder() -> list:
    """(carbons, hydroxyls, L) for every dehydrated core C23-C28 x 1-5 OH."""
    out = []
    for c in range(23, 29):
        for n in range(1, 6):
            acid = 12.0 * c + MASS["H"] * (40 + 2 * (c - 24)) + MASS["O"] * (2 + n)
            out.append((c, n, acid - _H2O))
    return out


def _peak(spectrum, mz: float, tol: float = PEAK_TOL_DA, floor_pct: float = HIT_FLOOR_PCT):
    if spectrum is None or spectrum.mz.size == 0:
        return None
    base = float(spectrum.intensity.max())
    mask = np.abs(spectrum.mz - mz) <= tol
    if not mask.any():
        return None
    idx = np.flatnonzero(mask)[int(np.argmax(spectrum.intensity[mask]))]
    rel = 100.0 * float(spectrum.intensity[idx]) / base
    if rel < floor_pct:
        return None
    return {"expected_mz": round(mz, 5), "observed_mz": round(float(spectrum.mz[idx]), 5),
            "rel_int_pct": round(rel, 2)}


def _polarity(spectrum, polarity: Optional[str]) -> str:
    return polarity or spectrum.polarity or "positive"


# ---------------------------------------------------------------------------- A. ion forms

def _bile_acid_fits(neutral: float) -> list:
    fits = []
    for core, free_mass in dust_region.free_bile_acid_ladder():
        for cargo, delta in [(None, 0.0), *dust_region.CARGO_DELTAS.items()]:
            target = free_mass + delta
            ppm = (neutral - target) / target * 1e6
            if abs(ppm) <= FORM_PPM:
                fits.append({"core": core, "cargo": cargo, "ppm": round(ppm, 2)})
    return sorted(fits, key=lambda f: abs(f["ppm"]))


def _companions(spectrum, ms1, name: str, spec: dict, neutral: float) -> list:
    out = []
    atoms = spec["atoms"]
    if atoms.get("Na", 0) > 0 and name.endswith("+"):
        hit = _peak(spectrum, NA_ION)
        if hit:
            out.append({"ion": "Na+", **hit})
    if atoms.get("K", 0) > 0:
        hit = _peak(spectrum, K_ION)
        if hit:
            out.append({"ion": "K+", **hit})
    if name == "[M+NH4]+":
        hit = _peak(spectrum, spectrum.precursor_mz - NH3)
        if hit:
            out.append({"ion": "[M+NH4-NH3]+", **hit})
    if spec.get("n", 1) == 2:
        mono = MONOMER_OF[name]
        mono_mz = ms1_context.ion_mz(neutral, ms1_context.all_ion_forms()[mono])
        for source, spectrum_ in (("MS2", spectrum), ("MS1", ms1)):
            hit = _peak(spectrum_, mono_mz, floor_pct=0.5 if source == "MS1" else HIT_FLOOR_PCT)
            if hit:
                out.append({"ion": f"monomer {mono} ({source})", **hit})
    return out


def rank_ion_forms(spectrum, ms1=None, polarity: Optional[str] = None) -> dict:
    """Step 0 A: every plausible ion form, ranked; `basis` is the form later steps should use."""
    pol = _polarity(spectrum, polarity)
    forms = (ms1_context.NEGATIVE_ADDUCTS if pol == "negative"
             else {**ms1_context.POSITIVE_ADDUCTS, **ms1_context.EXTRA_POSITIVE_FORMS})
    prec = spectrum.precursor_mz
    if prec is None:
        return {"available": False, "reason": "no precursor m/z", "forms": [], "chosen": None,
                "basis": FALLBACK[pol], "basis_is_fallback": True, "tier_cap": TIER_CAP}
    ms1_scores = ({c.adduct: c.score for c in ms1_context.candidate_adducts(ms1, prec, None, pol)}
                  if ms1 is not None else {})
    order = list(forms)
    rows = []
    for name, spec in forms.items():
        neutral = ms1_context.neutral_mass(prec, spec)
        if neutral <= 0:
            continue
        fits = _bile_acid_fits(neutral)
        companions = _companions(spectrum, ms1, name, spec, neutral)
        monomer_seen = any(c["ion"].startswith("monomer") for c in companions)
        supported = bool(fits) and (spec.get("n", 1) == 1 or monomer_seen)
        rows.append({"form": name, "neutral_mass": round(neutral, 5), "fits": fits[:3],
                     "n_fits": len(fits), "companions": companions,
                     "ms1_score": ms1_scores.get(name), "supported": supported})
    rows.sort(key=lambda r: (not r["supported"], -len(r["companions"]), -(r["ms1_score"] or 0),
                             order.index(r["form"])))

    supported = [r for r in rows if r["supported"]]
    chosen, reason = None, None
    if len(supported) == 1:
        chosen = supported[0]["form"]
        reason = f"{chosen} is the only form whose neutral mass fits a bile acid or conjugate"
    elif len(supported) > 1:
        key = lambda r: (len(r["companions"]), r["ms1_score"] or 0)
        if key(supported[0]) > key(supported[1]):
            chosen = supported[0]["form"]
            reason = (f"{chosen} fits and has the most companion / MS1 support among "
                      + ", ".join(r["form"] for r in supported))
        else:
            reason = ("equally consistent: " + ", ".join(r["form"] for r in supported)
                      + "; no form is chosen")
    else:
        reason = "no form's neutral mass fits a free bile acid or known conjugate within 8 ppm"
    basis = chosen or FALLBACK[pol]
    return {"available": True, "polarity": pol, "forms": rows, "chosen": chosen, "reason": reason,
            "basis": basis, "basis_is_fallback": chosen is None, "tier_cap": TIER_CAP}


# ---------------------------------------------------------------------------- B. core loss ladder

def _carrier_readings(f: dict, sign: int) -> list:
    """Charge-carrier readings of a residual ion formula: [X+H]+, [X+NH4]+, [X+Na]+, [X+K]+, [X-H]-."""
    def label(x):
        return formula_table._label(x, "")

    out = []
    if sign < 0:
        x = {**f, "H": f["H"] + 1}
        return [{"carrier": "[X-H]-", "X": label(x)}]
    metal = next((m for m in formula_table.METALS if f.get(m)), None)
    if metal:
        x = {k: v for k, v in f.items() if k != metal}
        return [{"carrier": f"[X+{metal}]+", "X": label(x)}]
    if f["H"] >= 1:
        out.append({"carrier": "[X+H]+", "X": label({**f, "H": f["H"] - 1})})
    if f["N"] >= 1 and f["H"] >= 4:
        out.append({"carrier": "[X+NH4]+", "X": label({**f, "N": f["N"] - 1, "H": f["H"] - 4})})
    return out


def core_loss_ladder(spectrum, polarity: Optional[str] = None) -> dict:
    """Step 0 B: fragments at precursor - L(core); the strongest residual is reported first."""
    pol = _polarity(spectrum, polarity)
    sign = -1 if pol == "negative" else 1
    prec = spectrum.precursor_mz
    if prec is None or spectrum.mz.size == 0:
        return {"hit": False, "reason": "no precursor m/z or no peaks", "rungs": []}
    bounds = dict(RESIDUAL_BOUNDS)
    if sign < 0:
        bounds.update(Na=0, K=0)
    rungs = []
    for c, n, loss in core_ladder():
        residual = prec - loss
        if residual < 15.0:
            continue
        hit = _peak(spectrum, residual)
        if not hit:
            continue
        mz = hit["observed_mz"]
        formulas = formula_table.enumerate_formulas(mz, mz * formula_table.TOL_PPM / 1e6, sign, bounds)[:4]
        rungs.append({
            "carbons": c, "hydroxyls": n, "core_loss_da": round(loss, 4), **hit,
            "residual_formulas": [{"formula": formula_table._label(h["f"], "-" if sign < 0 else "+"),
                                   "ppm": round(h["ppm"], 2),
                                   "readings": _carrier_readings(h["f"], sign)} for h in formulas],
        })
    rungs.sort(key=lambda r: -r["rel_int_pct"])
    return {"hit": bool(rungs), "best": rungs[0] if rungs else None, "alternatives": rungs[1:],
            "floor_pct": HIT_FLOOR_PCT, "tolerance_da": PEAK_TOL_DA, "tier_cap": TIER_CAP}


# ---------------------------------------------------------------------------- C / D

def cargo_anions(spectrum, polarity: Optional[str] = None) -> dict:
    if _polarity(spectrum, polarity) != "negative":
        return {"applicable": False, "hit": False, "found": []}
    found = [{"cargo": name, **hit} for name, mz in CARGO_ANIONS.items()
             if (hit := _peak(spectrum, mz))]
    return {"applicable": True, "hit": bool(found), "found": found, "tier_cap": TIER_CAP}


def _load_mass_diff_rows(path: str = MASS_DIFF_TSV) -> Optional[list]:
    if not os.path.exists(path):
        return None
    with open(path, newline="", encoding="utf-8") as handle:
        rows = [r for r in csv.DictReader(handle, delimiter="\t") if r["keep"] == "1" and r["delta_theo"]]
    skip = {"ms1_isotope", "ms1_adduct"}
    return [r for r in rows if not set(r["bile_acid_use"].split(";")) <= skip]


def small_losses(spectrum, rows: Optional[list] = None) -> dict:
    """Step 0 D: name precursor-minus-peak differences <= 100 Da from [NashDunn2024]."""
    rows = _load_mass_diff_rows() if rows is None else rows
    if rows is None:
        return {"available": False, "reason": f"{os.path.basename(MASS_DIFF_TSV)} not found", "losses": []}
    prec = spectrum.precursor_mz
    if prec is None or spectrum.mz.size == 0:
        return {"available": False, "reason": "no precursor m/z or no peaks", "losses": []}
    base = float(spectrum.intensity.max())
    tol = prec * MASS_DIFF_PPM / 1e6
    out = []
    for mz, inten in zip(spectrum.mz, spectrum.intensity):
        rel = 100.0 * float(inten) / base
        delta = prec - float(mz)
        if rel < HIT_FLOOR_PCT or not (0.5 < delta <= MAX_SMALL_LOSS):
            continue
        names = [{"delta_theo": float(r["delta_theo"]), "annotation": r["annotation"].replace("H20", "H2O"),
                  "class": r["annotation_class"], "use": r["bile_acid_use"]}
                 for r in rows if abs(float(r["delta_theo"]) - delta) <= tol]
        if names:
            out.append({"mz": round(float(mz), 5), "rel_int_pct": round(rel, 2),
                        "delta": round(delta, 4), "candidates": names})
    return {"available": True, "tolerance_ppm": MASS_DIFF_PPM, "losses": out, "tier_cap": TIER_CAP,
            "source": "[NashDunn2024] MS1 feature differences, read as MS2 losses (extrapolation)"}


# ---------------------------------------------------------------------------- whole screen

def screen(spectrum, ms1=None, polarity: Optional[str] = None) -> dict:
    pol = _polarity(spectrum, polarity)
    forms = rank_ion_forms(spectrum, ms1, pol)
    ladder = core_loss_ladder(spectrum, pol)
    anions = cargo_anions(spectrum, pol)
    losses = small_losses(spectrum)
    return {"polarity": pol, "ion_forms": forms, "core_loss": ladder, "cargo_anions": anions,
            "small_losses": losses, "bile_acid_evidence": bool(ladder["hit"] or anions["hit"]),
            "tier_cap": TIER_CAP}


def summary_lines(result: dict) -> list:
    forms = result["ion_forms"]
    lines = []
    if forms.get("available"):
        ranked = ", ".join(f"{r['form']}{'*' if r['supported'] else ''}" for r in forms["forms"][:5])
        lines.append(f"A. ion forms (* fits a bile acid): {ranked}")
        lines.append(f"   basis {forms['basis']}" + (" (fallback)" if forms["basis_is_fallback"] else "")
                     + f": {forms['reason']}")
    best = result["core_loss"].get("best")
    if best:
        top = best["residual_formulas"][0] if best["residual_formulas"] else None
        reading = (f"{top['formula']} ({', '.join(r['carrier'] + ' X=' + r['X'] for r in top['readings'])})"
                   if top else "no formula")
        lines.append(f"B. core loss C{best['carbons']} {best['hydroxyls']} OH (-{best['core_loss_da']}): "
                     f"residual {best['observed_mz']} at {best['rel_int_pct']} % -> {reading}; "
                     f"{len(result['core_loss']['alternatives'])} other rung(s)")
    else:
        lines.append("B. core loss: no rung >= 2 % of base")
    anions = result["cargo_anions"]
    if anions["applicable"]:
        lines.append("C. cargo anions: " + (", ".join(f"{a['cargo']} {a['observed_mz']}" for a in anions["found"])
                                            or "none"))
    losses = result["small_losses"]
    if losses["available"]:
        named = [f"-{l['delta']} ({' / '.join(c['annotation'] for c in l['candidates'])})"
                 for l in losses["losses"][:6]]
        lines.append("D. small losses: " + ("; ".join(named) or "none named"))
    lines.append(f"every call from this screen is capped at `{result['tier_cap']}`")
    return lines


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    src = parser.add_mutually_exclusive_group(required=True)
    src.add_argument("--context", help="context_<scan>.json from extract_context.py")
    src.add_argument("--mgf")
    src.add_argument("--peaks", help="two-column m/z + intensity list (file or inline)")
    parser.add_argument("--scan", type=int, help="with --mgf")
    parser.add_argument("--precursor", type=float, help="with --peaks")
    parser.add_argument("--polarity", choices=["positive", "negative"])
    parser.add_argument("--out-dir", help="write core_loss_screen.json here")
    args = parser.parse_args(argv)

    ms1 = None
    if args.context:
        import context_cache
        cache = context_cache.ContextCache(args.context)
        spectrum, ms1 = cache.target, cache.nearest_ms1
    elif args.mgf:
        if args.scan is None:
            parser.error("--scan is required with --mgf")
        spectrum = spectrum_io.load_mgf_scan(args.mgf, args.scan)
    else:
        spectrum = spectrum_io.load_peaklist(args.peaks, precursor_mz=args.precursor, polarity=args.polarity)

    result = screen(spectrum, ms1, args.polarity)
    if args.out_dir:
        path = os.path.join(args.out_dir, "core_loss_screen.json")
        with open(path, "w", encoding="utf-8") as handle:
            json.dump(result, handle, indent=1)
        print(f"wrote {path}")
    print("\n".join(summary_lines(result)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
