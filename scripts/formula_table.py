#!/usr/bin/env python3
"""Assign an elemental formula to every peak of the target MS2 (C, H, N 0-3, O, S 0-2, Na/K 0-1).

    python3 formula_table.py --context out/context_5499.json --out-dir out/

Writes out/formula_table.tsv and out/formula_table.json. For each peak: best formula
(even-electron ion of the scan's polarity, electron mass applied), calculated m/z, error in
mDa and ppm, RDBE,
nominal-mass parity and the nitrogen rule, whether it carries N or S, and the second-best
formula when one lies within 5 ppm. It also runs, with no extra steps:

  * the sulfur near-miss check (dust_region.sulfur_near_miss, stereochemistry_and_caveats.md
    §2a) on the precursor and the main sulfur-bearing ions, against their best CHNO formula;
  * the shared-offset locator (dust_region.systematic_offset) over the precursor and every
    assigned ion >= 1% of base, using their CHNO-only assignments;
  * the 34S A+2 check (dust_region.s34_check) on the precursor against the cached MS1;
  * flags for 13C isotope peaks (dust_region._isotope_parent) and for decimals that fit no
    formula within tolerance (mass-defect outliers).

This states what each peak's mass allows; it does not choose between formulas that the
mass cannot separate (those are listed side by side) and it does not apply any annotation
rule. Fragments are bounded by the precursor's candidate formulas (a fragment cannot carry
more of an element than its precursor), times two for a dimer, plus the adduct's atoms: a
sodiated or potassiated precursor ([M+Na]+, [M+K]+, [2M+Na]+, [2M-2H+Na]-) lets fragments
keep the metal, so a cargo ion such as [tyrosine+Na]+ gets its real formula.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import context_cache
import dust_region
import ms1_context
from dust_region import ELECTRON, MASS

TOL_PPM = 10.0              # assignment tolerance (dust_region default)
SECOND_BEST_PPM = 5.0       # report a runner-up when within this
NEAR_MISS_DA = 0.025        # search radius for the best CHNO formula (covers the 0.016-0.021 window)
N_MAX, S_MAX = 3, 2
METALS = ("Na", "K")            # monovalent: counted with H for parity and RDBE; at most one per ion
LABEL_ORDER = ("C", "H", "N", "O", "S", "Na", "K")


def adduct_spec(adduct: str) -> dict:
    """The ion-form entry (shift, z, n, atoms) for an adduct label; [M+H]+ when unknown."""
    forms = ms1_context.all_ion_forms()
    return forms.get(adduct, forms["[M+H]+"])


def _label(f: dict, charge: str = "+") -> str:
    out = ""
    for el in LABEL_ORDER:
        n = f.get(el, 0)
        if n:
            out += el + (str(n) if n != 1 else "")
    return out + charge


def _mass(f: dict) -> float:
    return sum(MASS[el] * n for el, n in f.items() if n)


def _rdbe(f: dict) -> float:
    monovalent = f.get("H", 0) + sum(f.get(m, 0) for m in METALS)
    return f.get("C", 0) - monovalent / 2 + f.get("N", 0) / 2 + 1


def enumerate_formulas(target: float, tol_da: float, charge_electrons: int, bounds: dict,
                       s_values=range(S_MAX + 1)) -> list:
    """Every formula within tol_da of `target`. charge_electrons=1: even-electron cation
    (H + N + metal odd); -1: even-electron anion (same parity); 0: neutral closed-shell
    molecule (even). Na and K are tried only when `bounds` allows them, one metal atom at
    most. Sorted by |error|, then by fewest N, S and metal atoms."""
    out = []
    c_max = min(bounds.get("C", 80), int(target / 12) + 1)
    metals = [None] + [m for m in METALS if bounds.get(m, 0) > 0]
    for metal in metals:
        metal_mass = MASS[metal] if metal else 0.0
        for s in s_values:
            if s > bounds.get("S", S_MAX):
                continue
            for n in range(0, min(N_MAX, bounds.get("N", N_MAX)) + 1):
                for o in range(0, bounds.get("O", 20) + 1):
                    for c in range(1, c_max + 1):
                        heavy = 12.0 * c + MASS["N"] * n + MASS["O"] * o + MASS["S"] * s + metal_mass
                        h = int(round((target + charge_electrons * ELECTRON - heavy) / MASS["H"]))
                        if h < 0 or h > 2 * c + n + 3 or h > bounds.get("H", 10**6):
                            continue
                        if (h + n + (1 if metal else 0)) % 2 != (1 if charge_electrons else 0):
                            continue
                        f = {"C": c, "H": h, "N": n, "O": o, "S": s}
                        if metal:
                            f[metal] = 1
                        rdbe = _rdbe(f)
                        if rdbe < -0.5:
                            continue
                        calc = _mass(f) - charge_electrons * ELECTRON
                        err = target - calc
                        if abs(err) <= tol_da:
                            out.append({"f": f, "calc": calc, "err": err, "ppm": err / calc * 1e6,
                                        "rdbe": rdbe})
    out.sort(key=lambda x: (abs(x["err"]), x["f"]["N"] + x["f"]["S"] + _metal_count(x["f"])))
    return out


def _metal_count(f: dict) -> int:
    return sum(f.get(m, 0) for m in METALS)


def _best_chno(mz: float, bounds: dict, charge_electrons: int = 1):
    hits = enumerate_formulas(mz, NEAR_MISS_DA, charge_electrons, bounds, s_values=(0,))
    return hits[0] if hits else None


def precursor_candidates(cache) -> dict:
    meta = cache.meta
    basis = meta["xic_basis"]
    neutral = basis["neutral_mass"]
    tol = neutral * SECOND_BEST_PPM / 1e6
    hits = enumerate_formulas(neutral, tol, 0, {"C": 80, "O": 20})
    cands = [{"neutral_formula": _label(h["f"], ""), "neutral_calc": round(h["calc"], 5),
              "error_da": round(h["err"], 5), "ppm": round(h["ppm"], 2), "rdbe": h["rdbe"],
              "f": h["f"]} for h in hits[:8]]
    return {"adduct": basis["adduct"], "adduct_source": basis["source"], "neutral_mass": neutral,
            "candidates": cands}


def fragment_bounds(candidates: list, adduct: str) -> dict:
    """Element-wise max over the precursor candidates, times n for a dimer, plus the adduct's
    added atoms (so Na/K only when the precursor carries the metal)."""
    form = adduct_spec(adduct)
    atoms, n_mol = form["atoms"], form.get("n", 1)
    bounds = {"C": 1, "H": 1, "N": 0, "O": 0, "S": 0}
    for cand in candidates:
        for el in bounds:
            bounds[el] = max(bounds[el], n_mol * cand["f"].get(el, 0) + max(0, atoms.get(el, 0)))
    if not candidates:
        bounds = {"C": 80, "H": 200, "N": N_MAX, "O": 20, "S": S_MAX}
    for m in METALS:
        bounds[m] = max(0, atoms.get(m, 0))
    return bounds


def build_table(cache) -> dict:
    spec = cache.target
    base = float(spec.intensity.max()) if spec.intensity.size else 1.0
    prec = precursor_candidates(cache)
    sign = -1 if spec.polarity == "negative" else 1
    charge_label = "-" if sign < 0 else "+"

    bounds = fragment_bounds(prec["candidates"], prec["adduct"])
    metal_bounds = {m: bounds[m] for m in METALS}
    # CHNO look-alikes of an S formula need up to 3 extra O (S + CH4 <-> O3).
    chno_bounds = {**bounds, "O": bounds["O"] + 3, "H": bounds["H"] + 4, "C": bounds["C"] + 3, "S": 0}

    rows = []
    params = dust_region.DustParams()
    for mz, inten in zip(spec.mz, spec.intensity):
        mz, inten = float(mz), float(inten)
        row = {"mz": round(mz, 5), "rel_int_pct": round(100 * inten / base, 3)}
        hits = enumerate_formulas(mz, mz * TOL_PPM / 1e6, sign, bounds)
        iso = dust_region._isotope_parent(spec, mz, inten, params)
        flags = []
        if iso is not None:
            flags.append("13C_isotope")
            row["isotope_of"] = round(iso[0], 5)
        if hits:
            b = hits[0]
            nominal = int(round(b["calc"]))
            row.update({
                "formula": _label(b["f"], charge_label), "calc_mz": round(b["calc"], 5),
                "error_mda": round(1000 * b["err"], 2), "ppm": round(b["ppm"], 2),
                "rdbe": b["rdbe"], "nominal_parity": "odd" if nominal % 2 else "even",
                "nitrogen_rule_ok": (nominal % 2 == 1) == (b["f"]["N"] % 2 == 0),
                "has_N": b["f"]["N"] > 0, "has_S": b["f"]["S"] > 0,
                "metal": next((m for m in METALS if b["f"].get(m)), ""), "_f": b["f"],
            })
            runners = [h for h in hits[1:] if abs(h["ppm"]) <= SECOND_BEST_PPM]
            if runners:
                row["second_formula"] = _label(runners[0]["f"], charge_label)
                row["second_ppm"] = round(runners[0]["ppm"], 2)
                row["n_formulas_within_5ppm"] = 1 + len(runners)
        elif iso is None:
            flags.append("no_formula")
        chno = _best_chno(mz, chno_bounds, sign)
        if chno is not None:
            row["best_chno"] = _label(chno["f"], charge_label)
            row["best_chno_calc"] = round(chno["calc"], 5)
            row["best_chno_error_da"] = round(chno["err"], 5)
            row["_chno_f"] = chno["f"]
        row["flags"] = flags
        rows.append(row)

    # ---- sulfur near-miss: precursor and the main S-bearing ions -------------------------
    precursor_mz = spec.precursor_mz
    near_miss = []
    prec_chno = (_best_chno(precursor_mz, {"C": 85, "O": 23, "H": 220, **metal_bounds}, sign)
                 if precursor_mz else None)
    if prec_chno is not None:
        near_miss.append({"ion": "precursor", "mz": round(precursor_mz, 5),
                          **dust_region.sulfur_near_miss(precursor_mz, prec_chno["f"], charge_electrons=sign)})
    s_ions = sorted((r for r in rows if r.get("has_S") and "13C_isotope" not in r["flags"]),
                    key=lambda r: -r["rel_int_pct"])[:5]
    for r in s_ions:
        if "_chno_f" in r:
            near_miss.append({"ion": "fragment", "mz": r["mz"], "assigned": r["formula"],
                              **dust_region.sulfur_near_miss(r["mz"], r["_chno_f"], charge_electrons=sign)})

    # ---- shared offset (CHNO assignments) -----------------------------------------------
    ions = []
    if prec_chno is not None:
        ions.append({"mz": precursor_mz, "calc": prec_chno["calc"], "retains_cargo": True})
    for r in rows:
        if "formula" in r and "best_chno_calc" in r and r["rel_int_pct"] >= 1.0 and not r["flags"]:
            ions.append({"mz": r["mz"], "calc": r["best_chno_calc"],
                         "retains_cargo": bool(r["has_N"] or r["has_S"])})
    offset = dust_region.systematic_offset(ions)

    # ---- 34S on the precursor --------------------------------------------------------------
    ms1 = cache.nearest_ms1
    n_s = max([c["f"]["S"] for c in prec["candidates"][:1]] or [1]) or 1
    s34 = (dust_region.s34_check(precursor_mz, list(zip(ms1.mz.tolist(), ms1.intensity.tolist())), n_sulfur=n_s)
           if (ms1 is not None and precursor_mz) else {"state": "not_assessable", "reason": "no MS1 in the cache"})

    for r in rows:
        r.pop("_f", None)
        r.pop("_chno_f", None)
    for c in prec["candidates"]:
        c.pop("f", None)
    assigned = [r for r in rows if "formula" in r and "13C_isotope" not in r["flags"]]
    return {
        "scan": cache.meta["scan"], "tolerance_ppm": TOL_PPM,
        "element_limits": {"N": [0, N_MAX], "S": [0, S_MAX], **{m: [0, metal_bounds[m]] for m in METALS}},
        "fragment_bounds": bounds,
        "precursor": {"mz": precursor_mz, **prec},
        "rows": rows,
        "summary": {
            "n_peaks": len(rows), "n_assigned": len(assigned),
            "n_isotope_peaks": sum("13C_isotope" in r["flags"] for r in rows),
            "no_formula": [r["mz"] for r in rows if "no_formula" in r["flags"]],
            "max_abs_ppm_assigned": max((abs(r["ppm"]) for r in assigned), default=None),
            "nitrogen_rule_violations": [r["mz"] for r in assigned if not r["nitrogen_rule_ok"]],
            "even_mass_ions": [r["mz"] for r in assigned if r["nominal_parity"] == "even"],
        },
        "sulfur_near_miss": near_miss,
        "systematic_offset": offset,
        "s34_check": s34,
    }


TSV_COLUMNS = ("mz", "rel_int_pct", "formula", "calc_mz", "error_mda", "ppm", "rdbe", "nominal_parity",
               "nitrogen_rule_ok", "has_N", "has_S", "metal", "second_formula", "second_ppm", "best_chno",
               "best_chno_error_da", "isotope_of", "flags")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--context", required=True, help="context_<scan>.json from extract_context.py")
    parser.add_argument("--out-dir", help="default: the context file's directory")
    args = parser.parse_args(argv)
    cache = context_cache.ContextCache(args.context)
    out_dir = args.out_dir or os.path.dirname(os.path.abspath(args.context))
    table = build_table(cache)
    tsv, js = os.path.join(out_dir, "formula_table.tsv"), os.path.join(out_dir, "formula_table.json")
    with open(tsv, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(TSV_COLUMNS)
        for r in table["rows"]:
            writer.writerow([";".join(r[c]) if c == "flags" else r.get(c, "") for c in TSV_COLUMNS])
    with open(js, "w", encoding="utf-8") as handle:
        json.dump(table, handle, indent=1)
    s = table["summary"]
    print(f"wrote {tsv} and {js}: {s['n_assigned']}/{s['n_peaks']} peaks assigned, "
          f"{s['n_isotope_peaks']} 13C peaks, no formula: {s['no_formula'] or 'none'}; "
          f"precursor top candidate {table['precursor']['candidates'][0]['neutral_formula'] if table['precursor']['candidates'] else 'none'}; "
          f"shared offset: {table['systematic_offset']['location']}; 34S: {table['s34_check']['state']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
