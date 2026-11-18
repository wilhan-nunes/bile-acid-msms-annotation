"""Dust-region consistency test for bile-acid MS/MS (positive mode).

Implements the rules in `references/dust_region_rules.md` [Specialist heuristic --
Revision-2026-09-21]:

  * the dust window (default m/z 100-250) is scanned for ring-derived ions;
  * 13C isotope peaks of a stronger ion are set aside FIRST (they are not new fragments and
    would otherwise read as even-mass or as outliers -- found on real data, feature 122);
  * ring-derived ions are nitrogen-free even-electron cations, hence ODD nominal mass;
    even-mass (nitrogen-bearing) peaks are set aside as cargo-like and never counted;
  * a peak whose exact mass fits no plausible C/H/N/O/S formula is a mass-defect
    OUTLIER: excluded as a co-eluting leak when the precursor is an unconjugated bile
    acid, kept as a candidate cargo ion when the precursor is a conjugate (listed cargo or
    `conjugated_unlisted`);
  * whether the precursor is conjugated is decided by mass arithmetic (free bile-acid
    ladder + the cargo rows of references/bile_acid_deltas.tsv), not by a raw size cutoff.
    The table names cargos, it does not bound them: with a core hint (core pair or Step 0
    ladder), a residual precursor - core that is in no row but has a C/H/N/O/S formula is
    reported as `conjugated_unlisted`, for the agent to reason about (SKILL.md Step 3).

Formulas are *assigned*, not inferred from the rounded integer: a C/H/O even-electron
cation always has odd nominal mass, so assigning the formula settles parity without
the rounding ambiguity of oxygen-rich ions.

This module states what the peaks are. It does not decide whether the spectrum is a
bile acid -- that is `verdict.decide_verdict`, which takes `DustAssessment.passes` and
the diagnostic-pair result as inputs.

Limits: a formula fit is necessary, not sufficient. Measured on uniformly random m/z in
100-250 at the default 10 ppm, about 1% of peaks land on a ring (C/H/O, <=2 O) formula by
chance (tests/test_all.py::test_random_peaks_rarely_pass_as_ring_ions asserts it stays
under 5%). That makes the >=7 count hard to reach with noise, but it does not make dust
alone conclusive -- a bile alcohol or another steroid passes too -- so a passing dust
with no diagnostic pair is capped at `tentative`.

The precursor classifier is mass arithmetic against a broad ladder (C22-C29 x 0-5 OH x
ketone/double bond x the 39 cargo rows of bile_acid_deltas.tsv: amidation, sulfation,
phosphorylation, glycosylation, acyl), so an unrelated mass can match by coincidence: about
9% of uniformly random precursors in m/z 350-800 with the three adducts tried, about 4.5%
with one measured adduct. Every match is returned, not just the winner, so a reader can see
when the "conjugated" call rests on a single implausible combination. A C/H/O cargo (acyl,
hexose, glucuronide) is a CH2/O/H2 combination, so its match is also a free-acid composition:
it is flagged `isobaric_with_free_acid` and, when that free acid is on the ladder, the
free-vs-conjugated rule makes the class `ambiguous`; the core hint only records a preference.
"""

from __future__ import annotations

import csv
import os
import re
from dataclasses import dataclass, field
from functools import lru_cache
from typing import Optional, Sequence

import numpy as np

from spectrum_io import Spectrum

# Monoisotopic masses (u).
MASS = {
    "C": 12.0,
    "H": 1.00782503207,
    "N": 14.0030740048,
    "O": 15.99491461956,
    "S": 31.97207100,
    "Na": 22.9897692809,    # sodiated / potassiated ions (formula_table.py, core_loss_screen.py)
    "K": 38.96370668,
}
ELECTRON = 0.00054857990946
PROTON = 1.00727646677
ISOTOPE_SPACING = 1.0033548        # 13C - 12C

# Adducts tried when the ion form is not known. Neutral M = m/z - shift.
POSITIVE_SHIFTS = {
    "[M+H]+": 1.00727646677,
    "[M+NH4]+": 18.033823,
    "[M+Na]+": 22.989218,
}


@dataclass(frozen=True)
class DustParams:
    """Working defaults -- see citations.md, [Revision-2026-09-21]: the count and the floor
    are placeholders chosen when the rules were written into the skill, not values the
    specialist stated precisely."""

    mz_min: float = 100.0
    mz_max: float = 250.0
    min_ions: int = 7                     # "at least like 7"
    min_relative_intensity: float = 0.01  # fraction of the spectrum's base peak
    tolerance_ppm: float = 10.0
    max_ring_oxygens: int = 2             # ring/A-ring dust ions carry 0-2 O (Notebook formulas)
    max_carbons: int = 22
    max_other_oxygens: int = 6
    max_nitrogens: int = 3
    isotope_max_ratio: float = 0.6        # a 13C peak is <= this fraction of its parent


# --------------------------------------------------------------------------
# Formula assignment
# --------------------------------------------------------------------------

@dataclass(frozen=True)
class Formula:
    c: int
    h: int
    n: int
    o: int
    s: int
    mz: float
    ppm: float

    @property
    def nominal_mass(self) -> int:
        return 12 * self.c + self.h + 14 * self.n + 16 * self.o + 32 * self.s

    @property
    def label(self) -> str:
        parts = [f"C{self.c}", f"H{self.h}"]
        if self.n:
            parts.append("N" if self.n == 1 else f"N{self.n}")
        if self.o:
            parts.append("O" if self.o == 1 else f"O{self.o}")
        if self.s:
            parts.append("S" if self.s == 1 else f"S{self.s}")
        return "".join(parts) + "+"


def fit_formulas(mz: float, params: DustParams = DustParams()) -> list:
    """Every even-electron C/H/N/O/S cation within tolerance of `mz`, best fit first."""
    fits = []
    tolerance = mz * params.tolerance_ppm / 1e6
    for n in range(0, params.max_nitrogens + 1):
        for s in (0, 1):
            for o in range(0, params.max_other_oxygens + 1):
                for c in range(1, params.max_carbons + 1):
                    heavy = (MASS["C"] * c + MASS["N"] * n + MASS["O"] * o + MASS["S"] * s)
                    h = int(round((mz + ELECTRON - heavy) / MASS["H"]))
                    if h < 0 or h > 2 * c + n + 3:
                        continue
                    if (h + n) % 2 == 0:      # even-electron cations need h + n odd
                        continue
                    calc = heavy + h * MASS["H"] - ELECTRON
                    error = mz - calc
                    if abs(error) <= tolerance:
                        fits.append(Formula(c, h, n, o, s, calc, error / calc * 1e6))
    fits.sort(key=lambda f: (abs(f.ppm), f.n + f.s + f.o))
    return fits


# --------------------------------------------------------------------------
# Dust assessment
# --------------------------------------------------------------------------

@dataclass
class DustAssessment:
    applicable: bool
    reason: Optional[str] = None
    params: DustParams = field(default_factory=DustParams)
    n_peaks_in_window: int = 0
    n_below_floor: int = 0
    isotope_peaks: list = field(default_factory=list)
    ring_ions: list = field(default_factory=list)
    nitrogen_sulfur_ions: list = field(default_factory=list)
    oxygen_rich_ions: list = field(default_factory=list)
    outliers: list = field(default_factory=list)

    @property
    def ring_count(self) -> int:
        """Distinct ring-derived formulas (two peaks on one formula count once)."""
        return len({ion["formula"] for ion in self.ring_ions})

    @property
    def passes(self) -> bool:
        return self.applicable and self.ring_count >= self.params.min_ions

    def to_dict(self) -> dict:
        return {
            "applicable": self.applicable,
            "reason": self.reason,
            "window_mz": [self.params.mz_min, self.params.mz_max],
            "min_ions_required": self.params.min_ions,
            "min_relative_intensity": self.params.min_relative_intensity,
            "tolerance_ppm": self.params.tolerance_ppm,
            "n_peaks_in_window": self.n_peaks_in_window,
            "n_below_intensity_floor": self.n_below_floor,
            "ring_ion_count": self.ring_count,
            "passes": self.passes,
            "isotope_peaks": self.isotope_peaks,
            "ring_ions": self.ring_ions,
            "nitrogen_sulfur_ions": self.nitrogen_sulfur_ions,
            "oxygen_rich_ions": self.oxygen_rich_ions,
            "outliers": self.outliers,
        }


def _ion_entry(mz: float, rel: float, fit: Optional[Formula]) -> dict:
    entry = {"mz": round(float(mz), 5), "relative_intensity_percent": round(rel * 100.0, 3)}
    if fit is not None:
        entry.update({"formula": fit.label, "calc_mz": round(fit.mz, 5),
                      "ppm": round(fit.ppm, 2), "nominal_mass": fit.nominal_mass,
                      "parity": "odd" if fit.nominal_mass % 2 else "even"})
    return entry


def _isotope_parent(spectrum: Spectrum, mz: float, intensity: float, params: DustParams):
    """(parent m/z, intensity ratio) if this peak is the 13C peak of a stronger ion, else None."""
    target = mz - ISOTOPE_SPACING
    tolerance = mz * params.tolerance_ppm / 1e6
    mask = np.abs(spectrum.mz - target) <= tolerance
    if not mask.any():
        return None
    idx = np.nonzero(mask)[0][int(np.argmax(spectrum.intensity[mask]))]
    parent_intensity = float(spectrum.intensity[idx])
    if parent_intensity > 0 and intensity <= params.isotope_max_ratio * parent_intensity:
        return float(spectrum.mz[idx]), intensity / parent_intensity
    return None


def analyze_dust(spectrum: Spectrum, params: DustParams = DustParams(),
                 polarity: Optional[str] = None) -> DustAssessment:
    """Classify every dust-window peak above the intensity floor.

    Positive mode only: the odd-mass/formula logic assumes cations, and the specialist's
    expert information was gathered in positive mode. Negative-mode input returns
    `applicable=False` rather than a result that looks validated.
    """
    polarity = polarity or spectrum.polarity
    if polarity == "negative":
        return DustAssessment(
            applicable=False, params=params,
            reason="negative-mode spectrum: the dust rules were built in positive mode and are not "
                   "applied (references/stereochemistry_and_caveats.md §6)")
    if spectrum.mz.size == 0:
        return DustAssessment(applicable=False, params=params, reason="the spectrum has no peaks")

    base = spectrum.base_peak_intensity
    assessment = DustAssessment(applicable=True, params=params)
    if polarity is None:
        assessment.reason = "polarity not stated; positive mode assumed"

    in_window = (spectrum.mz >= params.mz_min) & (spectrum.mz <= params.mz_max)
    for mz, intensity in zip(spectrum.mz[in_window], spectrum.intensity[in_window]):
        rel = float(intensity) / base if base > 0 else 0.0
        assessment.n_peaks_in_window += 1
        if rel < params.min_relative_intensity:
            assessment.n_below_floor += 1
            continue

        parent = _isotope_parent(spectrum, float(mz), float(intensity), params)
        if parent is not None:
            assessment.isotope_peaks.append({
                "mz": round(float(mz), 5), "relative_intensity_percent": round(rel * 100.0, 3),
                "parent_mz": round(parent[0], 5), "intensity_ratio_to_parent": round(parent[1], 3)})
            continue

        fits = fit_formulas(float(mz), params)
        ring = [f for f in fits if f.n == 0 and f.s == 0 and f.o <= params.max_ring_oxygens]
        nitrogen_sulfur = [f for f in fits if f.n > 0 or f.s > 0]
        oxygen_rich = [f for f in fits if f.n == 0 and f.s == 0 and f.o > params.max_ring_oxygens]

        if ring:
            assessment.ring_ions.append(_ion_entry(mz, rel, ring[0]))
        elif nitrogen_sulfur:
            assessment.nitrogen_sulfur_ions.append(_ion_entry(mz, rel, nitrogen_sulfur[0]))
        elif oxygen_rich:
            assessment.oxygen_rich_ions.append(_ion_entry(mz, rel, oxygen_rich[0]))
        else:
            assessment.outliers.append(_ion_entry(mz, rel, None))
    return assessment


# --------------------------------------------------------------------------
# Precursor: unconjugated or conjugated?
# --------------------------------------------------------------------------

def _mass(formula: dict) -> float:
    return sum(MASS[el] * count for el, count in formula.items())


# Cargo added to the free bile acid: (cargo molecule) - H2O for an amide, or the group added --
# the `delta_theo` convention of references/bile_acid_deltas.tsv, the one cargo list. It is read
# here with a small reader (delta_lookup.py reads the same file for every source; importing it at
# module level would tie the two modules together for no gain).
DELTAS_TSV = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                          "references", "bile_acid_deltas.tsv")
CARGO_KINDS = ("amidation", "sulfation", "phosphorylation", "glycosylation", "acyl")  # not core / ion_form
# Keys kept from the pre-TSV list, so callers and reports read the same names.
_LEGACY_KEYS = {"sulfation": "sulfate", "glucuronidation": "glucuronide",
                "ornithine conjugation": "ornithine (low confidence)"}
# conjugate_fragments.md: ornithine is "noted qualitatively, no confirmed exact mass" -- tentative.
LOW_CONFIDENCE_CARGOS = frozenset({"ornithine (low confidence)"})
_H2O = _mass({"H": 2, "O": 1})
_FALLBACK_CARGOS = {     # used only when the TSV is missing
    "taurine": ("+C2H5NO2S", "amidation"),
    "glycine": ("+C2H3NO", "amidation"),
    "alanine": ("+C3H5NO", "amidation"),
    "lysine": ("+C6H12N2O", "amidation"),
    "ornithine (low confidence)": ("+C5H10N2O", "amidation"),
    "putrescine": ("+C4H10N2 -O", "amidation"),
    "cadaverine": ("+C5H12N2 -O", "amidation"),
    "sulfate": ("+SO3", "sulfation"),
    "glucuronide": ("+C6H8O6", "glycosylation"),
}
_ELEMENT_MASS = {**MASS, "P": 30.97376163}
_SIGNED_PART_RE = re.compile(r"([+-])\s*((?:(?:Na|Cl|[CHNOSPK])\d*)+)")
_ELEMENT_RE = re.compile(r"(Na|Cl|[CHNOSPK])(\d*)")


def _signed_formula(text: str) -> dict:
    """'+C4H10N2 -O' -> {'C': 4, 'H': 10, 'N': 2, 'O': -1}."""
    out: dict = {}
    for sign, body in _SIGNED_PART_RE.findall(text or ""):
        for el, n in _ELEMENT_RE.findall(body):
            out[el] = out.get(el, 0) + (1 if sign == "+" else -1) * (int(n) if n else 1)
    return {el: n for el, n in out.items() if n}


def _read_tsv(path: str) -> Optional[list]:
    if not os.path.exists(path):
        return None
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _cargo_entry(formula_text: str, kind: str, theo: Optional[float] = None, **fields) -> dict:
    formula = _signed_formula(formula_text)
    if formula and all(el in _ELEMENT_MASS for el in formula):
        mass = sum(_ELEMENT_MASS[el] * n for el, n in formula.items())
    else:
        mass = theo
    return {"delta": mass, "formula": formula_text.strip(), "kind": kind,
            # C/H/O only: a CH2/O/H2 combination, so the same composition is also a free acid
            "cho_only": bool(formula) and set(formula) <= {"C", "H", "O"}, **fields}


def load_cargo_table(path: str = DELTAS_TSV) -> dict:
    """Cargo name -> {delta, formula, kind, cho_only, name, aliases, source, note, low_confidence}."""
    rows = _read_tsv(path)
    table = {}
    if rows is None:
        for key, (formula, kind) in _FALLBACK_CARGOS.items():
            table[key] = _cargo_entry(formula, kind, name=key, aliases=[], source="fallback (TSV missing)",
                                      note="", low_confidence=key in LOW_CONFIDENCE_CARGOS)
        return table
    for row in rows:
        if row["kind"] not in CARGO_KINDS:
            continue
        name = row["name"]
        key = _LEGACY_KEYS.get(name) or (name[: -len(" conjugation")] if name.endswith(" conjugation") else name)
        table[key] = _cargo_entry(
            row["formula"], row["kind"], float(row["delta_theo"]), name=name,
            aliases=[a.strip() for a in row["aliases"].split(";") if a.strip()],
            source=row["source"], note=row["note"], low_confidence=key in LOW_CONFIDENCE_CARGOS)
    return table


CARGO_TABLE = load_cargo_table()
CARGO_DELTAS = {name: entry["delta"] for name, entry in CARGO_TABLE.items()}
# Every TSV row (core and ion-form shifts too): a residual that matches one is not an unlisted cargo.
_ALL_DELTA_ROWS = [(float(r["delta_theo"]), r["name"]) for r in (_read_tsv(DELTAS_TSV) or [])]

_CHOLANIC_ACID = _mass({"C": 24, "H": 40, "O": 2})           # 5beta-cholan-24-oic acid, 0 OH
_CH2 = _mass({"C": 1, "H": 2})
_H2 = _mass({"H": 2})


def _ladder_entries(carbons: Sequence = range(22, 30), hydroxyls: Sequence = range(0, 6),
                    unsaturations: Sequence = range(0, 3)) -> list:
    """(name, mass, carbons, hydroxyls, unsaturations) -- the structured form of the ladder."""
    out = []
    for n in carbons:
        for k in hydroxyls:
            for u in unsaturations:
                mass = _CHOLANIC_ACID + (n - 24) * _CH2 + k * MASS["O"] - u * _H2
                out.append((_ladder_name(n, k, u), mass, n, k, u))
    return out


def _ladder_name(n: int, k: int, u: int) -> str:
    return f"C{n}oic(OH){k}" + (f" -{u}H2 (ketone/double bond)" if u else "")


def free_bile_acid_ladder(carbons: Sequence = range(22, 30), hydroxyls: Sequence = range(0, 6),
                          unsaturations: Sequence = range(0, 3)) -> list:
    """Neutral masses of free bile acids: C22-C29 x 0-5 OH x 0-2 ketone/double-bond (-H2 each).

    Homolog rule from `diagnostic_core_ions.md` §2 (each carbon = CH2 = 14.01565); the
    hydroxyl steps are +O; a ketone or extra double bond is -H2 (indistinguishable by mass).
    """
    return [(name, mass) for name, mass, *_ in _ladder_entries(carbons, hydroxyls, unsaturations)]


_LADDER = _ladder_entries()
_LADDER_PARTS = {name: (n, k, u) for name, _, n, k, u in _LADDER}

# Residual search for a cargo that is not in the table (status conjugated_unlisted).
RESIDUAL_MIN_DA = 40.0
RESIDUAL_MAX_DA = 500.0
RESIDUAL_TOL_DA = 0.003
RESIDUAL_BOUNDS = {"C": 30, "N": 3, "O": 10, "S": 2}     # neutral C/H/N/O/S, no metal
NO_HINT_CORES = (24, 27)       # without a core hint, residuals are listed against these cores only
MAX_RESIDUAL_CANDIDATES = 12


def _hint_options(core_hint) -> list:
    """A core hint is a dict {carbons, hydroxyls, source} (either number may be None) or a list of them."""
    if not core_hint:
        return []
    options = [core_hint] if isinstance(core_hint, dict) else list(core_hint)
    return [o for o in options if o.get("carbons") is not None or o.get("hydroxyls") is not None]


def core_agrees(core_name: str, core_hint) -> Optional[bool]:
    """Does a ladder entry agree with the hint? None without a hint.

    Hydroxyls agree when k equals the hint, or k + u does (each ketone reads as one more OH in the
    core pair, diagnostic_core_ions.md §1 ketone mimicry)."""
    options = _hint_options(core_hint)
    if not options:
        return None
    if core_name not in _LADDER_PARTS:
        return False
    n, k, u = _LADDER_PARTS[core_name]
    for o in options:
        c_ok = o.get("carbons") is None or o["carbons"] == n
        h = o.get("hydroxyls")
        h_ok = h is None or k == h or k + u == h
        if c_ok and h_ok:
            return True
    return False


def _free_acid_reading(core_name: str, cargo: str) -> Optional[str]:
    """The free acid with the same composition as core + a C/H/O cargo, named on the ladder."""
    n, k, u = _LADDER_PARTS[core_name]
    f = _signed_formula(CARGO_TABLE[cargo]["formula"])
    n2, k2 = n + f.get("C", 0), k + f.get("O", 0)
    u2 = u + (2 * f.get("C", 0) - f.get("H", 0)) // 2
    name = _ladder_name(n2, k2, u2)
    inside = 22 <= n2 <= 29 and k2 <= 5 and 0 <= u2 <= 2
    return name if inside else name + " (outside the C22-C29 x 0-5 OH x 0-2 unsaturation ladder)"


@lru_cache(maxsize=1)
def _listed_pairs() -> list:
    """(mass, 'a + b') for every pair of listed cargos: a double conjugate is a multi-unit cargo."""
    names = sorted(CARGO_DELTAS)
    return [(CARGO_DELTAS[a] + CARGO_DELTAS[b], f"{a} + {b}")
            for i, a in enumerate(names) for b in names[i:]]


def _residual_candidate(adduct_name: str, neutral: float, core: str, free_mass: float,
                        tolerance_da: float) -> Optional[dict]:
    import formula_table   # local: formula_table imports this module

    residual = neutral - free_mass
    if not (RESIDUAL_MIN_DA <= residual <= RESIDUAL_MAX_DA):
        return None
    if any(abs(residual - theo) <= tolerance_da for theo, _ in _ALL_DELTA_ROWS):
        return None
    hits = [h for h in formula_table.enumerate_formulas(residual, RESIDUAL_TOL_DA, 0, RESIDUAL_BOUNDS)
            if h["rdbe"] >= 0][:5]
    if not hits:
        return None
    nearest = sorted(CARGO_TABLE.items(), key=lambda kv: abs(residual - kv[1]["delta"]))[:2]
    pairs = [label for mass, label in _listed_pairs() if abs(residual - mass) <= tolerance_da]
    return {
        "adduct": adduct_name, "neutral_mass": round(neutral, 4), "core": core,
        "residual_da": round(residual, 4),
        "formulas": [{"formula": formula_table._label(h["f"], ""), "err_mda": round(1000 * h["err"], 2),
                      "ppm": round(h["ppm"], 1), "rdbe": h["rdbe"]} for h in hits],
        "nearest_listed": [{"cargo": name, "formula": e["formula"], "delta": round(e["delta"], 5),
                            "diff_da": round(residual - e["delta"], 4)} for name, e in nearest],
        "listed_pairs": pairs,
    }


def _other_tables(residual: float) -> list:
    """Names for a residual from the other delta tables ([NashDunn2024], [Bittremieux2023])."""
    try:
        import delta_lookup   # local: optional tables, read on demand
    except ImportError:
        return []
    cands = [c for c in delta_lookup.lookup(residual) if c["table"] != "bile_acid"]
    return [delta_lookup.candidate_label(c) for c in delta_lookup.top_candidates(cands, 2, 4)]


@dataclass
class PrecursorClass:
    # unconjugated | conjugated | ambiguous | conjugated_unlisted | unknown
    status: str
    assumed_adduct: bool                # True when no ion form was given and several were tried
    matches: list = field(default_factory=list)
    reason: str = ""
    adduct_source: Optional[str] = None  # where a given adduct came from (MS1 ion form / feature table)
    core_hint: Optional[object] = None   # what the core pair / Step 0 ladder said (dict or list of dicts)
    residual_candidates: list = field(default_factory=list)  # precursor - core = unlisted cargo?
    isobaric_with_free_acid: bool = False  # a C/H/O cargo match: the same composition is a free acid
    preferred: Optional[str] = None      # reading favoured by the core hint (recorded, never the status)

    def to_dict(self) -> dict:
        return {"status": self.status, "adduct_was_assumed": self.assumed_adduct,
                "adduct_source": self.adduct_source, "matches": self.matches, "reason": self.reason,
                "core_hint": self.core_hint, "residual_candidates": self.residual_candidates,
                "isobaric_with_free_acid": self.isobaric_with_free_acid, "preferred": self.preferred}


def classify_precursor(precursor_mz: Optional[float], adduct: Optional[str] = None,
                       tolerance_da: float = 0.004, core_hint=None) -> PrecursorClass:
    """Is the precursor a free bile acid, a conjugate, both/neither?

    `adduct` (normalized, e.g. "[M+NH4]+") comes from the measured ion form when
    available. Otherwise `[M+H]+`, `[M+NH4]+` and `[M+Na]+` are all tried, and a
    disagreement between them is reported as `ambiguous`, not resolved.

    `core_hint` ({"carbons": 24, "hydroxyls": 3, "source": ...}, either number may be None, or a
    list of such dicts) is what the core pair or the Step 0 ladder said about the core. It never
    overrides a listed match. With no listed match it allows `conjugated_unlisted`: precursor
    neutral minus a ladder core that agrees with the hint leaves a residual >= 40 Da that is in no
    TSV row but has a C/H/N/O/S formula (RDBE >= 0, <= 3 mDa). Without a hint the residuals are
    listed (C24/C27 cores only) and the status stays `unknown`.
    """
    if precursor_mz is None:
        return PrecursorClass("unknown", False, reason="no precursor m/z", core_hint=core_hint)

    import ms1_context   # local: ms1_context is a sibling module with no dependency on this one

    if adduct is not None:
        forms = ms1_context.all_ion_forms()
        if adduct not in forms:
            return PrecursorClass("unknown", False, core_hint=core_hint,
                                  reason=f"adduct {adduct} is not in the ion-form tables used here")
        hypotheses = {adduct: ms1_context.neutral_mass(precursor_mz, forms[adduct])}
        assumed = False
    else:
        hypotheses = {name: precursor_mz - shift for name, shift in POSITIVE_SHIFTS.items()}
        assumed = True

    hinted = bool(_hint_options(core_hint))
    matches = []
    for adduct_name, neutral in hypotheses.items():
        for ladder_name, free_mass, *_ in _LADDER:
            if abs(neutral - free_mass) <= tolerance_da:
                matches.append({"adduct": adduct_name, "neutral_mass": round(neutral, 4),
                                "core": ladder_name, "cargo": None,
                                "error_da": round(neutral - free_mass, 4)})
            for cargo, delta in CARGO_DELTAS.items():
                if abs(neutral - (free_mass + delta)) <= tolerance_da:
                    match = {"adduct": adduct_name, "neutral_mass": round(neutral, 4),
                             "core": ladder_name, "cargo": cargo,
                             "error_da": round(neutral - (free_mass + delta), 4)}
                    if CARGO_TABLE[cargo]["cho_only"]:
                        match["isobaric_with_free_acid"] = True
                        match["free_acid_reading"] = _free_acid_reading(ladder_name, cargo)
                    matches.append(match)
    if hinted:
        for m in matches:
            m["core_agrees_with_hint"] = core_agrees(m["core"], core_hint)
        matches.sort(key=lambda m: not m["core_agrees_with_hint"])   # stable: agreeing readings first

    isobaric = any(m.get("isobaric_with_free_acid") for m in matches)
    kinds = {("conjugated" if m["cargo"] else "unconjugated") for m in matches}
    preferred = None
    if hinted and len(kinds) == 2:
        agreeing = {("conjugated" if m["cargo"] else "unconjugated")
                    for m in matches if m["core_agrees_with_hint"]}
        preferred = agreeing.pop() if len(agreeing) == 1 else None
    # Residuals: the whole answer when nothing is listed; a recorded alternative when the hint
    # disagrees with every listed reading (the listed matches still set the status).
    hint_disagrees = hinted and matches and not any(m["core_agrees_with_hint"] for m in matches)
    candidates = (_residual_candidates(hypotheses, core_hint, hinted, tolerance_da)
                  if not matches or hint_disagrees else [])
    common = dict(core_hint=core_hint, isobaric_with_free_acid=isobaric, preferred=preferred,
                  residual_candidates=candidates)

    if not matches:
        base = ("precursor mass matches neither a free C22-C29 bile acid nor one carrying a cargo listed in "
                "references/bile_acid_deltas.tsv")
        if hinted and candidates:
            return PrecursorClass("conjugated_unlisted", assumed, reason=(
                base + "; minus a core that agrees with the core hint it leaves a residual with a plausible "
                "C/H/N/O/S formula: a cargo not in the table, to be reasoned about (SKILL.md Step 3)"), **common)
        if candidates:
            base += ("; residuals against the C24/C27 free acids are listed, but with no core hint "
                     "(core pair or Step 0 ladder) none is adopted")
        return PrecursorClass("unknown", assumed, reason=base, **common)

    notes = []
    agreeing_readings = [f"{m['adduct']} {m['core']}" + (f" + {m['cargo']}" if m["cargo"] else "")
                         for m in matches if hinted and m["core_agrees_with_hint"]]
    if agreeing_readings:
        notes.append("the core hint agrees with " + "; ".join(agreeing_readings))
    if isobaric:
        notes.append("a C/H/O cargo is a CH2/O/H2 combination, so the same composition is also a free acid "
                     "(free_acid_reading)")
    if hint_disagrees:
        notes.append("no listed reading has a core that agrees with the core hint; residuals against the "
                     "hinted core are listed as an unlisted-cargo alternative" if candidates else
                     "no listed reading has a core that agrees with the core hint")
    if len(kinds) == 2:
        reason = "both a free bile acid and a conjugate fit the precursor mass"
        if preferred:
            notes.append(f"the core hint favours the {preferred} reading (recorded, not decided)")
        return PrecursorClass("ambiguous", assumed, matches,
                              reason="; ".join([reason] + notes), **common)
    # Adduct hypotheses may disagree about the exact core/cargo while agreeing on the only
    # thing the outlier policy needs (free vs conjugated); only a free-vs-conjugated
    # conflict is ambiguous.
    return PrecursorClass(kinds.pop(), assumed, matches, reason="; ".join(notes), **common)


def _residual_candidates(hypotheses: dict, core_hint, hinted: bool, tolerance_da: float) -> list:
    """Precursor neutral minus each hinted ladder core (C24/C27, no -H2, without a hint)."""
    candidates = []
    for adduct_name, neutral in hypotheses.items():
        for ladder_name, free_mass, n, _k, u in _LADDER:
            if hinted and not core_agrees(ladder_name, core_hint):
                continue
            if not hinted and (n not in NO_HINT_CORES or u):
                continue
            cand = _residual_candidate(adduct_name, neutral, ladder_name, free_mass, tolerance_da)
            if cand:
                candidates.append((u, cand))
    # the saturated core first (the plain reading of the hint), then ketone / double-bond variants
    candidates = [c for _, c in sorted(candidates, key=lambda uc: uc[0])][:MAX_RESIDUAL_CANDIDATES]
    for cand in candidates:
        cand["other_tables"] = _other_tables(cand["residual_da"])
    return candidates


# --------------------------------------------------------------------------
# Outlier policy
# --------------------------------------------------------------------------

def apply_outlier_policy(assessment: DustAssessment, precursor: PrecursorClass,
                         coeluting_features: Optional[list] = None) -> list:
    """What to do with each mass-defect outlier, per `dust_region_rules.md` §4.

    unconjugated        -> exclude as a co-eluting leak (cite co-eluting features if any);
    conjugated          -> keep as a candidate cargo ion (test it against conjugate_fragments.md);
    conjugated_unlisted -> keep as a candidate cargo ion of a cargo not in the table;
    otherwise           -> unresolved: neither excluded nor adopted.
    """
    actions = []
    for ion in assessment.outliers:
        if precursor.status == "unconjugated":
            action, why = "exclude_as_coeluting_leak", (
                "precursor is an unconjugated bile acid, so an ion with no plausible formula cannot come "
                "from this molecule")
        elif precursor.status == "conjugated":
            cargos = sorted({m["cargo"] for m in precursor.matches if m["cargo"]})
            action, why = "candidate_cargo_ion", (
                "precursor is a conjugate (" + ", ".join(cargos) + "); check this ion against the cargo "
                "fragments in conjugate_fragments.md")
        elif precursor.status == "conjugated_unlisted":
            residuals = sorted({f"{c['residual_da']} Da on {c['core']}"
                                + (f" (e.g. {c['formulas'][0]['formula']})" if c["formulas"] else "")
                                for c in precursor.residual_candidates})
            action, why = "candidate_cargo_ion", (
                "precursor reads as a conjugate whose cargo is not in references/bile_acid_deltas.tsv ("
                + "; ".join(residuals[:3]) + "); the cargo must be reasoned about from its formula, parity "
                "and fragments (SKILL.md Step 3) -- test this ion as part of it")
        else:
            action, why = "unresolved", (
                "precursor class is " + precursor.status + " (" + precursor.reason + "); cannot decide "
                "between a co-eluting leak and a cargo-derived ion")
        entry = {**ion, "action": action, "why": why}
        if action == "exclude_as_coeluting_leak" and coeluting_features:
            entry["possible_sources"] = coeluting_features
        actions.append(entry)
    return actions


# --------------------------------------------------------------------------
# Sulfur near-miss check (stereochemistry_and_caveats.md §2a)
# Expert interview, Oct 5 2026: a plausible CHNO formula that is "annoyingly off" by
# ~0.018-0.020 Da is the signature of a sulfur atom mimicked by C/H/O.
# --------------------------------------------------------------------------

# (label, removed from the CHNO formula, added in its place); delta = added - removed.
SULFUR_SWAPS = (
    ("S + CH4 <-> O3", {"O": 3}, {"S": 1, "C": 1, "H": 4}),
    ("S <-> O2", {"O": 2}, {"S": 1}),
    ("S + H2O <-> C3N", {"C": 3, "N": 1}, {"S": 1, "H": 2, "O": 1}),
)
SULFUR_TRIGGER_DA = (0.016, 0.021)    # |CHNO error| window that triggers the check
SULFUR_ACCEPT_DA = 0.005              # an S formula must fit at least this well ...
SULFUR_ACCEPT_PPM = 20.0              # ... and within the usual ppm tolerance
S34_SHIFT = 33.96786690 - MASS["S"]   # 1.995796
S34_RATIO_PER_S = 0.0447              # 34S/32S natural abundance (4.25 / 94.99)
C13_SHIFT = 1.003354835


def _formula_mass(formula: dict) -> float:
    return sum(MASS[el] * n for el, n in formula.items() if n)


def _formula_label(formula: dict) -> str:
    order = ["C", "H", "N", "O", "S", "Na", "K"]
    return "".join(f"{el}{formula[el] if formula[el] != 1 else ''}"
                   for el in order if formula.get(el))


def swap_deltas() -> list:
    """The signature deltas (S side minus CHNO side), in Da."""
    return [{"swap": label, "delta_da": round(_formula_mass(add) - _formula_mass(remove), 6)}
            for label, remove, add in SULFUR_SWAPS]


def sulfur_near_miss(observed_mass: float, chno_formula: dict, charge_electrons: int = 0) -> dict:
    """Test whether a plausible CHNO formula's miss is the sulfur signature.

    `observed_mass` and `chno_formula` must describe the same species: a neutral mass with
    its neutral formula, or an ion m/z with the ion formula and `charge_electrons=1` for a
    singly charged cation (one electron mass is subtracted). Errors are reported in Da and ppm.
    """
    def calc(formula):
        return _formula_mass(formula) - charge_electrons * ELECTRON

    chno_calc = calc(chno_formula)
    chno_err = observed_mass - chno_calc
    result = {
        "chno_formula": _formula_label(chno_formula),
        "chno_error_da": round(chno_err, 5),
        "chno_error_ppm": round(chno_err / chno_calc * 1e6, 1),
        "triggered": SULFUR_TRIGGER_DA[0] <= abs(chno_err) <= SULFUR_TRIGGER_DA[1],
        "alternatives": [],
        "best": None,
    }
    for label, remove, add in SULFUR_SWAPS:
        if any(chno_formula.get(el, 0) < n for el, n in remove.items()):
            continue
        alt = dict(chno_formula)
        for el, n in remove.items():
            alt[el] = alt.get(el, 0) - n
        for el, n in add.items():
            alt[el] = alt.get(el, 0) + n
        alt_calc = calc(alt)
        err = observed_mass - alt_calc
        ppm = err / alt_calc * 1e6
        result["alternatives"].append({
            "swap": label, "formula": _formula_label(alt),
            "error_da": round(err, 5), "error_ppm": round(ppm, 1),
            "fits": abs(err) <= SULFUR_ACCEPT_DA and abs(ppm) <= SULFUR_ACCEPT_PPM,
        })
    fitting = [a for a in result["alternatives"] if a["fits"]]
    if result["triggered"] and fitting:
        result["best"] = min(fitting, key=lambda a: abs(a["error_da"]))
    return result


def systematic_offset(ions: Sequence[dict], tolerance_da: float = 0.003) -> dict:
    """Locate a shared mass offset: in the cargo, the core, or nowhere.

    Each ion is {"mz", "calc" (from the CHNO assignment), "retains_cargo": bool}. If the
    cargo-retaining ions (precursor, side-chain-intact ions) share an offset in the sulfur
    window while the cargo-free ions (core pair, dust) fit, the sulfur is in the cargo.
    """
    def offsets(group):
        return [ion["mz"] - ion["calc"] for ion in group]

    cargo = offsets([i for i in ions if i.get("retains_cargo")])
    free = offsets([i for i in ions if not i.get("retains_cargo")])
    result = {"cargo_offsets_da": [round(x, 5) for x in cargo],
              "cargo_free_offsets_da": [round(x, 5) for x in free],
              "location": "none"}
    if not cargo:
        return result
    mean = float(np.mean(cargo))
    shared = all(abs(x - mean) <= tolerance_da for x in cargo)
    in_window = SULFUR_TRIGGER_DA[0] <= abs(mean) <= SULFUR_TRIGGER_DA[1]
    free_ok = all(abs(x) <= SULFUR_ACCEPT_DA for x in free)
    result["shared_offset_da"] = round(mean, 5)
    if shared and in_window and free_ok and free:
        result["location"] = "cargo"
    elif shared and in_window and not free:
        result["location"] = "undetermined (no cargo-free ions to compare)"
    elif shared and in_window:
        result["location"] = "whole molecule or core (cargo-free ions are shifted too)"
    return result


def s34_check(mono_mz: float, ms1_peaks: Sequence[tuple], n_sulfur: int = 1,
              tolerance_ppm: float = 5.0) -> dict:
    """Look for the 34S A+2 isotope peak (+1.9958 Da) in an MS1 peak list [(mz, intensity)].

    Skill-side corroboration (not from the expert): supports S when present at the right mass
    and roughly the right intensity; the 13C2 peak sits 0.011 Da higher and is reported apart.
    """
    peaks = sorted(ms1_peaks)
    def find(target):
        tol = target * tolerance_ppm / 1e6
        hits = [(mz, i) for mz, i in peaks if abs(mz - target) <= tol]
        return max(hits, key=lambda p: p[1]) if hits else None

    mono = find(mono_mz)
    if mono is None:
        return {"state": "not_assessable", "reason": "monoisotopic peak not in MS1"}
    s34 = find(mono_mz + S34_SHIFT)
    c13_2 = find(mono_mz + 2 * C13_SHIFT)
    expected = S34_RATIO_PER_S * n_sulfur
    out = {"expected_ratio": round(expected, 4),
           "s34_mz": round(mono_mz + S34_SHIFT, 5),
           "c13x2_peak": None if c13_2 is None else {"mz": c13_2[0], "ratio": round(c13_2[1] / mono[1], 4)}}
    if s34 is None:
        out["state"] = "absent"
        out["reason"] = "no peak at the 34S position; weighs against S if the A+2 region was resolved"
        return out
    ratio = s34[1] / mono[1]
    out.update({"state": "present", "observed_ratio": round(ratio, 4),
                "consistent": 0.5 * expected <= ratio <= 2.0 * expected})
    return out
