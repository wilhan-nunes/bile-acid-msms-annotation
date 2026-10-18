"""MS1 context for an MS2 scan: ion form (charge + adduct) and co-eluting MS2.

This is what the mzML input buys over a bare peak list. Instead of assuming
[M+H]+ -- the skill's documented fallback -- we look at the MS1 scan acquired at
the same retention time and read the charge off the isotope spacing, then test
which adduct assignments are actually supported by other ions of the same
compound in that same MS1 scan.

Everything here reports "could not determine" rather than guessing. A confident
wrong adduct shifts the neutral mass and would corrupt every downstream call.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional, Sequence

import numpy as np

from spectrum_io import Spectrum

# Mass difference between adjacent carbon isotopologues.
ISOTOPE_SPACING = 1.0033548

PROTON = 1.00727646
ELECTRON = 0.00054858

# Adduct definitions: m/z = (n * M + shift) / z, so neutral M = (mz * z - shift) / n.
# `n` is the number of molecules (2 for a dimer) and `atoms` the elements the adduct adds to
# (or, when negative, removes from) the n molecules -- formula_table.py bounds fragment
# formulas with them.
POSITIVE_ADDUCTS = {
    "[M+H]+": {"shift": PROTON, "z": 1, "n": 1, "atoms": {"H": 1}},
    "[M+NH4]+": {"shift": 18.033823, "z": 1, "n": 1, "atoms": {"N": 1, "H": 4}},
    "[M+Na]+": {"shift": 22.989218, "z": 1, "n": 1, "atoms": {"Na": 1}},
    "[M+K]+": {"shift": 38.963158, "z": 1, "n": 1, "atoms": {"K": 1}},
    "[M+H-H2O]+": {"shift": PROTON - 18.010565, "z": 1, "n": 1, "atoms": {"H": -1, "O": -1}},
    "[M+2H]2+": {"shift": 2 * PROTON, "z": 2, "n": 1, "atoms": {"H": 2}},
    "[2M+H]+": {"shift": PROTON, "z": 1, "n": 2, "atoms": {"H": 1}},
    "[2M+Na]+": {"shift": 22.989218, "z": 1, "n": 2, "atoms": {"Na": 1}},
}

NEGATIVE_ADDUCTS = {
    "[M-H]-": {"shift": -PROTON, "z": 1, "n": 1, "atoms": {"H": -1}},
    "[M+Cl]-": {"shift": 34.969402 - ELECTRON, "z": 1, "n": 1, "atoms": {"Cl": 1}},
    "[M+HCOO]-": {"shift": 44.998201, "z": 1, "n": 1, "atoms": {"C": 1, "H": 1, "O": 2}},
    "[M-2H]2-": {"shift": -2 * PROTON, "z": 2, "n": 1, "atoms": {"H": -2}},
    "[2M-H]-": {"shift": -PROTON, "z": 1, "n": 2, "atoms": {"H": -1}},
    "[2M-2H+Na]-": {"shift": 22.989218 - 2 * PROTON, "z": 1, "n": 2, "atoms": {"H": -2, "Na": 1}},
}

# Forms the Step 0 ion-form screen (core_loss_screen.py) also tries, but which are not scored
# against the MS1: [M+H-2H2O]+ would tie with [M+H-H2O]+ whenever in-source water loss is
# seen, which is most bile-acid spectra.
EXTRA_POSITIVE_FORMS = {
    "[M+H-2H2O]+": {"shift": PROTON - 2 * 18.010565, "z": 1, "n": 1, "atoms": {"H": -3, "O": -2}},
}


def all_ion_forms() -> dict:
    """Every ion form any module may be handed, both polarities."""
    return {**POSITIVE_ADDUCTS, **EXTRA_POSITIVE_FORMS, **NEGATIVE_ADDUCTS}


def neutral_mass(mz: float, spec: dict) -> float:
    return (mz * spec["z"] - spec["shift"]) / spec.get("n", 1)


def ion_mz(neutral: float, spec: dict) -> float:
    return (spec.get("n", 1) * neutral + spec["shift"]) / spec["z"]


@dataclass
class AdductCandidate:
    adduct: str
    charge: int
    neutral_mass: float
    corroborating_ions: list[dict] = field(default_factory=list)
    score: float = 0.0

    def to_dict(self) -> dict:
        return {
            "adduct": self.adduct,
            "charge": self.charge,
            "neutral_mass": round(self.neutral_mass, 5),
            "corroborating_ions": self.corroborating_ions,
            "score": self.score,
        }


@dataclass
class IonFormAssessment:
    available: bool
    reason: Optional[str] = None
    ms1_scan: Optional[int] = None
    ms1_rt_seconds: Optional[float] = None
    rt_delta_seconds: Optional[float] = None
    precursor_mz: Optional[float] = None
    observed_isotope_spacing: Optional[float] = None
    inferred_charge: Optional[int] = None
    charge_source: Optional[str] = None
    isotope_peaks: list[dict] = field(default_factory=list)
    candidates: list[AdductCandidate] = field(default_factory=list)
    best: Optional[AdductCandidate] = None
    confidence: str = "unresolved"

    def to_dict(self) -> dict:
        return {
            "available": self.available,
            "reason": self.reason,
            "ms1_scan": self.ms1_scan,
            "ms1_rt_seconds": self.ms1_rt_seconds,
            "rt_delta_seconds": self.rt_delta_seconds,
            "precursor_mz": self.precursor_mz,
            "observed_isotope_spacing": self.observed_isotope_spacing,
            "inferred_charge": self.inferred_charge,
            "charge_source": self.charge_source,
            "isotope_peaks": self.isotope_peaks,
            "candidates": [c.to_dict() for c in self.candidates],
            "best": self.best.to_dict() if self.best else None,
            "confidence": self.confidence,
        }


def nearest_ms1(ms1_spectra: Sequence[Spectrum], rt_seconds: Optional[float],
                scan: Optional[int] = None) -> Optional[Spectrum]:
    """The MS1 scan acquired closest to (and preferentially before) the MS2.

    DDA acquires the MS1 survey first, so the preceding MS1 is the one the
    precursor was actually selected from.
    """
    if not ms1_spectra:
        return None

    if rt_seconds is None:
        if scan is None:
            return None
        preceding = [s for s in ms1_spectra if s.scan is not None and s.scan < scan]
        return max(preceding, key=lambda s: s.scan) if preceding else None

    preceding = [s for s in ms1_spectra if s.rt_seconds is not None and s.rt_seconds <= rt_seconds]
    pool = preceding or [s for s in ms1_spectra if s.rt_seconds is not None]
    if not pool:
        return None
    return min(pool, key=lambda s: abs((s.rt_seconds or 0.0) - rt_seconds))


def isotope_envelope(ms1: Spectrum, precursor_mz: float,
                     mz_tolerance: float = 0.01,
                     window: float = 3.5,
                     min_relative_intensity: float = 0.005) -> list[dict]:
    """Peaks around the precursor that could be part of its isotope envelope."""
    mask = (ms1.mz > precursor_mz - mz_tolerance) & (ms1.mz < precursor_mz + window)
    mzs, intensities = ms1.mz[mask], ms1.intensity[mask]
    if mzs.size == 0:
        return []

    threshold = intensities.max() * min_relative_intensity
    keep = intensities >= threshold
    return [
        {"mz": float(m), "intensity": float(i), "delta_from_precursor": round(float(m - precursor_mz), 5)}
        for m, i in zip(mzs[keep], intensities[keep])
    ]


def infer_charge(envelope: list[dict], precursor_mz: float,
                 mz_tolerance: float = 0.01) -> tuple[Optional[int], Optional[float], str]:
    """Charge from isotope spacing, or (None, None, reason) if undeterminable.

    Looks for the M+1 peak at `ISOTOPE_SPACING / z` above the monoisotopic peak
    for z in 1..3, and returns the charge whose predicted spacing best matches.
    """
    if not envelope:
        return None, None, "no MS1 peaks found around the precursor"

    above = sorted(
        (p for p in envelope if p["delta_from_precursor"] > mz_tolerance),
        key=lambda p: p["delta_from_precursor"],
    )
    if not above:
        return None, None, "no isotope peak above the precursor -- envelope too sparse to assign charge"

    best_charge = None
    best_error = None
    best_spacing = None
    for charge in (1, 2, 3):
        expected = ISOTOPE_SPACING / charge
        for peak in above:
            error = abs(peak["delta_from_precursor"] - expected)
            if error <= mz_tolerance and (best_error is None or error < best_error):
                best_charge, best_error, best_spacing = charge, error, peak["delta_from_precursor"]

    if best_charge is None:
        return (
            None,
            above[0]["delta_from_precursor"],
            "nearest peak above the precursor is at "
            f"+{above[0]['delta_from_precursor']:.4f} Da, which matches no 1+/2+/3+ isotope spacing",
        )

    return best_charge, best_spacing, f"isotope spacing {best_spacing:.4f} Da"


def candidate_adducts(ms1: Spectrum, precursor_mz: float, charge: Optional[int],
                      polarity: Optional[str], mz_tolerance: float = 0.01) -> list[AdductCandidate]:
    """Enumerate adduct assignments and score them by MS1 corroboration.

    The real discriminator is whether the *other* adducts of the same neutral
    mass are also present in the MS1 scan: seeing [M+H]+ and [M+Na]+ 21.98 Da
    apart is strong evidence for both, whereas a lone ion is compatible with any
    adduct and must be reported as such.
    """
    if polarity == "negative":
        table = NEGATIVE_ADDUCTS
    elif polarity == "positive":
        table = POSITIVE_ADDUCTS
    else:
        table = {**POSITIVE_ADDUCTS, **NEGATIVE_ADDUCTS}

    candidates: list[AdductCandidate] = []
    for name, spec in table.items():
        if charge is not None and spec["z"] != charge:
            continue

        # The shift already accounts for every added/removed atom, so
        # m/z = (n M + shift) / z  =>  M = (m/z * z - shift) / n.
        neutral = neutral_mass(precursor_mz, spec)

        corroborating = []
        for other_name, other_spec in table.items():
            if other_name == name:
                continue
            other_mz = ion_mz(neutral, other_spec)
            hit = _find_peak(ms1, other_mz, mz_tolerance)
            if hit is not None:
                corroborating.append({
                    "adduct": other_name,
                    "expected_mz": round(other_mz, 5),
                    "observed_mz": round(hit[0], 5),
                    "intensity": hit[1],
                })

        # A dimer whose monomer ions are all absent is not corroborated: [2M+H]+ / [2M+Na]+
        # 21.98 Da apart mirror [M+H]+ / [M+Na]+ exactly, so carrier partners alone cannot
        # separate the two readings.
        score = float(len(corroborating))
        if spec.get("n", 1) == 2 and not any(table[c["adduct"]].get("n", 1) == 1 for c in corroborating):
            score = 0.0

        candidates.append(AdductCandidate(
            adduct=name,
            charge=spec["z"],
            neutral_mass=neutral,
            corroborating_ions=corroborating,
            score=score,
        ))

    candidates.sort(key=lambda c: (-c.score, c.adduct != "[M+H]+", c.adduct != "[M-H]-"))
    return candidates


def _find_peak(spectrum: Spectrum, target_mz: float, tolerance: float):
    mask = (spectrum.mz > target_mz - tolerance) & (spectrum.mz < target_mz + tolerance)
    if not mask.any():
        return None
    mzs, intensities = spectrum.mz[mask], spectrum.intensity[mask]
    idx = int(np.argmax(intensities))
    return float(mzs[idx]), float(intensities[idx])


find_peak = _find_peak  # public alias for other modules (adduct_context)


def assess_ion_form(ms2: Spectrum, ms1_spectra: Sequence[Spectrum],
                    mz_tolerance: float = 0.01) -> IonFormAssessment:
    """Full ion-form assessment for one MS2 scan."""
    if ms2.precursor_mz is None:
        return IonFormAssessment(
            available=False,
            reason="the MS2 scan carries no precursor m/z, so no ion form can be assigned",
        )

    ms1 = nearest_ms1(ms1_spectra, ms2.rt_seconds, ms2.scan)
    if ms1 is None:
        return IonFormAssessment(
            available=False,
            reason="no MS1 scan available -- ion form cannot be determined from this input",
            precursor_mz=ms2.precursor_mz,
        )

    assessment = IonFormAssessment(
        available=True,
        ms1_scan=ms1.scan,
        ms1_rt_seconds=ms1.rt_seconds,
        rt_delta_seconds=(
            None if (ms1.rt_seconds is None or ms2.rt_seconds is None)
            else round(ms2.rt_seconds - ms1.rt_seconds, 4)
        ),
        precursor_mz=ms2.precursor_mz,
    )

    envelope = isotope_envelope(ms1, ms2.precursor_mz, mz_tolerance=mz_tolerance)
    assessment.isotope_peaks = envelope

    charge, spacing, charge_reason = infer_charge(envelope, ms2.precursor_mz, mz_tolerance)
    assessment.observed_isotope_spacing = spacing

    if charge is None and ms2.precursor_charge:
        # Fall back to the charge the instrument recorded, but say where it came from.
        charge = ms2.precursor_charge
        charge_reason = f"from the mzML `charge state` field ({charge_reason})"

    assessment.inferred_charge = charge
    assessment.charge_source = charge_reason

    polarity = ms2.polarity or ms1.polarity
    assessment.candidates = candidate_adducts(
        ms1, ms2.precursor_mz, charge, polarity, mz_tolerance
    )

    if not assessment.candidates:
        assessment.confidence = "unresolved"
        assessment.reason = "no adduct in the table is compatible with the inferred charge"
        return assessment

    top = assessment.candidates[0]
    runners_up = [c for c in assessment.candidates[1:] if c.score == top.score]

    if top.score > 0 and not runners_up:
        assessment.best = top
        assessment.confidence = "probable"
    elif charge is not None and len(assessment.candidates) == 1:
        assessment.best = top
        assessment.confidence = "tentative"
    else:
        # Several adducts remain equally consistent -- report them all, pick none.
        assessment.best = None
        assessment.confidence = "unresolved"
        assessment.reason = (
            "no adduct is distinguishable from the MS1 evidence: "
            + ", ".join(c.adduct for c in [top] + runners_up)
            + " are all consistent with the observed ion"
        )

    return assessment


def coeluting_ms2(ms2_spectra: Sequence[Spectrum], target: Spectrum,
                  rt_window_seconds: float = 10.0,
                  precursor_tolerance: float = 0.01) -> dict:
    """Other MS2 scans acquired at effectively the same retention time.

    Split into two groups because they mean different things:
      * same precursor -> replicate / different collision energy, usable as
        corroborating evidence for the same ion;
      * different precursor -> what else was co-isolated in that window, which is
        the thing to check when a spectrum looks chimeric.
    """
    if target.rt_seconds is None:
        return {
            "available": False,
            "reason": "the target scan has no retention time",
            "same_precursor": [],
            "other_precursors": [],
        }

    same, other = [], []
    for spectrum in ms2_spectra:
        if spectrum.scan == target.scan or spectrum.rt_seconds is None:
            continue
        if abs(spectrum.rt_seconds - target.rt_seconds) > rt_window_seconds:
            continue

        entry = {
            "scan": spectrum.scan,
            "rt_seconds": round(spectrum.rt_seconds, 4),
            "precursor_mz": spectrum.precursor_mz,
            "collision_energy": spectrum.collision_energy,
            "n_peaks": int(spectrum.mz.size),
        }
        if (spectrum.precursor_mz is not None and target.precursor_mz is not None
                and abs(spectrum.precursor_mz - target.precursor_mz) <= precursor_tolerance):
            same.append(entry)
        else:
            other.append(entry)

    return {
        "available": True,
        "rt_window_seconds": rt_window_seconds,
        "same_precursor": sorted(same, key=lambda e: e["scan"] or 0),
        "other_precursors": sorted(other, key=lambda e: e["scan"] or 0),
    }
