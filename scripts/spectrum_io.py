"""Spectrum loading for bile-acid MS/MS annotation.

One `Spectrum` dataclass, several loaders (mzML+scan, MGF+scan, plain peak list),
and an MGF writer -- the writer exists because `massql.msql_engine.process_query`
only accepts a file path, so in-memory spectra have to be serialized before the
reference engine can see them.
"""

from __future__ import annotations

import io
import os
import re
from dataclasses import dataclass, field
from typing import Iterator, Optional, Sequence

import numpy as np

_SCAN_ID_RE = re.compile(r"scan=(\d+)")


@dataclass
class Spectrum:
    """A single mass spectrum plus the metadata the annotation rules need."""

    mz: np.ndarray
    intensity: np.ndarray
    scan: Optional[int] = None
    ms_level: int = 2
    precursor_mz: Optional[float] = None
    precursor_charge: Optional[int] = None
    rt_seconds: Optional[float] = None
    polarity: Optional[str] = None  # "positive" | "negative" | None
    collision_energy: Optional[float] = None
    source: str = ""

    def __post_init__(self):
        self.mz = np.asarray(self.mz, dtype=float)
        self.intensity = np.asarray(self.intensity, dtype=float)
        if self.mz.shape != self.intensity.shape:
            raise ValueError(
                f"mz and intensity length mismatch: {self.mz.shape} vs {self.intensity.shape}"
            )
        order = np.argsort(self.mz)
        self.mz = self.mz[order]
        self.intensity = self.intensity[order]

    @property
    def base_peak_intensity(self) -> float:
        return float(self.intensity.max()) if self.intensity.size else 0.0

    @property
    def total_ion_current(self) -> float:
        return float(self.intensity.sum()) if self.intensity.size else 0.0

    def summary(self) -> dict:
        return {
            "source": self.source,
            "scan": self.scan,
            "ms_level": self.ms_level,
            "precursor_mz": self.precursor_mz,
            "precursor_charge": self.precursor_charge,
            "rt_seconds": self.rt_seconds,
            "rt_minutes": None if self.rt_seconds is None else round(self.rt_seconds / 60.0, 4),
            "polarity": self.polarity,
            "collision_energy": self.collision_energy,
            "n_peaks": int(self.mz.size),
            "base_peak_mz": float(self.mz[int(np.argmax(self.intensity))]) if self.mz.size else None,
            "base_peak_intensity": self.base_peak_intensity,
        }


# --------------------------------------------------------------------------
# mzML
# --------------------------------------------------------------------------

def _mzml_polarity(spec: dict) -> Optional[str]:
    if "positive scan" in spec:
        return "positive"
    if "negative scan" in spec:
        return "negative"
    return None


def _mzml_scan_number(spec: dict, fallback_index: int) -> int:
    """Scan number from the spectrum `id`, falling back to 1-based index.

    Most converters emit `controllerType=0 controllerNumber=1 scan=1234`. Some
    vendors do not; for those the 1-based position in the file is the accepted
    convention and is what MGF exporters use.
    """
    match = _SCAN_ID_RE.search(spec.get("id", ""))
    if match:
        return int(match.group(1))
    if "index" in spec:
        return int(spec["index"]) + 1
    return fallback_index


def _mzml_to_spectrum(spec: dict, path: str, fallback_index: int) -> Spectrum:
    ms_level = int(spec.get("ms level", 1))

    rt = None
    scan_list = spec.get("scanList", {}).get("scan", [])
    if scan_list:
        rt_q = scan_list[0].get("scan start time")
        if rt_q is not None:
            # pyteomics returns a unitfloat; unit_info is "minute" or "second".
            unit = getattr(rt_q, "unit_info", "minute")
            rt = float(rt_q) * (60.0 if unit and unit.startswith("min") else 1.0)

    precursor_mz = None
    precursor_charge = None
    collision_energy = None
    precursors = spec.get("precursorList", {}).get("precursor", [])
    if precursors:
        ions = precursors[0].get("selectedIonList", {}).get("selectedIon", [])
        if ions:
            if "selected ion m/z" in ions[0]:
                precursor_mz = float(ions[0]["selected ion m/z"])
            if "charge state" in ions[0]:
                precursor_charge = int(ions[0]["charge state"])
        activation = precursors[0].get("activation", {})
        if "collision energy" in activation:
            collision_energy = float(activation["collision energy"])

    return Spectrum(
        mz=spec.get("m/z array", np.array([])),
        intensity=spec.get("intensity array", np.array([])),
        scan=_mzml_scan_number(spec, fallback_index),
        ms_level=ms_level,
        precursor_mz=precursor_mz,
        precursor_charge=precursor_charge,
        rt_seconds=rt,
        polarity=_mzml_polarity(spec),
        collision_energy=collision_energy,
        source=f"{path} (mzML)",
    )


def iter_mzml(path: str, ms_level: Optional[int] = None) -> Iterator[Spectrum]:
    """Yield every spectrum in an mzML, optionally restricted to one MS level."""
    from pyteomics import mzml

    with mzml.read(path, use_index=False) as reader:
        for i, spec in enumerate(reader, start=1):
            if ms_level is not None and int(spec.get("ms level", 1)) != ms_level:
                continue
            yield _mzml_to_spectrum(spec, path, i)


class IndexedMzml:
    """Random access to an mzML through pyteomics' byte-offset index.

    Opening builds (or reads) the offset index only -- no spectrum is parsed until it is
    asked for -- so fetching one scan costs one parse instead of a whole-file read.
    Scan numbers come from the spectrum `id` (scan=NNNN), falling back to the 1-based
    position in the file, exactly as `iter_mzml` numbers them.
    """

    def __init__(self, path: str):
        from pyteomics import mzml

        self.path = path
        self._reader = mzml.MzML(path, use_index=True)
        self.ids = list(self._reader.index["spectrum"].keys())
        self._pos_by_scan: dict[int, int] = {}
        for pos, spec_id in enumerate(self.ids):
            match = _SCAN_ID_RE.search(spec_id)
            self._pos_by_scan[int(match.group(1)) if match else pos + 1] = pos
        self.n_parsed = 0  # how many spectra were actually decoded (tests use this)

    def close(self) -> None:
        self._reader.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def __len__(self) -> int:
        return len(self.ids)

    def position_of(self, scan: int) -> int:
        if scan not in self._pos_by_scan:
            raise KeyError(
                f"scan {scan} not found in {self.path}. "
                "Scan numbers are read from the spectrum `id` (scan=NNNN) and fall back "
                "to the 1-based position in the file when the id has no scan token."
            )
        return self._pos_by_scan[scan]

    def raw_at(self, pos: int) -> dict:
        """The pyteomics dict for one spectrum (isolation window, filter string, ...)."""
        self.n_parsed += 1
        return self._reader.get_by_id(self.ids[pos])

    def at(self, pos: int) -> Spectrum:
        return _mzml_to_spectrum(self.raw_at(pos), self.path, pos + 1)

    def scan(self, scan: int) -> Spectrum:
        return self.at(self.position_of(scan))

    def neighbourhood(self, scan: int, rt_window_seconds: float = 10.0):
        """The target scan plus only what the pre-pass needs around it.

        Returns (target, ms1_spectra, ms2_spectra):
          * ms1_spectra: every MS1 inside +/- the window, plus the nearest MS1 before the
            target (and, if there is none before it, the nearest one after it) -- a superset
            of what `ms1_context.nearest_ms1` can pick, so its choice is unchanged;
          * ms2_spectra: every MS2 inside +/- the window, the target included -- the same
            set `ms1_context.coeluting_ms2` filters a whole-file list down to.
        """
        pos = self.position_of(scan)
        target = self.at(pos)
        ms1, ms2 = [], [target] if target.ms_level == 2 else []
        rt0 = target.rt_seconds

        def inside(s):
            return rt0 is not None and s.rt_seconds is not None and abs(s.rt_seconds - rt0) <= rt_window_seconds

        found_before = False
        for p in range(pos - 1, -1, -1):
            s = self.at(p)
            if s.ms_level == 1:
                if not found_before or inside(s):
                    ms1.append(s)
                found_before = True
            elif s.ms_level == 2 and inside(s):
                ms2.append(s)
            if found_before and not inside(s):
                break
        found_after = False
        for p in range(pos + 1, len(self.ids)):
            s = self.at(p)
            if s.ms_level == 1 and (inside(s) or not (found_before or found_after)):
                ms1.append(s)
                found_after = True
            elif s.ms_level == 2 and inside(s):
                ms2.append(s)
            if not inside(s) and (found_before or found_after):
                break
        ms1.sort(key=lambda s: s.scan or 0)
        ms2.sort(key=lambda s: s.scan or 0)
        return target, ms1, ms2


def load_mzml_scan(path: str, scan: int) -> Spectrum:
    """Load one scan by scan number, through the index (the file is not read in full).

    Raises rather than guessing if the requested scan is not present -- silently
    returning a neighbouring scan would attach a real annotation to the wrong ion.
    """
    with IndexedMzml(path) as reader:
        return reader.scan(scan)


# --------------------------------------------------------------------------
# MGF
# --------------------------------------------------------------------------

def _mgf_to_spectrum(entry: dict, path: str, fallback_index: int) -> Spectrum:
    params = entry.get("params", {})

    precursor_mz = None
    pepmass = params.get("pepmass")
    if pepmass is not None:
        precursor_mz = float(pepmass[0] if isinstance(pepmass, (tuple, list)) else pepmass)

    charge = params.get("charge")
    precursor_charge = None
    polarity = None
    if charge:
        c = charge[0] if isinstance(charge, list) else charge
        try:
            precursor_charge = int(c)
            polarity = "positive" if precursor_charge > 0 else "negative"
            precursor_charge = abs(precursor_charge)
        except (TypeError, ValueError):
            precursor_charge = None

    scan = params.get("scans")
    try:
        scan = int(scan)
    except (TypeError, ValueError):
        scan = fallback_index

    rt = params.get("rtinseconds")

    return Spectrum(
        mz=entry.get("m/z array", np.array([])),
        intensity=entry.get("intensity array", np.array([])),
        scan=scan,
        ms_level=2,
        precursor_mz=precursor_mz,
        precursor_charge=precursor_charge,
        rt_seconds=None if rt is None else float(rt),
        polarity=polarity,
        source=f"{path} (MGF)",
    )


def iter_mgf(path: str) -> Iterator[Spectrum]:
    from pyteomics import mgf

    with mgf.read(path, use_index=False) as reader:
        for i, entry in enumerate(reader, start=1):
            yield _mgf_to_spectrum(entry, path, i)


def load_mgf_scan(path: str, scan: int) -> Spectrum:
    for spectrum in iter_mgf(path):
        if spectrum.scan == scan:
            return spectrum
    raise KeyError(f"scan {scan} not found in {path}")


# --------------------------------------------------------------------------
# Plain peak lists (the skill's original input contract)
# --------------------------------------------------------------------------

_META_RE = re.compile(
    r"^\s*(?:#\s*)?(pepmass|precursor(?:_?mz)?|parent(?:_?mass)?|charge|rtinseconds|"
    r"collision_?energy|ms_?level|polarity|ionmode)\s*[=:\t]\s*(.+?)\s*$",
    re.IGNORECASE,
)


def load_peaklist(source: str, precursor_mz: Optional[float] = None,
                  polarity: Optional[str] = None) -> Spectrum:
    """Parse a two-column m/z + intensity list from a file path or a raw string.

    Tolerates headers, comments, comma/tab/whitespace separators, and inline
    metadata lines such as `PEPMASS=391.2843` or `precursor: 391.2843`.
    """
    if os.path.exists(source):
        with open(source, "r", encoding="utf-8-sig") as handle:
            text = handle.read()
        origin = f"{source} (peak list)"
    else:
        text = source
        origin = "inline peak list"

    mzs: list[float] = []
    intensities: list[float] = []
    meta: dict[str, str] = {}

    for raw_line in io.StringIO(text):
        line = raw_line.strip()
        if not line:
            continue

        meta_match = _META_RE.match(line)
        if meta_match:
            meta[meta_match.group(1).lower()] = meta_match.group(2)
            continue

        parts = [p for p in re.split(r"[,;\t ]+", line) if p]
        if len(parts) < 2:
            continue
        try:
            mz_val = float(parts[0])
            intensity_val = float(parts[1])
        except ValueError:
            continue  # header row or free text
        mzs.append(mz_val)
        intensities.append(intensity_val)

    if not mzs:
        raise ValueError(f"no m/z + intensity pairs could be parsed from {origin}")

    def _first_float(*keys) -> Optional[float]:
        for key in keys:
            if key in meta:
                token = re.split(r"[,;\s]+", meta[key].strip())[0]
                try:
                    return float(token)
                except ValueError:
                    return None
        return None

    if precursor_mz is None:
        precursor_mz = _first_float("pepmass", "precursor", "precursor_mz",
                                    "precursormz", "parent", "parent_mass")

    if polarity is None:
        raw_polarity = meta.get("polarity") or meta.get("ionmode")
        if raw_polarity:
            lowered = raw_polarity.strip().lower()
            if lowered.startswith("pos") or lowered == "+":
                polarity = "positive"
            elif lowered.startswith("neg") or lowered == "-":
                polarity = "negative"

    return Spectrum(
        mz=np.array(mzs),
        intensity=np.array(intensities),
        scan=None,
        ms_level=2,
        precursor_mz=precursor_mz,
        collision_energy=_first_float("collision_energy", "collisionenergy"),
        polarity=polarity,
        source=origin,
    )


# --------------------------------------------------------------------------
# MGF writing (for the massql reference engine)
# --------------------------------------------------------------------------

def write_mgf(spectra: Sequence[Spectrum], path: str) -> str:
    """Write spectra to an MGF, preserving scan numbers.

    massql keys everything on SCANS, so the scan number written here is the scan
    number that comes back in its results. Spectra with no scan number are given
    a 1-based sequential one.
    """
    with open(path, "w", encoding="utf-8") as handle:
        for i, spectrum in enumerate(spectra, start=1):
            scan = spectrum.scan if spectrum.scan is not None else i
            handle.write("BEGIN IONS\n")
            handle.write(f"SCANS={scan}\n")
            handle.write(f"TITLE=scan={scan}\n")
            precursor = spectrum.precursor_mz
            if precursor is None:
                # massql requires a PEPMASS; 0.0 makes the absence explicit and
                # makes any MS2PREC-dependent query fail rather than match noise.
                precursor = 0.0
            handle.write(f"PEPMASS={precursor}\n")
            charge = spectrum.precursor_charge or 1
            sign = "-" if spectrum.polarity == "negative" else "+"
            handle.write(f"CHARGE={charge}{sign}\n")
            if spectrum.rt_seconds is not None:
                handle.write(f"RTINSECONDS={spectrum.rt_seconds}\n")
            for mz_val, intensity_val in zip(spectrum.mz, spectrum.intensity):
                handle.write(f"{mz_val:.6f} {intensity_val:.6f}\n")
            handle.write("END IONS\n\n")
    return path
