"""The per-scan context cache written by extract_context.py.

    context_<scan>.json   metadata, picked XIC peaks, run facts, same-precursor MS2 list
    context_<scan>.npz    peak arrays (target MS2, the MS1/MS2 scans the pre-pass needs)
                          and the whole-run XIC traces

Every later script (annotate_spectrum.py --context, formula_table.py, plot_spectrum.py,
adduct_context.py --summary, prefill_context.py) reads this cache instead of the mzML,
so the raw file is parsed once per scan.
"""

from __future__ import annotations

import json
import os
from typing import Optional

import numpy as np

from spectrum_io import Spectrum

CACHE_VERSION = 1
_META_FIELDS = ("scan", "ms_level", "precursor_mz", "precursor_charge", "rt_seconds",
                "polarity", "collision_energy", "source")


def cache_paths(out_dir: str, scan: int) -> tuple[str, str]:
    stem = os.path.join(out_dir, f"context_{scan}")
    return stem + ".json", stem + ".npz"


def spectrum_meta(spectrum: Spectrum, key: str) -> dict:
    meta = {field: getattr(spectrum, field) for field in _META_FIELDS}
    meta["key"] = key
    meta["n_peaks"] = int(spectrum.mz.size)
    return meta


def _rebuild(meta: dict, arrays) -> Spectrum:
    key = meta["key"]
    return Spectrum(mz=arrays[f"mz_{key}"], intensity=arrays[f"int_{key}"],
                    **{field: meta.get(field) for field in _META_FIELDS})


def save(json_path: str, npz_path: str, payload: dict, spectra: dict, xic_rt=None, xic_traces=None) -> None:
    """`spectra`: key -> Spectrum. `xic_traces`: list of 1-D arrays aligned with `xic_rt`."""
    arrays = {}
    for key, spectrum in spectra.items():
        arrays[f"mz_{key}"] = spectrum.mz
        arrays[f"int_{key}"] = spectrum.intensity
    if xic_rt is not None:
        arrays["xic_rt_min"] = np.asarray(xic_rt, dtype=float)
        for i, trace in enumerate(xic_traces or []):
            arrays[f"xic_{i}"] = np.asarray(trace, dtype=float)
    np.savez_compressed(npz_path, **arrays)
    payload = {"cache_version": CACHE_VERSION, "npz": os.path.basename(npz_path), **payload}
    with open(json_path, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=1)


class ContextCache:
    """Loaded cache: `.meta` (the JSON) plus Spectrum objects rebuilt from the arrays."""

    def __init__(self, json_path: str):
        with open(json_path, "r", encoding="utf-8") as handle:
            self.meta = json.load(handle)
        if self.meta.get("cache_version") != CACHE_VERSION:
            raise ValueError(f"{json_path}: cache version {self.meta.get('cache_version')} "
                             f"!= {CACHE_VERSION}; re-run extract_context.py")
        npz_path = os.path.join(os.path.dirname(os.path.abspath(json_path)), self.meta["npz"])
        with np.load(npz_path) as arrays:
            self._arrays = {k: arrays[k] for k in arrays.files}
        self.path = json_path

    @property
    def target(self) -> Spectrum:
        return _rebuild(self.meta["target"], self._arrays)

    @property
    def ms1_spectra(self) -> list:
        return [_rebuild(m, self._arrays) for m in self.meta["ms1_spectra"]]

    @property
    def ms2_spectra(self) -> list:
        return [_rebuild(m, self._arrays) for m in self.meta["ms2_window"]]

    @property
    def nearest_ms1(self) -> Optional[Spectrum]:
        scan = self.meta.get("nearest_ms1_scan")
        for m in self.meta["ms1_spectra"]:
            if m["scan"] == scan:
                return _rebuild(m, self._arrays)
        return None

    def xic(self, index: int):
        return self._arrays["xic_rt_min"], self._arrays[f"xic_{index}"]
