#!/usr/bin/env python3
"""Read the input ONCE for one MS2 spectrum and cache everything the later steps need.

    python3 extract_context.py --mzml run.mzML --scan 5499 --out-dir out/
    python3 extract_context.py --mgf features.mgf --scan 12 --out-dir out/
    python3 extract_context.py --peaks spectrum.tsv --precursor 516.2985 --out-dir out/

Every input gets the same cache, so the whole fast path -- annotate_spectrum.py --context,
formula_table.py, plot_spectrum.py, prefill_context.py and the PDF -- runs for an MGF entry or
a bare peak list exactly as for an mzML scan. What an input does not carry is recorded as
unavailable, never filled in: an MGF or peak list has no MS1 (so the ion form comes from the
Step 0 screen or is assumed, and there is no ³⁴S check), no chromatograms (Section 8 says so),
and no run facts. A peak list without a precursor label uses its highest m/z peak, and says so.

For an mzML the cache holds:

Writes out/context_<scan>.json and out/context_<scan>.npz holding:

  * the target MS2 peak list, the MS1 scan(s) nearest it and every MS2 within +/- the
    co-elution window (the exact inputs annotate_spectrum.py uses);
  * the MS1 scan nearest the precursor, as peaks;
  * whole-run extracted-ion chromatograms (+/- 5 ppm) for [M+H]+, [M+NH4]+, [M+Na]+,
    [M+K]+ and [M+H-H2O]+, with picked peaks (RT, height). M comes from the measured ion
    form when the MS1 settles it, otherwise [M+H]+ is assumed and the cache says so;
  * the run length, instrument model, isolation window, scan filter string, and every
    other MS2 on the same precursor anywhere in the run.

The target and its neighbourhood are fetched through the mzML index; the XICs and the
same-precursor list come from one sequential pass. After this, nothing re-reads the mzML:
annotate_spectrum.py --context, formula_table.py, plot_spectrum.py, adduct_context.py
--summary and prefill_context.py all read the cache.
"""

from __future__ import annotations

import argparse
import datetime as dt
import os
import re
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import context_cache
import core_loss_screen
import ms1_context
import spectrum_io

XIC_PPM = 5.0
SAME_PRECURSOR_TOL = 0.01          # Da, as ms1_context.coeluting_ms2
XIC_ADDUCTS_POS = ("[M+H]+", "[M+NH4]+", "[M+Na]+", "[M+K]+", "[M+H-H2O]+")
XIC_ADDUCTS_NEG = ("[M-H]-", "[M+Cl]-", "[M+HCOO]-")


# --------------------------------------------------------------------------- header facts

def header_facts(path: str, max_bytes: int = 400_000) -> dict:
    """Instrument model and software from the mzML header (regex over the first bytes only)."""
    with open(path, "rb") as handle:
        head = handle.read(max_bytes).decode("utf-8", "replace")
    head = head.split("<run", 1)[0]
    facts = {"instrument_model": None, "software": None}
    # The instrument model is the first cvParam of the CommonInstrumentParams group or of the
    # first instrumentConfiguration, as written by msconvert / ThermoRawFileParser.
    for block_re in (r'<referenceableParamGroup[^>]*id="CommonInstrumentParams"[^>]*>(.*?)</referenceableParamGroup>',
                     r"<instrumentConfiguration\b[^>]*>(.*?)</instrumentConfiguration>"):
        block = re.search(block_re, head, re.S)
        if block:
            names = re.findall(r'<cvParam[^>]*name="([^"]+)"', block.group(1))
            names = [n for n in names if "serial" not in n.lower()]
            if names:
                facts["instrument_model"] = names[0]
                break
    software = re.findall(r'<software\b[^>]*id="([^"]+)"[^>]*version="([^"]+)"', head)
    if software:
        facts["software"] = "; ".join(f"{sid} {ver}" for sid, ver in software)
    return facts


def _isolation_and_filter(raw: dict) -> tuple[dict, str | None]:
    iso = {}
    precursors = raw.get("precursorList", {}).get("precursor", [])
    if precursors:
        window = precursors[0].get("isolationWindow", {})
        for key, label in (("isolation window target m/z", "target_mz"),
                           ("isolation window lower offset", "lower_offset"),
                           ("isolation window upper offset", "upper_offset")):
            if key in window:
                iso[label] = float(window[key])
    scans = raw.get("scanList", {}).get("scan", [])
    filter_string = scans[0].get("filter string") if scans else None
    return iso, filter_string


# --------------------------------------------------------------------------- XIC peaks

def pick_peaks(rt_min: np.ndarray, y: np.ndarray, rel_floor: float = 0.02,
               min_sep_min: float = 0.1, max_peaks: int = 8) -> list:
    """Apexes of a chromatogram: local maxima of a 3-point smoothed trace, at least
    `rel_floor` x the trace maximum, merged when closer than `min_sep_min`. Heights are raw
    apex intensities. Returned in RT order (the tallest `max_peaks` kept)."""
    if y.size == 0 or not np.any(y > 0):
        return []
    smooth = np.convolve(y, np.ones(3) / 3.0, mode="same") if y.size >= 3 else y.copy()
    floor = rel_floor * float(y.max())
    cand = []
    for i in range(y.size):
        left = smooth[i - 1] if i > 0 else -np.inf
        right = smooth[i + 1] if i + 1 < y.size else -np.inf
        if smooth[i] >= left and smooth[i] > right and smooth[i] > 0:
            lo, hi = max(0, i - 2), min(y.size, i + 3)
            j = lo + int(np.argmax(y[lo:hi]))
            if y[j] >= floor:
                cand.append((float(rt_min[j]), float(y[j])))
    cand.sort(key=lambda p: -p[1])
    kept = []
    for rt, h in cand:
        if all(abs(rt - k[0]) >= min_sep_min for k in kept):
            kept.append((rt, h))
    kept = kept[:max_peaks]
    return [{"rt_min": round(rt, 3), "height": h} for rt, h in sorted(kept)]


def _xic_value(mz: np.ndarray, inten: np.ndarray, target: float, ppm: float) -> float:
    tol = target * ppm / 1e6
    lo, hi = np.searchsorted(mz, target - tol), np.searchsorted(mz, target + tol, side="right")
    return float(inten[lo:hi].sum()) if hi > lo else 0.0


# --------------------------------------------------------------------------- main work

def _utc_now() -> str:
    return dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _basis(target, ion_form, nearest) -> dict:
    """M for the XICs and the formula table: the measured ion form, else the Step 0 choice, else
    the [M+H]+ / [M-H]- fallback, with `source` saying which."""
    if target.polarity == "negative":
        table, labels = ms1_context.NEGATIVE_ADDUCTS, XIC_ADDUCTS_NEG
    else:
        table, labels = ms1_context.POSITIVE_ADDUCTS, XIC_ADDUCTS_POS
    step0 = core_loss_screen.rank_ion_forms(target, nearest, target.polarity)
    if ion_form.available and ion_form.best is not None:
        return {"adduct": ion_form.best.adduct, "source": "measured (MS1 ion-form assessment)",
                "neutral_mass": ion_form.best.neutral_mass}
    if step0["chosen"] is not None:
        # Step 0 A: the single form whose neutral mass fits a bile acid (tentative, MS2 evidence).
        spec = ms1_context.all_ion_forms()[step0["chosen"]]
        return {"adduct": step0["chosen"], "source": f"Step 0 ion-form screen ({step0['reason']}; tentative)",
                "neutral_mass": ms1_context.neutral_mass(target.precursor_mz, spec)}
    assumed = labels[0]
    return {"adduct": assumed, "source": f"assumed (ion form not resolved from MS1; Step 0: {step0['reason']})",
            "neutral_mass": ms1_context.neutral_mass(target.precursor_mz, table[assumed])}


def extract(mzml_path: str, scan: int, out_dir: str, rt_window_seconds: float = 10.0,
            started_at: str | None = None) -> dict:
    """`started_at` (UTC ISO) is when the annotation began; default: now. The report's run time
    is measured from it."""
    started_at = started_at or _utc_now()
    timings = {}
    t0 = time.perf_counter()
    with spectrum_io.IndexedMzml(mzml_path) as reader:
        pos = reader.position_of(scan)
        raw_target = reader.raw_at(pos)
        target, ms1_list, ms2_list = reader.neighbourhood(scan, rt_window_seconds)
        n_random = reader.n_parsed
    if target.ms_level != 2:
        raise ValueError(f"scan {scan} is an MS{target.ms_level} scan; an MS2 scan is required")
    timings["indexed_lookup_s"] = round(time.perf_counter() - t0, 3)

    isolation, filter_string = _isolation_and_filter(raw_target)
    ion_form = ms1_context.assess_ion_form(target, ms1_list)
    nearest = ms1_context.nearest_ms1(ms1_list, target.rt_seconds, target.scan)

    if target.polarity == "negative":
        table, labels = ms1_context.NEGATIVE_ADDUCTS, XIC_ADDUCTS_NEG
    else:
        table, labels = ms1_context.POSITIVE_ADDUCTS, XIC_ADDUCTS_POS
    basis = _basis(target, ion_form, nearest)
    xic_targets = [{"label": lab, "mz": ms1_context.ion_mz(basis["neutral_mass"], table[lab])}
                   for lab in labels]

    # ---- one sequential pass: XICs, same-precursor MS2, run length, counts ------------
    t1 = time.perf_counter()
    from pyteomics import mzml

    rts, traces = [], [[] for _ in xic_targets]
    same_precursor, n_ms1, n_ms2, rt_max = [], 0, 0, 0.0
    with mzml.read(mzml_path, use_index=False) as stream:
        for i, raw in enumerate(stream, start=1):
            level = int(raw.get("ms level", 1))
            spec = spectrum_io._mzml_to_spectrum(raw, mzml_path, i)
            if spec.rt_seconds is not None:
                rt_max = max(rt_max, spec.rt_seconds)
            if level == 1:
                n_ms1 += 1
                rts.append((spec.rt_seconds or 0.0) / 60.0)
                for k, xt in enumerate(xic_targets):
                    traces[k].append(_xic_value(spec.mz, spec.intensity, xt["mz"], XIC_PPM))
            elif level == 2:
                n_ms2 += 1
                if (spec.scan != scan and spec.precursor_mz is not None
                        and abs(spec.precursor_mz - target.precursor_mz) <= SAME_PRECURSOR_TOL):
                    same_precursor.append({
                        "scan": spec.scan,
                        "rt_min": None if spec.rt_seconds is None else round(spec.rt_seconds / 60, 3),
                        "precursor_mz": round(spec.precursor_mz, 5),
                        "collision_energy": spec.collision_energy, "n_peaks": int(spec.mz.size),
                        "base_peak_mz": spec.summary()["base_peak_mz"],
                    })
    timings["sequential_pass_s"] = round(time.perf_counter() - t1, 3)

    rt_arr = np.asarray(rts)
    trace_arrs = [np.asarray(t) for t in traces]
    xic = []
    for k, xt in enumerate(xic_targets):
        xic.append({"label": xt["label"], "mz": round(xt["mz"], 5), "index": k,
                    "is_precursor_form": xt["label"] == basis["adduct"],
                    "peaks": pick_peaks(rt_arr, trace_arrs[k]),
                    "max_height": float(trace_arrs[k].max()) if trace_arrs[k].size else 0.0})

    # ---- write the cache -----------------------------------------------------------------
    spectra = {}
    def key_for(s, prefix):
        k = f"{prefix}{s.scan}"
        spectra[k] = s
        return context_cache.spectrum_meta(s, k)

    payload = {
        "input": "mzml",
        "source_file": os.path.basename(mzml_path),
        "source_path": os.path.abspath(mzml_path),
        "started_at": started_at,
        "scan": scan,
        "rt_window_seconds": rt_window_seconds,
        "target": key_for(target, "t"),
        "ms1_spectra": [key_for(s, "a") for s in ms1_list],
        "ms2_window": [key_for(s, "b") for s in ms2_list],
        "nearest_ms1_scan": nearest.scan if nearest is not None else None,
        "run": {"length_min": round(rt_max / 60.0, 3), "n_spectra": n_ms1 + n_ms2,
                "n_ms1": n_ms1, "n_ms2": n_ms2, **header_facts(mzml_path)},
        "isolation_window": isolation,
        "filter_string": filter_string,
        "ion_form": ion_form.to_dict(),
        "xic_basis": {**basis, "neutral_mass": round(basis["neutral_mass"], 5)},
        "xic": {"tolerance_ppm": XIC_PPM, "traces": xic},
        "same_precursor_ms2": same_precursor,
        "timings": {**timings, "spectra_parsed_by_index": n_random},
    }
    os.makedirs(out_dir, exist_ok=True)
    json_path, npz_path = context_cache.cache_paths(out_dir, scan)
    context_cache.save(json_path, npz_path, payload, spectra, rt_arr, trace_arrs)
    return {"json": json_path, "npz": npz_path, **payload["timings"]}


INPUT_LABELS = {"mzml": "mzML", "mgf": "MGF entry", "peaks": "peak list"}


def extract_spectrum(target, input_kind: str, source_file: str, source_path: str | None, out_dir: str,
                     others=(), rt_window_seconds: float = 10.0, started_at: str | None = None) -> dict:
    """The cache for an input without MS1 (an MGF entry or a bare peak list).

    `others` are the other spectra of the same file (MGF): the ones inside the co-elution window
    become ms2_window, the ones on the same precursor anywhere in the file same_precursor_ms2.
    Everything the input cannot provide is stored as unavailable with the reason."""
    started_at = started_at or _utc_now()
    label = INPUT_LABELS[input_kind]
    if target.scan is None:
        target.scan = 1
    if target.mz.size == 0:
        raise ValueError(f"the {label} has no peaks")
    precursor_source = "labelled in the input"
    if target.precursor_mz is None:
        target.precursor_mz = float(target.mz.max())
        precursor_source = ("highest m/z peak (no precursor label in the input) -- an assumption; "
                            "give --precursor if it is known")
    ion_form = ms1_context.IonFormAssessment(
        available=False, precursor_mz=target.precursor_mz,
        reason=f"no MS1 data in this input ({label}) -- the ion form cannot be measured")
    basis = _basis(target, ion_form, None)

    ms2_list, same_precursor = [], []
    for spec in others:
        if spec.scan == target.scan or spec.ms_level != 2:
            continue
        if (target.rt_seconds is not None and spec.rt_seconds is not None
                and abs(spec.rt_seconds - target.rt_seconds) <= rt_window_seconds):
            ms2_list.append(spec)
        if spec.precursor_mz is not None and abs(spec.precursor_mz - target.precursor_mz) <= SAME_PRECURSOR_TOL:
            same_precursor.append({
                "scan": spec.scan,
                "rt_min": None if spec.rt_seconds is None else round(spec.rt_seconds / 60, 3),
                "precursor_mz": round(spec.precursor_mz, 5),
                "collision_energy": spec.collision_energy, "n_peaks": int(spec.mz.size),
                "base_peak_mz": spec.summary()["base_peak_mz"],
            })

    spectra = {}
    def key_for(s, prefix):
        k = f"{prefix}{s.scan}"
        spectra[k] = s
        return context_cache.spectrum_meta(s, k)

    payload = {
        "input": input_kind,
        "source_file": source_file,
        "source_path": source_path,
        "started_at": started_at,
        "scan": target.scan,
        "rt_window_seconds": rt_window_seconds,
        "precursor_source": precursor_source,
        "target": key_for(target, "t"),
        "ms1_spectra": [],
        "ms2_window": [key_for(s, "b") for s in ms2_list],
        "nearest_ms1_scan": None,
        "run": {"length_min": None, "n_spectra": (len(list(others)) or 1) if input_kind == "mgf" else 1,
                "n_ms1": 0, "n_ms2": None, "instrument_model": None, "software": None},
        "isolation_window": {},
        "filter_string": None,
        "ion_form": ion_form.to_dict(),
        "xic_basis": {**basis, "neutral_mass": round(basis["neutral_mass"], 5)},
        "xic": {"tolerance_ppm": XIC_PPM, "traces": [], "available": False,
                "reason": f"no MS1 scans in this input ({label}), so no extracted-ion chromatograms"},
        "same_precursor_ms2": same_precursor,
        "timings": {},
    }
    os.makedirs(out_dir, exist_ok=True)
    json_path, npz_path = context_cache.cache_paths(out_dir, target.scan)
    context_cache.save(json_path, npz_path, payload, spectra)
    return {"json": json_path, "npz": npz_path}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    src = parser.add_mutually_exclusive_group(required=True)
    src.add_argument("--mzml")
    src.add_argument("--mgf")
    src.add_argument("--peaks", help="two-column m/z + intensity list: a file, or the pasted text itself")
    parser.add_argument("--scan", type=int, help="required with --mzml and --mgf; with --peaks, the label for "
                                                 "the cache and report (default 1)")
    parser.add_argument("--precursor", type=float, help="with --peaks: the precursor m/z (else a PEPMASS=/"
                                                        "precursor: line, else the highest m/z peak)")
    parser.add_argument("--polarity", choices=["positive", "negative"], help="with --peaks, if not in the list")
    parser.add_argument("--out-dir", default=".", help="where context_<scan>.json/.npz go (default: .)")
    parser.add_argument("--started-at", help="UTC time the annotation started, e.g. 2026-10-12T21:03:05Z "
                                             "(default: now); the report's run time is measured from it")
    parser.add_argument("--rt-window", type=float, default=10.0,
                        help="co-elution window in seconds (default: 10, as annotate_spectrum.py)")
    args = parser.parse_args(argv)
    try:
        if args.started_at:
            dt.datetime.fromisoformat(args.started_at.replace("Z", "+00:00"))  # validate early
        if args.mzml:
            if args.scan is None:
                parser.error("--scan is required with --mzml")
            result = extract(args.mzml, args.scan, args.out_dir, args.rt_window, args.started_at)
            print(f"wrote {result['json']} and {result['npz']} "
                  f"(indexed lookup {result['indexed_lookup_s']} s, one pass {result['sequential_pass_s']} s)")
            return 0
        if args.mgf:
            if args.scan is None:
                parser.error("--scan is required with --mgf")
            others = list(spectrum_io.iter_mgf(args.mgf))
            target = next((s for s in others if s.scan == args.scan), None)
            if target is None:
                raise KeyError(f"scan {args.scan} not found in {args.mgf}")
            result = extract_spectrum(target, "mgf", os.path.basename(args.mgf), os.path.abspath(args.mgf),
                                      args.out_dir, others, args.rt_window, args.started_at)
        else:
            target = spectrum_io.load_peaklist(args.peaks, precursor_mz=args.precursor, polarity=args.polarity)
            target.scan = args.scan or 1
            is_file = os.path.exists(args.peaks)
            result = extract_spectrum(target, "peaks", os.path.basename(args.peaks) if is_file else "pasted peak list",
                                      os.path.abspath(args.peaks) if is_file else None,
                                      args.out_dir, (), args.rt_window, args.started_at)
    except (KeyError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    print(f"wrote {result['json']} and {result['npz']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
