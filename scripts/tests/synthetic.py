"""Synthetic spectra and a synthetic mzML for testing.

No real bile-acid data ships with this repo, so the tests fabricate spectra.
That validates the query semantics, scan-number plumbing and MS1 logic — it does
NOT validate biological correctness of the rules themselves.
"""

from __future__ import annotations

import base64
import os
import random
import re
import sys
import zlib

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import msql_eval
import query_catalog
from spectrum_io import Spectrum

PROTON = 1.00727646


def diagnostic_mzs() -> list[float]:
    """Every literal m/z mentioned anywhere in either catalog."""
    values: set[float] = set()
    queries = {**query_catalog.load_isomer_queries(), **query_catalog.load_core_screen_queries()}
    for query in queries.values():
        for condition in msql_eval.parse_query(query).conditions:
            expr = condition.target_expr
            for token in re.findall(r"[0-9]+\.[0-9]+", expr):
                values.add(float(token))
    return sorted(values)


def random_spectra(n: int = 60, seed: int = 20260820) -> list[Spectrum]:
    """Spectra drawn from the diagnostic m/z pool with varied intensities.

    Intensities are drawn on a wide log scale on purpose: the intensity-percent
    floors and the intensity-match ratio windows only get exercised if some
    peaks land just inside and some just outside them.
    """
    rng = random.Random(seed)
    pool = diagnostic_mzs()
    spectra = []

    for i in range(1, n + 1):
        k = rng.randint(4, min(18, len(pool)))
        chosen = rng.sample(pool, k)
        mzs, intensities = [], []
        for mz in chosen:
            # Jitter within ~15 ppm so peaks land on both sides of the 20 ppm windows.
            mzs.append(mz + rng.uniform(-1.5e-5, 1.5e-5) * mz)
            intensities.append(10 ** rng.uniform(1.0, 5.0))

        precursor = rng.choice([391.2843, 409.2949, 375.2894, 465.3079, 514.3197])
        # Give some spectra the stage2 neutral-loss ion so MS2PREC=X gets exercised.
        if rng.random() < 0.5:
            loss = rng.choice([358.2871, 374.2894, 390.277])
            mzs.append(precursor - loss)
            intensities.append(10 ** rng.uniform(2.0, 5.0))

        spectra.append(Spectrum(
            mz=np.array(mzs),
            intensity=np.array(intensities),
            scan=i,
            ms_level=2,
            precursor_mz=precursor,
            precursor_charge=1,
            rt_seconds=60.0 + i * 2.0,
            polarity="positive",
            source="synthetic",
        ))

    return spectra


def designed_spectra(start_scan: int = 1000) -> list[Spectrum]:
    """One spectrum per query, built to satisfy that query exactly.

    Peaks are placed on target with intensities chosen so every INTENSITYPERCENT
    floor and every INTENSITYMATCH ratio is met at the centre of its window.
    """
    queries = {**query_catalog.load_isomer_queries(), **query_catalog.load_core_screen_queries()}
    spectra = []
    scan = start_scan

    for name, query in queries.items():
        parsed = msql_eval.parse_query(query)
        precursor = 409.2949
        base_intensity = 1.0e5

        peaks: dict[float, float] = {}
        register: dict[str, float] = {}

        ordered = [c for c in parsed.conditions if c.is_reference] + \
                  [c for c in parsed.conditions if not c.is_reference]

        for condition in ordered:
            if condition.kind in ("MS2PREC", "X"):
                continue
            target = msql_eval._resolve_mz_expr(condition.target_expr, precursor)
            if target is None:
                continue

            intensity = base_intensity * 0.5
            if "INTENSITYPERCENT" in condition.qualifiers:
                pct = float(condition.qualifiers["INTENSITYPERCENT"])
                intensity = max(intensity, base_intensity * pct / 100.0 * 1.5)

            if condition.is_reference:
                variable, _ = msql_eval._parse_match_expr(condition.qualifiers.get("INTENSITYMATCH", "Y"))
                register[variable] = intensity
            elif "INTENSITYMATCH" in condition.qualifiers and \
                    "INTENSITYMATCHPERCENT" in condition.qualifiers:
                variable, factor = msql_eval._parse_match_expr(condition.qualifiers["INTENSITYMATCH"])
                if variable in register:
                    intensity = register[variable] * factor

            peaks[target] = max(peaks.get(target, 0.0), intensity)

        # A base peak that no rule references, so i_norm floors stay meaningful.
        peaks[999.9999] = base_intensity

        mzs = np.array(sorted(peaks))
        intensities = np.array([peaks[m] for m in mzs])

        spectra.append(Spectrum(
            mz=mzs, intensity=intensities, scan=scan, ms_level=2,
            precursor_mz=precursor, precursor_charge=1,
            rt_seconds=500.0 + scan, polarity="positive",
            source=f"designed for {name}",
        ))
        scan += 1

    return spectra


# --------------------------------------------------------------------------
# Synthetic mzML
# --------------------------------------------------------------------------

def _b64(array: np.ndarray) -> str:
    return base64.b64encode(zlib.compress(np.asarray(array, dtype="<f8").tobytes())).decode()


def _binary_array(array: np.ndarray, kind: str) -> str:
    cv = ('<cvParam cvRef="MS" accession="MS:1000514" name="m/z array" unitAccession="MS:1000040" '
          'unitName="m/z" unitCvRef="MS"/>') if kind == "mz" else (
        '<cvParam cvRef="MS" accession="MS:1000515" name="intensity array" '
        'unitAccession="MS:1000131" unitName="number of detector counts" unitCvRef="MS"/>')
    encoded = _b64(array)
    return (
        f'<binaryDataArray encodedLength="{len(encoded)}">'
        '<cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>'
        '<cvParam cvRef="MS" accession="MS:1000574" name="zlib compression"/>'
        f'{cv}<binary>{encoded}</binary></binaryDataArray>'
    )


def write_synthetic_mzml(path: str, spectra) -> str:
    """Write a real, pyteomics-readable mzML containing the given spectra.

    Each MS2 gets a preceding MS1 carrying an isotope envelope for its precursor
    plus a sodiated partner, so the ion-form logic has something to work with.
    """
    entries = []
    index = 0

    for ms2 in spectra:
        precursor = ms2.precursor_mz or 400.0
        rt = ms2.rt_seconds if ms2.rt_seconds is not None else 60.0

        ms1_mz = np.array([
            precursor,
            precursor + 1.0033548,
            precursor + 2 * 1.0033548,
            precursor - PROTON + 22.989218,  # [M+Na]+ partner
        ])
        ms1_intensity = np.array([1.0e6, 2.6e5, 4.0e4, 3.0e5])
        entries.append(("ms1", index, (ms2.scan or 0) * 10, rt - 0.5, ms1_mz, ms1_intensity, None))
        index += 1

        entries.append(("ms2", index, ms2.scan, rt, ms2.mz, ms2.intensity, precursor))
        index += 1

    chunks = []
    for kind, idx, scan, rt, mzs, intensities, precursor in entries:
        header = (
            f'<spectrum index="{idx}" id="controllerType=0 controllerNumber=1 scan={scan}" '
            f'defaultArrayLength="{len(mzs)}">'
            f'<cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="{1 if kind == "ms1" else 2}"/>'
            '<cvParam cvRef="MS" accession="MS:1000130" name="positive scan"/>'
        )
        scan_block = (
            '<scanList count="1">'
            '<cvParam cvRef="MS" accession="MS:1000795" name="no combination"/>'
            f'<scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" '
            f'value="{rt / 60.0:.6f}" unitAccession="UO:0000031" unitName="minute" unitCvRef="UO"/></scan>'
            '</scanList>'
        )
        precursor_block = ""
        if precursor is not None:
            precursor_block = (
                '<precursorList count="1"><precursor>'
                '<selectedIonList count="1"><selectedIon>'
                f'<cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{precursor}"/>'
                '<cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="1"/>'
                '</selectedIon></selectedIonList>'
                '<activation><cvParam cvRef="MS" accession="MS:1000045" name="collision energy" '
                'value="35.0"/></activation>'
                '</precursor></precursorList>'
            )
        binary = (
            f'<binaryDataArrayList count="2">{_binary_array(mzs, "mz")}'
            f'{_binary_array(intensities, "intensity")}</binaryDataArrayList>'
        )
        chunks.append(header + scan_block + precursor_block + binary + "</spectrum>")

    document = (
        '<?xml version="1.0" encoding="utf-8"?>'
        '<indexedmzML xmlns="http://psi.hupo.org/ms/mzml">'
        '<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">'
        '<cvList count="1"><cv id="MS" fullName="PSI-MS" URI="https://psidev.info/ms.obo"/></cvList>'
        '<run id="synthetic">'
        f'<spectrumList count="{len(chunks)}" defaultDataProcessingRef="dp">'
        + "".join(chunks) +
        '</spectrumList></run></mzML></indexedmzML>'
    )

    with open(path, "w", encoding="utf-8") as handle:
        handle.write(document)
    return path
