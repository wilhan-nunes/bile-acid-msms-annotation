"""Thin wrapper around the real `massql` engine.

The engine is the authority on query semantics, but it only reports *which scans
passed* -- no per-ion evidence. So it is used here for two things:

1. Batch screening, where only the pass/fail set matters and the engine's
   parallel path is faster than evaluating spectrum by spectrum.
2. Cross-checking `msql_eval`'s pure-Python semantics (`--engine both`).

`massql` also insists on reading from a file, so in-memory spectra are written
to a temporary MGF first.
"""

from __future__ import annotations

import contextlib
import io
import logging
import os
import tempfile
from typing import Optional, Sequence

from msql_eval import normalize_query
from spectrum_io import Spectrum, write_mgf

logger = logging.getLogger(__name__)


class MassqlUnavailableError(RuntimeError):
    """Raised when the massql package cannot be imported."""


def _engine():
    try:
        from massql import msql_engine
    except ImportError as exc:  # pragma: no cover - environment dependent
        raise MassqlUnavailableError(
            "the `massql` package is required for the reference engine; "
            "install it with `pip install massql`"
        ) from exc
    return msql_engine


def run_massql(queries: dict[str, str], mgf_path: str,
               parallel: bool = False, cache: bool = False) -> dict[str, list[int]]:
    """Run every query against an MGF, returning passing scan numbers per query.

    Mirrors the upstream `massql_launch.run_massql`, including its KeyError
    guard -- the engine raises KeyError on some empty intermediate frames, and
    upstream treats that as "no matches" rather than as a failure.
    """
    msql_engine = _engine()
    results: dict[str, list[int]] = {}

    for name, query in queries.items():
        normalized = normalize_query(query)
        try:
            # The engine prints progress ("TOTAL QUERIES ...") to stdout and tqdm bars to stderr for
            # every query; that noise would bury the pre-pass output, so both are swallowed here.
            # Real failures still surface: they raise and are reported below.
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                frame = msql_engine.process_query(
                    normalized, mgf_path, parallel=parallel, cache=cache
                )
        except KeyError:
            logger.warning("massql raised KeyError on query %s; treating as no matches", name)
            results[name] = []
            continue
        except Exception:  # noqa: BLE001 - surface which query broke, then re-raise
            logger.error("massql failed on query %s", name)
            raise

        if frame is None or len(frame) == 0 or "scan" not in getattr(frame, "columns", []):
            results[name] = []
        else:
            results[name] = sorted({int(scan) for scan in frame["scan"].values})

    return results


def run_massql_on_spectra(queries: dict[str, str], spectra: Sequence[Spectrum],
                          parallel: bool = False,
                          keep_mgf: Optional[str] = None) -> dict[str, list[int]]:
    """Serialize spectra to a temp MGF and run the engine over them."""
    if keep_mgf:
        path = keep_mgf
        write_mgf(spectra, path)
        return run_massql(queries, path, parallel=parallel)

    tmpdir = tempfile.mkdtemp(prefix="ba_massql_")
    path = os.path.join(tmpdir, "spectra.mgf")
    try:
        write_mgf(spectra, path)
        return run_massql(queries, path, parallel=parallel)
    finally:
        # massql writes sibling cache/feather files next to the input; clear the
        # whole temp directory rather than just the MGF.
        for entry in os.listdir(tmpdir):
            try:
                os.remove(os.path.join(tmpdir, entry))
            except OSError:
                pass
        try:
            os.rmdir(tmpdir)
        except OSError:
            pass


def compare_engines(queries: dict[str, str], spectra: Sequence[Spectrum],
                    pure_results: dict[int, set[str]]) -> dict:
    """Compare pure-Python results against the massql engine.

    `pure_results` maps scan number -> set of query names that passed. Returns a
    report listing every disagreement; an empty `disagreements` list means the
    two engines agree exactly on this input.
    """
    engine_results = run_massql_on_spectra(queries, spectra)

    engine_by_scan: dict[int, set[str]] = {scan: set() for scan in pure_results}
    for name, scans in engine_results.items():
        for scan in scans:
            engine_by_scan.setdefault(scan, set()).add(name)

    disagreements = []
    for scan in sorted(set(pure_results) | set(engine_by_scan)):
        pure = pure_results.get(scan, set())
        engine = engine_by_scan.get(scan, set())
        if pure != engine:
            disagreements.append({
                "scan": scan,
                "pure_only": sorted(pure - engine),
                "massql_only": sorted(engine - pure),
            })

    return {
        "agree": not disagreements,
        "n_queries": len(queries),
        "n_spectra": len(spectra),
        "disagreements": disagreements,
    }
