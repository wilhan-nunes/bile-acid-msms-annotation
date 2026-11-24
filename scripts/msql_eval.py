"""Transparent pure-Python evaluator for the MassQL subset used by the bile-acid rules.

Why this exists: `massql.msql_engine` returns only the *set of scans that passed*.
For an annotation report we need the evidence -- which peak matched, at what m/z
error, at what intensity, and what the observed ratio was against the required
one. This module reproduces the engine's semantics while recording that detail.

The semantics below were read off `massql/msql_engine_filters.py` (v as installed)
and are deliberately faithful to it, including its quirks:

* m/z windows are **exclusive**: `mz_min < peak < mz_max`.
* Tolerance is `TOLERANCEPPM` -> `ppm * target / 1e6`, else `TOLERANCEMZ` (Da),
  else a 0.1 Da default.
* `INTENSITYPERCENT=n` compares against **base-peak-normalized** intensity with
  `>=` (the parser emits comparator "equal", which the engine treats as a
  minimum threshold).
* When several peaks fall inside one window, their intensities are **summed**
  before any intensity-match test -- the engine groups by scan and sums.
* `INTENSITYMATCHREFERENCE` stores that summed intensity under a variable;
  a later `INTENSITYMATCH=Y*k:INTENSITYMATCHPERCENT=p` requires the summed
  intensity to fall **strictly inside** `Y*k * (1 -/+ p/100)`.
* Reference conditions are evaluated before dependent ones regardless of the
  order they appear in the query.
* If the reference ion was never found, every dependent condition fails.

`massql` remains the authority: `tests/test_engine_agreement.py` asserts this
evaluator agrees with it on every query in both catalogs.

Anything not in the supported set raises `UnsupportedQueryError` rather than
being ignored -- a silently dropped clause would turn into a confident wrong
isomer call.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Optional

import numpy as np

DEFAULT_MZ_TOLERANCE = 0.1

SUPPORTED_CONDITIONS = {"MS2PROD", "MS2MZ", "MS2PREC", "X"}
SUPPORTED_QUALIFIERS = {
    "TOLERANCEMZ",
    "TOLERANCEPPM",
    "INTENSITYPERCENT",
    "INTENSITYMATCH",
    "INTENSITYMATCHREFERENCE",
    "INTENSITYMATCHPERCENT",
}


class UnsupportedQueryError(ValueError):
    """Raised when a query uses a directive this evaluator does not implement."""


# --------------------------------------------------------------------------
# Normalization + parsing
# --------------------------------------------------------------------------

def normalize_query(query: str) -> str:
    """Canonicalize whitespace so both engines see an identical string.

    The track-sheet TSV contains `MS2MZ = 309.26`, `TOLERANCEPPM=20: INTENSITYPERCENT=2`,
    `335.2369 :` and CRLF line endings; all of those would otherwise either break
    a strict parser or produce two engines disagreeing for a purely cosmetic reason.
    """
    text = query.replace("\r\n", "\n").replace("\r", "\n").replace("\n", " ")
    text = re.sub(r"\s*=\s*", "=", text)
    text = re.sub(r"\s*:\s*", ":", text)
    return re.sub(r"\s+", " ", text).strip()


@dataclass
class Condition:
    kind: str                      # MS2PROD | MS2MZ | MS2PREC
    target_expr: str               # "341.28" or "X-358.2871" or "X"
    qualifiers: dict[str, str] = field(default_factory=dict)
    raw: str = ""

    @property
    def is_reference(self) -> bool:
        return "INTENSITYMATCHREFERENCE" in self.qualifiers


@dataclass
class ParsedQuery:
    conditions: list[Condition]
    raw: str


def parse_query(query: str) -> ParsedQuery:
    normalized = normalize_query(query)

    match = re.match(r"^QUERY\s+scaninfo\(MS2DATA\)\s+WHERE\s+(.*)$", normalized, re.IGNORECASE)
    if not match:
        raise UnsupportedQueryError(
            "only `QUERY scaninfo(MS2DATA) WHERE ...` queries are supported; got: " + normalized
        )

    conditions = []
    for clause in re.split(r"\s+AND\s+", match.group(1), flags=re.IGNORECASE):
        clause = clause.strip()
        if not clause:
            continue
        conditions.append(_parse_clause(clause))

    if not conditions:
        raise UnsupportedQueryError(f"no conditions found in query: {normalized}")

    return ParsedQuery(conditions=conditions, raw=normalized)


def _parse_clause(clause: str) -> Condition:
    parts = clause.split(":")
    head = parts[0]

    if "=" not in head:
        raise UnsupportedQueryError(f"malformed condition: {clause!r}")

    kind, target = head.split("=", 1)
    kind = kind.strip().upper()
    if kind not in SUPPORTED_CONDITIONS:
        raise UnsupportedQueryError(
            f"unsupported condition type {kind!r} in {clause!r}; "
            f"supported: {sorted(SUPPORTED_CONDITIONS)}"
        )

    qualifiers: dict[str, str] = {}
    for qualifier in parts[1:]:
        if "=" in qualifier:
            name, value = qualifier.split("=", 1)
            name = name.strip().upper()
            value = value.strip()
        else:
            name = qualifier.strip().upper()
            value = ""
        if name not in SUPPORTED_QUALIFIERS:
            raise UnsupportedQueryError(
                f"unsupported qualifier {name!r} in {clause!r}; "
                f"supported: {sorted(SUPPORTED_QUALIFIERS)}"
            )
        qualifiers[name] = value

    return Condition(kind=kind, target_expr=target.strip(), qualifiers=qualifiers, raw=clause)


# --------------------------------------------------------------------------
# Expression helpers
# --------------------------------------------------------------------------

_MZ_EXPR_RE = re.compile(r"^(?:(?P<var>[A-Za-z]+)\s*(?P<op>[-+])\s*)?(?P<num>[0-9]*\.?[0-9]+)$")
_MATCH_EXPR_RE = re.compile(r"^(?P<var>[A-Za-z])(?:\s*\*\s*(?P<factor>[0-9]*\.?[0-9]+))?$")


def _resolve_mz_expr(expr: str, precursor_mz: Optional[float]) -> Optional[float]:
    """Resolve `341.28`, `X`, or `X-358.2871` to a concrete m/z.

    Returns None when the expression needs a precursor m/z that we do not have --
    the caller turns that into a failed condition with an explicit reason rather
    than into a guess.
    """
    expr = expr.strip()

    if expr.upper() == "X":
        return precursor_mz

    match = _MZ_EXPR_RE.match(expr)
    if not match:
        raise UnsupportedQueryError(f"cannot parse m/z expression {expr!r}")

    number = float(match.group("num"))
    var = match.group("var")
    if var is None:
        return number

    if var.upper() != "X":
        raise UnsupportedQueryError(
            f"only the variable X is supported in m/z expressions; got {var!r}"
        )
    if precursor_mz is None:
        return None
    return precursor_mz - number if match.group("op") == "-" else precursor_mz + number


def _parse_match_expr(expr: str) -> tuple[str, float]:
    match = _MATCH_EXPR_RE.match(expr.strip())
    if not match:
        raise UnsupportedQueryError(
            f"cannot parse INTENSITYMATCH expression {expr!r}; expected `Y` or `Y*1.5`"
        )
    return match.group("var"), float(match.group("factor") or 1.0)


def _tolerance(condition: Condition, target_mz: float) -> tuple[float, str]:
    if "TOLERANCEPPM" in condition.qualifiers:
        ppm = float(condition.qualifiers["TOLERANCEPPM"])
        return abs(ppm * target_mz / 1e6), f"{ppm:g} ppm"
    if "TOLERANCEMZ" in condition.qualifiers:
        da = float(condition.qualifiers["TOLERANCEMZ"])
        return da, f"{da:g} Da"
    return DEFAULT_MZ_TOLERANCE, f"{DEFAULT_MZ_TOLERANCE:g} Da (default)"


# --------------------------------------------------------------------------
# Evaluation
# --------------------------------------------------------------------------

@dataclass
class ConditionResult:
    clause: str
    kind: str
    passed: bool
    target_mz: Optional[float] = None
    tolerance: Optional[str] = None
    matched_mz: list[float] = field(default_factory=list)
    matched_intensity: Optional[float] = None          # summed, raw
    matched_intensity_percent: Optional[float] = None  # summed / base peak * 100
    mass_error_ppm: Optional[float] = None             # nearest matched peak
    intensity_match: Optional[dict] = None
    reason: Optional[str] = None

    def to_dict(self) -> dict:
        return {
            "clause": self.clause,
            "kind": self.kind,
            "passed": self.passed,
            "target_mz": self.target_mz,
            "tolerance": self.tolerance,
            "matched_mz": self.matched_mz,
            "matched_intensity": self.matched_intensity,
            "matched_intensity_percent": self.matched_intensity_percent,
            "mass_error_ppm": self.mass_error_ppm,
            "intensity_match": self.intensity_match,
            "reason": self.reason,
        }


@dataclass
class QueryResult:
    query_name: str
    query: str
    passed: bool
    conditions: list[ConditionResult] = field(default_factory=list)
    error: Optional[str] = None

    def to_dict(self) -> dict:
        return {
            "query_name": self.query_name,
            "query": self.query,
            "passed": self.passed,
            "conditions": [c.to_dict() for c in self.conditions],
            "error": self.error,
        }


def _match_peaks(spectrum, target_mz: float, tolerance: float,
                 min_percent: Optional[float]) -> tuple[np.ndarray, np.ndarray]:
    """Peaks strictly inside the window that also clear the intensity floor."""
    base = spectrum.base_peak_intensity
    if base <= 0:
        return np.array([]), np.array([])

    mask = (spectrum.mz > target_mz - tolerance) & (spectrum.mz < target_mz + tolerance)
    mask &= spectrum.intensity > 0
    if min_percent is not None:
        mask &= (spectrum.intensity / base) >= (min_percent / 100.0)

    return spectrum.mz[mask], spectrum.intensity[mask]


def evaluate(query: str, spectrum, query_name: str = "") -> QueryResult:
    """Evaluate one MassQL query against one spectrum, recording the evidence."""
    try:
        parsed = parse_query(query)
    except UnsupportedQueryError as exc:
        return QueryResult(query_name=query_name, query=query, passed=False, error=str(exc))

    # Reference conditions first -- the engine reorders them so that dependent
    # conditions can read the register.
    ordered = [c for c in parsed.conditions if c.is_reference] + \
              [c for c in parsed.conditions if not c.is_reference]

    register: dict[str, float] = {}
    results: dict[str, ConditionResult] = {}
    all_passed = True

    for condition in ordered:
        result = _evaluate_condition(condition, spectrum, register)
        results[condition.raw] = result
        if not result.passed:
            all_passed = False

    # Report in the order the user wrote them, not the order we evaluated them.
    ordered_results = [results[c.raw] for c in parsed.conditions]

    return QueryResult(
        query_name=query_name,
        query=parsed.raw,
        passed=all_passed,
        conditions=ordered_results,
    )


def _evaluate_condition(condition: Condition, spectrum, register: dict[str, float]) -> ConditionResult:
    result = ConditionResult(clause=condition.raw, kind=condition.kind, passed=False)

    # MS2PREC binds the precursor; massql draws candidate X values from the
    # observed precursor list, so for a single spectrum this always resolves to
    # that spectrum's own precursor m/z.
    if condition.kind == "MS2PREC":
        if spectrum.precursor_mz is None:
            result.reason = "no precursor m/z available for this spectrum"
            return result
        result.target_mz = spectrum.precursor_mz
        result.passed = True
        result.reason = "precursor bound to X"
        return result

    # `X=range(min=a,max=b)` bounds the precursor bound by MS2PREC=X (MassQL's way to say a precursor window).
    if condition.kind == "X":
        bounds = re.match(r"^range\(min=([0-9.]+),max=([0-9.]+)\)$", condition.target_expr.strip(), re.IGNORECASE)
        if not bounds:
            result.reason = f"only X=range(min=..,max=..) is supported; got {condition.raw!r}"
            return result
        low, high = float(bounds.group(1)), float(bounds.group(2))
        if spectrum.precursor_mz is None:
            result.reason = "no precursor m/z available for this spectrum"
            return result
        result.target_mz = spectrum.precursor_mz
        result.passed = low <= spectrum.precursor_mz <= high
        result.reason = f"precursor {spectrum.precursor_mz:.4f} {'inside' if result.passed else 'outside'} [{low:g}, {high:g}]"
        return result

    try:
        target_mz = _resolve_mz_expr(condition.target_expr, spectrum.precursor_mz)
    except UnsupportedQueryError as exc:
        result.reason = str(exc)
        return result

    if target_mz is None:
        result.reason = (
            f"{condition.target_expr!r} needs a precursor m/z, which this input does not provide"
        )
        return result

    tolerance, tolerance_label = _tolerance(condition, target_mz)
    result.target_mz = target_mz
    result.tolerance = tolerance_label

    min_percent = None
    if "INTENSITYPERCENT" in condition.qualifiers:
        min_percent = float(condition.qualifiers["INTENSITYPERCENT"])

    mzs, intensities = _match_peaks(spectrum, target_mz, tolerance, min_percent)

    if mzs.size == 0:
        result.reason = (
            f"no peak within {tolerance_label} of {target_mz:.4f}"
            + (f" at >= {min_percent:g}% base peak" if min_percent is not None else "")
        )
        return result

    summed = float(intensities.sum())
    base = spectrum.base_peak_intensity
    result.matched_mz = [float(m) for m in mzs]
    result.matched_intensity = summed
    result.matched_intensity_percent = (summed / base * 100.0) if base else None
    nearest = float(mzs[int(np.argmin(np.abs(mzs - target_mz)))])
    result.mass_error_ppm = (nearest - target_mz) / target_mz * 1e6

    # Register this ion's summed intensity if it is the reference.
    if condition.is_reference:
        variable, _ = _parse_match_expr(condition.qualifiers.get("INTENSITYMATCH", "Y"))
        register[variable] = summed
        result.passed = True
        result.reason = f"reference ion; bound {variable} = {summed:.4g}"
        return result

    # Intensity-match test (only when both the expression and the tolerance are given).
    if "INTENSITYMATCH" in condition.qualifiers and "INTENSITYMATCHPERCENT" in condition.qualifiers:
        variable, factor = _parse_match_expr(condition.qualifiers["INTENSITYMATCH"])
        if variable not in register:
            result.reason = (
                f"reference variable {variable!r} was never set -- its reference ion was not found"
            )
            return result

        expected = register[variable] * factor
        tol_percent = float(condition.qualifiers["INTENSITYMATCHPERCENT"])
        span = tol_percent / 100.0 * expected
        low, high = expected - span, expected + span

        result.intensity_match = {
            "expression": condition.qualifiers["INTENSITYMATCH"],
            "reference_variable": variable,
            "reference_intensity": register[variable],
            "expected_intensity": expected,
            "tolerance_percent": tol_percent,
            "accepted_range": [low, high],
            "observed_intensity": summed,
            "observed_ratio_to_reference": (summed / register[variable]) if register[variable] else None,
            "required_ratio": factor,
        }

        if not (low < summed < high):
            result.reason = (
                f"intensity {summed:.4g} outside required {low:.4g}-{high:.4g} "
                f"(= {variable}*{factor:g} +/- {tol_percent:g}%)"
            )
            return result

    result.passed = True
    return result


def evaluate_catalog(queries: dict[str, str], spectrum) -> dict[str, QueryResult]:
    """Evaluate a whole catalog against one spectrum."""
    return {name: evaluate(query, spectrum, query_name=name) for name, query in queries.items()}


def passed_query_names(results: dict[str, QueryResult]) -> list[str]:
    return [name for name, result in results.items() if result.passed]
