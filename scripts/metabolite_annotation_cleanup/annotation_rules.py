"""annotation_rules.py -- canonical spectral-library annotation cleaning (Python).

Line-for-line port of annotation_rules.R. The two files are a matched pair: they
implement the same rule cascade in the same order and must return byte-identical
output for the same input. scripts/fixtures.tsv is the shared contract, and
test_annotation_rules.py / test_annotation_rules.R both check against it.

If you change a rule, change it in BOTH files and rerun both test scripts.
A silent R/Python divergence is the worst failure mode here, because it produces
two different labels for the same feature in two different figures of the same
manuscript, and nothing errors.

Standard library only.

    from annotation_rules import make_modified_annotation, resolve_display_label
    df["modified_annotation"] = df["compound_name"].map(make_modified_annotation)
    df["display_name"] = resolve_display_label(df)

Rule-by-rule documentation: ../references/rule_catalog.md
"""

from __future__ import annotations

import re
from typing import Any, Iterable, List, Optional, Sequence

__all__ = [
    "make_modified_annotation",
    "make_modified_annotation_vec",
    "resolve_display_label",
    "strip_feature_id",
]

# R's trimws() strips exactly these characters. Python's bare .strip() removes
# more (form feed, vertical tab, unicode spaces), which is how a port silently
# drifts from its R twin on odd library strings.
_WS = " \t\r\n"

DELTA = "Δ"   # Greek capital delta, used in the "(Dm = ... Da)" template
BETA = "β"
ALPHA = "α"


def _is_missing(x: Any) -> bool:
    if x is None:
        return True
    # pandas NaN / numpy nan without importing either
    if isinstance(x, float) and x != x:
        return True
    return False


# ---------------------------------------------------------------------------
# Trailing adducts (pre-pass)
# A trailing adduct ("Trp-CDCA M-H2O+H", "... acid [M+H]+") is ion metadata, not part
# of the compound name. It is removed from the label here and kept in its own column
# by annotation_fields. Only these known spellings are removed, so a name that merely
# ends in something adduct-shaped is left alone. Covers every adduct tail seen in
# BILELIB19, GNPS-BILE-ACID-MODIFICATIONS and the MATCH library hits.
# ---------------------------------------------------------------------------
_ADDUCT_FORMS = [
    "2M-2(H2O)+H", "2M+MeOH+H", "2M-H2O+H", "M-2(H2O)+H", "2M+HAc-H", "M+MeOH+H",
    "2M+FA-H", "2M+Ac-H", "M-H2O+H", "M-2H2O+H", "M-3H2O+H", "M+H-H2O", "M+H-2H2O",
    "M+HAc-H", "2M+NH4", "M+FA-H", "M+Ac-H", "2M-2H+Na", "2M+Na", "2M+Cl", "M+NH4",
    "2M+H", "2M-H", "2M+K", "M+Na", "M+Cl", "M+H", "M-H", "M+K", "[2M+H-2H2O]+",
    "[2M+MeOH+H]+", "[2M+H-H2O]+", "[M+H-2H2O]+", "[M+H-3H2O]+", "[2M+HAc-H]-",
    "[M+MeOH+H]+", "[2M+FA-H]-", "[2M+Ac-H]-", "[M+H-H2O]+", "[M+HAc-H]-",
    "[2M+NH4]+", "[M+FA-H]-", "[M+Ac-H]-", "[2M-2H+Na]-", "[2M+Na]+", "[2M+Cl]-",
    "[M+NH4]+", "[2M+H]+", "[2M-H]-", "[2M+K]+", "[M+Na]+", "[M+Cl]-", "[M+H]+",
    "[M-H]-", "[M+K]+",
]
_ADDUCT_END = re.compile(
    r'(?:"\s*|\s+)(?:'
    + "|".join(re.escape(a) for a in sorted(_ADDUCT_FORMS, key=len, reverse=True))
    + r')\s*"*\s*$')

# Rule 1 uses a putative explanation as the label only when it is a whole-compound
# shorthand such as "CAR C7:1" or "CAR C11:2;O". An explanation like "tyrosine"
# describes only the delta-mass moiety of a candidate (a candidate bile acid + 163.07),
# so the Candidate label is kept and the explanation goes to its own column.
_SHORTHAND = re.compile(r"^[A-Za-z][A-Za-z0-9-]*\s+C\d+:\d+")


def make_modified_annotation(x: Any) -> Optional[str]:
    """Clean one raw compound-name string; return None for empty or junk input.

    Mirrors make_modified_annotation() in annotation_rules.R exactly, including
    rule order. First match wins -- the ordering is the logic, not a style
    choice, so read references/rule_catalog.md before inserting a rule.
    """
    if _is_missing(x):
        return None
    s = str(x)
    if s.strip(_WS) == "":
        return None
    s = _ADDUCT_END.sub("", s)

    while True:
        s2 = re.sub(r'^"+|"+$', "", s)
        if s2 == s:
            break
        s = s2
    s = s.strip(_WS)
    if len(s) == 0:
        return None
    s = re.sub(r'"{2,}', "", s)
    s = re.sub(r"\bputative_", "", s)
    s = s.replace(".beta.", BETA)
    s = s.replace(".alpha.", ALPHA)
    s = s.strip(_WS)
    if re.search(r"^\d+\s+TMAP\b", s) or re.search(r"https?://", s):
        return None

    # Rule 1: putative explanation
    m_expl = re.search(r'putative explanation:\s*([^)"]+)', s)
    if m_expl:
        val = re.sub(r"^putative explanation:\s*", "", m_expl.group(0)).strip(_WS)
        if len(val) > 0 and not re.match(r"(?i)^N/A$", val) and _SHORTHAND.match(val):
            return val

    # Rule 2: Candidate
    m_cand = re.search(r"Candidate\s+(.+?)\s*\(delta\s+mass[:\s]*-?([0-9]+\.?[0-9]*)", s)
    if m_cand:
        full = m_cand.group(0)
        ctype = re.sub(r"^Candidate\s+", "", full)
        ctype = re.sub(r"\s*\(delta\s+mass.*", "", ctype)
        dm_m = re.search(r"-?[0-9]+\.?[0-9]*$", full)  # keep the sign: -36.02 is a loss
        dm = dm_m.group(0) if dm_m else ""
        return "Candidate {} ({}m = {} Da)".format(ctype.strip(_WS), DELTA, dm)

    # Rule 3: Conjugate of
    m_conj = re.search(r"Conjugate of\s+(.+?)\s*\(delta\s+mass:\s*([0-9]+\.?[0-9]*)\s*Da", s)
    if m_conj:
        full = m_conj.group(0)
        cname = re.sub(r"^Conjugate of\s+", "", full)
        cname = re.sub(r"\s*\(delta\s+mass:.*", "", cname)
        cname = re.sub(r"^Massbank:\S+\s+", "", cname, count=1)
        cname = re.sub(r"^Spectral Match to\s+(.+?)\s+from\s+\S+", r"\1", cname, count=1)
        cname = re.sub(r"\s*CollisionEnergy:\S*", "", cname, count=1)
        cname = re.sub(r"\s+-\s+\d+\.?\d*\s*eV$", "", cname, count=1)
        if "|" in cname:
            cname = re.sub(r"\|.*$", "", cname, count=1)
        cname = cname.replace(".beta.", BETA).replace(".alpha.", ALPHA)
        dm_m = re.search(r"[0-9]+\.?[0-9]*(?=\s*Da)", full)
        dm = dm_m.group(0) if dm_m else ""
        cname = cname.strip(_WS)
        if len(cname) == 0:
            cname = "Unknown"
        return "{}_conjugated ({}m = {} Da)".format(cname, DELTA, dm)

    # Rule 4: Spectral Match
    m_spec = re.search(r"Spectral Match to\s+(.+?)\s+from\s+\S+", s)
    if m_spec and not re.search(r"^Candidate\s+", s):
        full = m_spec.group(0)
        cname = re.sub(r"^Spectral Match to\s+", "", full)
        cname = re.sub(r"\s+from\s+\S+$", "", cname)
        return cname.strip(_WS)

    # Rule 5: Massbank prefix
    if re.search(r"^Massbank(EU)?:", s):
        stripped = re.sub(r"^Massbank(EU)?:\S*\s*", "", s, count=1)
        if "|" in stripped:
            stripped = re.sub(r"\|.*$", "", stripped, count=1)
        stripped = stripped.strip(_WS)
        if len(stripped) > 0:
            return stripped

    # Rule 6: NCGC prefix
    if re.search(r"^NCGC\d", s):
        if "!" in s:
            cname = re.sub(r"^NCGC[^!]*!", "", s, count=1)
            cname = re.sub(r"\s*\[.*\]\s*$", "", cname, count=1)
        else:
            parts = s.split("_")
            parts = [p for p in parts if not re.search(r"^NCGC", p)]
            parts = [p for p in parts if not re.search(r"^C\d+H\d+", p)]
            cname = "_".join(parts)
        cname = cname.strip(_WS)
        if len(cname) > 0:
            return cname
        return None

    # Rule 7: CollisionEnergy suffix
    if "CollisionEnergy:" in s:
        cleaned = re.sub(r"\s*CollisionEnergy:\S*", "", s, count=1).strip(_WS)
        if len(cleaned) > 0:
            return cleaned

    # Rule 8: eV suffix
    if re.search(r"\s+-\s+\d+\.?\d*\s*eV$", s):
        cleaned = re.sub(r"\s+-\s+\d+\.?\d*\s*eV$", "", s, count=1).strip(_WS)
        if len(cleaned) > 0:
            return cleaned

    # Rule 8b: _NNNeV suffix
    if re.search(r"_\d+[Ee][Vv]$", s):
        cleaned = re.sub(r"_\d+[Ee][Vv]$", "", s, count=1).strip(_WS)
        if len(cleaned) > 0:
            return cleaned

    # Rule 9: known isomers
    if re.search(r"\(known (structural )?isomers:", s):
        cleaned = re.sub(r"\s*\(known (structural )?isomers:.*\)\s*$", "", s, count=1).strip(_WS)
        if len(cleaned) > 0:
            return cleaned

    # Rule 10: semicolon + CE suffix
    if ";" in s and re.search(r"_CE\d+$", s):
        cleaned = re.sub(r"\s*;.*$", "", s, count=1).strip(_WS)
        if len(cleaned) > 0:
            return cleaned

    # Rule 11: adduct suffixes
    if re.search(r"\[M[+-]", s) or re.search(r"\[CCS=", s):
        cleaned = re.sub(r"\s*;?\s*\[M[+-][^\]]*\]\+?\s*C\d+H.*$", "", s, count=1)
        cleaned = re.sub(r"\s*\[CCS=[^\]]*\]\s*$", "", cleaned, count=1).strip(_WS)
        if len(cleaned) > 0:
            return cleaned

    # Rule 12: lipid shorthand
    if re.search(r"^PC\(", s):
        cleaned = re.sub(r"\s*;\s*\[M.*$", "", s, count=1)
        cleaned = re.sub(r"\s+C\d+H\d+.*$", "", cleaned, count=1)
        return cleaned.strip(_WS)

    # Rule 13: CAS numbers
    if re.search(r"^\d+-\d+-\d+$", s):
        return s

    # Rule 14: Putative compound
    if re.search(r"^Putative\s+", s):
        return s.strip(_WS)

    # Fallback
    return s.strip(_WS)


def make_modified_annotation_vec(values: Iterable[Any]) -> List[Optional[str]]:
    """Apply make_modified_annotation over a sequence."""
    return [make_modified_annotation(v) for v in values]


_CONJ_RE = re.compile(r"_conjugated \(" + DELTA + r"m = ")
_CONJ_CAPTURE = re.compile(r"^.*(_conjugated \(" + DELTA + r"m = .*\))$")


def resolve_display_label(
    df,
    priority: Sequence[str] = ("pubchem_common_name", "modified_annotation", "annotation", "feature"),
    conjugate_carry: bool = True,
) -> List[Optional[str]]:
    """Pick one label per row by walking a priority chain of columns.

    Accepts a pandas DataFrame or any mapping of column name -> sequence.
    Returns a plain list so the function has no pandas dependency.

    See the R twin's docstring for why the chain ends at ``feature`` and why
    ``conjugate_carry`` exists -- the reasoning is identical and lives in
    ../references/rule_catalog.md under "Display-label resolution".
    """
    cols = {c: list(df[c]) for c in priority if c in df}
    if not cols:
        available = list(df.keys()) if hasattr(df, "keys") else list(getattr(df, "columns", []))
        raise KeyError(
            "resolve_display_label(): none of the priority columns exist. "
            "Present columns: {}".format(", ".join(map(str, available)))
        )

    n = len(next(iter(cols.values())))
    out: List[Optional[str]] = [None] * n

    for col in priority:
        if col not in cols:
            continue
        v = cols[col]
        for i in range(n):
            if out[i] is not None:
                continue
            raw = v[i]
            if _is_missing(raw):
                continue
            val = str(raw).strip(_WS)
            if val == "" or val == "NA":     # "NA" arrives from CSV round-trips
                continue
            out[i] = val

    if conjugate_carry and "modified_annotation" in cols:
        ma = cols["modified_annotation"]
        for i in range(n):
            if _is_missing(ma[i]):
                continue
            m = str(ma[i])
            if not _CONJ_RE.search(m):
                continue
            if out[i] is None or _CONJ_RE.search(out[i]):
                continue
            cap = _CONJ_CAPTURE.match(m)
            if cap:
                out[i] = out[i] + cap.group(1)

    return out


def strip_feature_id(x: Any) -> Any:
    """Drop the leading X that R adds to numeric column names (X1234 -> 1234).

    Only strips when the remainder is all digits, so a feature legitimately
    named "Xanthine" survives. Run this on both sides before joining a wide
    matrix to a long annotation table -- skipping it yields an empty join that
    looks like "no overlapping features" instead of like a bug.
    """
    if _is_missing(x):
        return x
    s = str(x)
    return s[1:] if re.match(r"^X[0-9]+$", s) else s
