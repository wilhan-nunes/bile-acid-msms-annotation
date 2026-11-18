"""annotation_fields.py -- pull the structured fields out of a raw annotation.

A spectral-library compound name is not one piece of information. It is a
compound name with several other facts glued to it: the adduct it was observed
as, the mass shift from a parent compound, one or more predicted formulas for
that shift, the library's putative explanation of it, and the library spectrum
it was matched to. `annotation_rules.make_modified_annotation()` throws all of that
away to produce a readable label -- correctly, because a figure axis wants a
name. This module recovers the discarded facts as separate columns.

    from annotation_fields import parse_fields
    parse_fields("Conjugate of Piperic acid (delta mass: 71.037 Da; "
                 "putative annotation: N/A; putative formula: C3H5NO)")
    # {'adduct': '', 'delta_mass': '71.037', 'delta_formula': 'C3H5NO', ...}

Why separate columns and not a longer label: the label is already long, and a
formula inside a name cannot be sorted, filtered, or joined on. Nothing here
changes `modified_annotation`; the label comes from annotation_rules alone.
`match_name` is cleaned with that same cascade, so a library-match name reads
like any other label.

Standard library only (plus annotation_rules.py from this folder).
Deterministic, no I/O, no network.
"""

from __future__ import annotations

import os
import re
import sys
from typing import Any, Dict, Iterable, List, Optional

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from annotation_rules import make_modified_annotation  # noqa: E402  (same scripts/ folder)

__all__ = [
    "parse_fields", "parse_fields_vec", "FIELD_NAMES",
    "extract_adduct", "normalize_adduct", "atoms_to_formula",
]

FIELD_NAMES = [
    "adduct",
    "delta_mass",
    "delta_formula",
    "sirius_formula",
    "buddy_formula",
    "literature_formula",
    "putative_explanation",
    "matched_spectrum_id",
    "match_name",
]

_WS = " \t\r\n"


# ---------------------------------------------------------------------------
# Adducts
# ---------------------------------------------------------------------------
# Surface form as libraries write it -> canonical bracket form. Kept inline
# rather than in a TSV so the module has no data-file dependency and can be
# dropped into any project as one file. Longest surface forms are tried first
# so "2M+H" is never matched as "M+H" with a stray 2 left behind.
_ADDUCT_TABLE = [
    ("2M-2(H2O)+H", "[2M+H-2H2O]+"),
    ("2M+MeOH+H",   "[2M+MeOH+H]+"),
    ("2M-H2O+H",    "[2M+H-H2O]+"),
    ("M-2(H2O)+H",  "[M+H-2H2O]+"),
    ("2M+HAc-H",    "[2M+HAc-H]-"),
    ("M+MeOH+H",    "[M+MeOH+H]+"),
    ("2M+FA-H",     "[2M+FA-H]-"),
    ("2M+Ac-H",     "[2M+Ac-H]-"),
    ("M-H2O+H",     "[M+H-H2O]+"),
    ("M-2H2O+H",    "[M+H-2H2O]+"),
    ("M-3H2O+H",    "[M+H-3H2O]+"),
    ("M+H-H2O",     "[M+H-H2O]+"),
    ("M+H-2H2O",    "[M+H-2H2O]+"),
    ("2M-2H+Na",    "[2M-2H+Na]-"),
    ("M+HAc-H",     "[M+HAc-H]-"),
    ("2M+NH4",      "[2M+NH4]+"),
    ("M+FA-H",      "[M+FA-H]-"),
    ("M+Ac-H",      "[M+Ac-H]-"),
    ("2M+Na",       "[2M+Na]+"),
    ("2M+Cl",       "[2M+Cl]-"),
    ("M+NH4",       "[M+NH4]+"),
    ("2M+H",        "[2M+H]+"),
    ("2M-H",        "[2M-H]-"),
    ("2M+K",        "[2M+K]+"),
    ("M+Na",        "[M+Na]+"),
    ("M+Cl",        "[M+Cl]-"),
    ("M+H",         "[M+H]+"),
    ("M-H",         "[M-H]-"),
    ("M+K",         "[M+K]+"),
]

# Trailing adduct, either already bracketed or bare, at the end of the string.
_ADDUCT_TAIL = re.compile(
    r"""[\s;,"']*                     # separator before the adduct
        (?P<adduct>
            \[?\d*M                   # optional [ , optional multimer count, M
            (?:\s*[+-]\s*\d*(?:\(?[A-Za-z0-9]+\)?))+   # +X / -X terms, also -2(H2O)
            \]?[+-]?                  # optional ] and charge
        )
        [\s"']*$                      # trailing junk
    """,
    re.IGNORECASE | re.VERBOSE,
)


def normalize_adduct(text: Optional[str]) -> str:
    """Map a raw adduct surface form onto its canonical bracket form.

    `M + H` -> `[M+H]+`, `M-H2O+H` -> `[M+H-H2O]+`. An unrecognised but
    well-formed adduct is returned with whitespace tidied rather than dropped,
    because an unknown adduct is still information; it just isn't canonical.
    """
    if not text:
        return ""
    s = re.sub(r"\s+", "", str(text)).strip("[]")
    s = s.rstrip("+-") if s.endswith(("]+", "]-")) else s
    core = s.strip("[]").rstrip("+-") if s.startswith("[") else s.rstrip("+-")
    for surface, canonical in _ADDUCT_TABLE:
        if core.lower() == surface.lower():
            return canonical
    tidy = re.sub(r"\s*([+-])\s*", r"\1", str(text)).strip(_WS + "\"'")
    return tidy


def extract_adduct(text: Any) -> tuple[str, str]:
    """Split a trailing adduct off a raw annotation.

    Returns (remainder, canonical_adduct). The label itself loses its adduct in
    the annotation_rules pre-pass; here the adduct is canonicalised for its own
    column, and the remainder is what the library-match parser reads.
    """
    if text is None:
        return "", ""
    s = str(text)
    m = _ADDUCT_TAIL.search(s)
    if not m:
        return s, ""
    raw = m.group("adduct")
    # Guard against matching an ordinary word: an adduct needs M and a sign.
    if not re.search(r"\d*M", raw, re.I) or not re.search(r"[+-]", raw):
        return s, ""
    canonical = normalize_adduct(raw)
    if not canonical:
        return s, ""
    remainder = s[: m.start()].rstrip(_WS + ";,\"'")
    return remainder, canonical


# ---------------------------------------------------------------------------
# Delta mass and its predicted formulas
# ---------------------------------------------------------------------------
# Both punctuation variants occur: "delta mass: 71.037 Da" and "delta mass 110.0725".
_DELTA_MASS = re.compile(r"delta\s+mass[:\s]*(-?[0-9]+(?:\.[0-9]+)?)", re.I)

# "/" is inside the class on purpose: without it, "putative formula: N/A"
# captures just "N" and sails past the N/A guard as a nitrogen atom.
_PUTATIVE_FORMULA = re.compile(r"putative\s+formula:\s*([A-Za-z0-9\-/]+)", re.I)

# "sirius atomic difference: 10C, 15H, 1N, 2O" -- counts precede element symbols
# and may be negative ("-1O" means one oxygen fewer than the parent).
def _atomic_diff(tool: str) -> re.Pattern:
    return re.compile(rf"{tool}\s+atomic\s+difference:\s*([^;)\"]+)", re.I)


_SIRIUS = _atomic_diff("sirius")
_BUDDY = _atomic_diff("buddy")
_LITERATURE = _atomic_diff("literature")

# "putative explanation: tyrosine" -- the library's explanation of the delta mass.
_EXPLANATION = re.compile(r"putative\s+explanation:\s*([^)\"]+)", re.I)

# "spectral library match to CCMSLIB00005435566, taurocholic acid": the matched
# spectrum id, then its compound name, which runs to the next known key or to
# the closing ")" of the parenthetical. The name can itself contain parentheses
# and quotes (IUPAC names), which is why the stop is anchored at the end.
_LIB_MATCH = re.compile(
    r"spectral\s+library\s+match\s+to\s+(CCMSLIB\d+)\s*,\s*(.*?)"
    r"(?=;\s*(?:putative\s+explanation|sirius\s+atomic|buddy\s+atomic"
    r"|literature\s+atomic|delta\s+mass)\b|\)\s*\"*\s*$)",
    re.I | re.S,
)

_ATOM_TOKEN = re.compile(r"(-?\d+)\s*([A-Z][a-z]?)")

# Hill order: carbon first, hydrogen second, everything else alphabetical.
def _hill_key(sym: str) -> tuple:
    if sym == "C":
        return (0, "")
    if sym == "H":
        return (1, "")
    return (2, sym)


def atoms_to_formula(atom_text: Optional[str]) -> str:
    """Convert an atom-count list into a Hill-ordered formula string.

    `10C, 15H, 1N, 2O` -> `C10H15NO2`
    `6C, 14H, -1O, 1Si` -> `C6H14O-1Si`

    Negative counts are kept, not dropped: a delta of "one oxygen fewer" is a
    real and common modification, and silently discarding the sign would turn a
    dehydroxylation into a hydroxylation. A count of 1 is written bare, as in
    ordinary chemical notation.
    """
    if not atom_text:
        return ""
    counts: Dict[str, int] = {}
    for num, sym in _ATOM_TOKEN.findall(str(atom_text)):
        counts[sym] = counts.get(sym, 0) + int(num)
    if not counts:
        return ""
    out = []
    for sym in sorted(counts, key=_hill_key):
        n = counts[sym]
        if n == 0:
            continue
        out.append(sym if n == 1 else f"{sym}{n}")
    return "".join(out)


def _first(pat: re.Pattern, s: str) -> str:
    m = pat.search(s)
    if not m:
        return ""
    val = m.group(1).strip(_WS + ".,;")
    return "" if val.upper() in ("N/A", "NA", "") else val


def parse_fields(text: Any) -> Dict[str, str]:
    """Extract the facts a cleaned label leaves out, one column each.

    adduct              trailing adduct, canonicalised
    delta_mass          mass shift from the parent compound (sign kept)
    delta_formula       the library's own "putative formula" for that shift
    sirius_formula,
    buddy_formula,
    literature_formula  each tool's predicted delta formula, Hill notation
    putative_explanation  the library's explanation of the shift
    matched_spectrum_id, match_name
                        from "spectral library match to CCMSLIB..., <name>";
                        the name is cleaned with make_modified_annotation

    Values are reported as the library wrote them. When tools give different
    formulas, both are kept side by side; nothing is reconciled here.
    """
    s = "" if text is None else str(text)
    fields = {k: "" for k in FIELD_NAMES}

    remainder, adduct = extract_adduct(s)
    fields["adduct"] = adduct

    fields["delta_mass"] = _first(_DELTA_MASS, s)
    fields["delta_formula"] = _first(_PUTATIVE_FORMULA, s)
    fields["sirius_formula"] = atoms_to_formula(_first(_SIRIUS, s))
    fields["buddy_formula"] = atoms_to_formula(_first(_BUDDY, s))
    fields["literature_formula"] = atoms_to_formula(_first(_LITERATURE, s))

    fields["putative_explanation"] = _first(_EXPLANATION, s)

    m = _LIB_MATCH.search(remainder)
    if m:
        fields["matched_spectrum_id"] = m.group(1)
        fields["match_name"] = make_modified_annotation(m.group(2)) or ""
    return fields


def parse_fields_vec(values: Iterable[Any]) -> List[Dict[str, str]]:
    """Apply parse_fields over a sequence."""
    return [parse_fields(v) for v in values]


# ---------------------------------------------------------------------------
if __name__ == "__main__":
    cases = [
        ("Conjugate of Piperic acid (delta mass: 71.037 Da; putative annotation: N/A; putative formula: C3H5NO)",
         {"delta_mass": "71.037", "delta_formula": "C3H5NO", "putative_explanation": ""}),
        ('"Candidate Carnitine (delta mass 110.0725; sirius atomic difference: 7C, 10H, 1O; buddy atomic difference: 7C, 10H, 1O; literature atomic difference: 7C, 10H, 1O; putative explanation: CAR C7:1)"',
         {"delta_mass": "110.0725", "sirius_formula": "C7H10O", "buddy_formula": "C7H10O", "putative_explanation": "CAR C7:1"}),
        ('"Candidate Carnitine (delta mass 98.0911; sirius atomic difference: 6C, 14H, -1O, 1Si)"',
         {"sirius_formula": "C6H14O-1Si", "buddy_formula": ""}),
        ("3-hydroxylauroyl alanine [M+H]+", {"adduct": "[M+H]+"}),
        ("taurodeoxycholic acid M-H", {"adduct": "[M-H]-"}),
        ("Thr-DCA 2M-H", {"adduct": "[2M-H]-"}),
        ("PC(18:2/0:0); [M+H]+ C26H51N1O7P1", {"adduct": ""}),   # formula follows, not a tail
        ("Conjugate of 10-HYDROXYDECANOIC ACID (delta mass: 41.9932 Da; putative annotation: N/A; putative formula: C2H2O-1S)",
         {"delta_formula": "C2H2O-1S"}),
        ("glycocholic acid M-2(H2O)+H", {"adduct": "[M+H-2H2O]+"}),
        ('"Candidate Trihydroxylated bile acid (delta mass 644.2751; sirius atomic difference: 23C, 40H, 12N, 8O, 1S; '
         'buddy atomic difference: 37C, 36H, 6N, 5O; spectral library match to CCMSLIB00005435566, taurocholic acid)" M+H',
         {"adduct": "[M+H]+", "matched_spectrum_id": "CCMSLIB00005435566", "match_name": "taurocholic acid"}),
        ("kynurenic acid", {"adduct": "", "delta_mass": "", "match_name": ""}),
    ]
    bad = 0
    for raw, expect in cases:
        got = parse_fields(raw)
        for k, v in expect.items():
            if got[k] != v:
                bad += 1
                print(f"FAIL {k}: expected {v!r} got {got[k]!r}\n  raw: {raw[:80]}")
    assert atoms_to_formula("10C, 15H, 1N, 2O") == "C10H15NO2"
    assert atoms_to_formula("2O, 1N") == "NO2"
    assert atoms_to_formula("") == ""
    assert normalize_adduct("M + H") == "[M+H]+"
    assert normalize_adduct("[M+H]+") == "[M+H]+"
    print("annotation_fields.py self-check:", "PASSED" if bad == 0 else f"{bad} FAILURES")
