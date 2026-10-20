#!/usr/bin/env python3
"""pubchem_enrich.py -- messy compound name in, cleaned name + PubChem facts out.

Two ways in, no instructions needed for either:

  names     a string, a list, or a text file with one name per line
  a table   a library-hits file (GNPS library search, MZmine, MS-DIAL, ...) as
            CSV / TSV / XLSX. The compound-name column is found, InChIKey and
            SMILES columns are used as lookup keys when present, every original
            column and the row order are kept, and the new columns are added on
            the right.

    from pubchem_enrich import enrich, enrich_table
    enrich("ferulic acid CollisionEnergy:205060")
    header, rows, info = enrich_table("merged_results_with_gnps.tsv")

    python3 pubchem_enrich.py "ferulic acid CollisionEnergy:205060"
    python3 pubchem_enrich.py --file messy_names.txt --out enriched.csv
    python3 pubchem_enrich.py --file merged_results_with_gnps.tsv      # -> merged_results_with_gnps_cleaned.csv

Each row of the result:

    input                raw string exactly as given (names only; a table keeps its own column)
    modified_annotation  cleaned label (annotation_rules.make_modified_annotation)
    adduct               trailing adduct, canonicalised: [M+H]+, [2M-H]-, ...
    delta_mass           mass shift from the parent compound, in Da
    delta_formula        library's own "putative formula" for that shift
    sirius_formula       SIRIUS predicted delta formula, Hill notation
    buddy_formula        BUDDY predicted delta formula, Hill notation
    literature_formula   literature-derived delta formula, Hill notation
    putative_explanation the library's explanation of the delta mass
    matched_spectrum_id  CCMSLIB id from "spectral library match to ..."
    match_name           that library match's compound name, cleaned
    query                what was actually sent to PubChem (see search_normalize)
    match_via            inchikey | smiles | name | none  <- READ THIS, see below
                         (pending: not looked up yet -- --max-minutes stopped the run
                         first, or PubChem did not answer; the note says which)
    pubchem_cid
    pubchem_title        PubChem's curated common name
    molecular_formula
    monoisotopic_mass
    inchikey
    smiles
    synonyms             up to `n_synonyms`, "; " separated
    pubchem_n_records    >1 means the query matched several PubChem records
    parent_only          True when PubChem could only resolve the PARENT of a
                         conjugate or candidate (see below)
    note                 short human-readable status

WHAT match_via MEANS, AND WHY IT IS THE MOST IMPORTANT COLUMN
-------------------------------------------------------------
A PubChem hit is a database record, not evidence about your sample.

  inchikey  Structure key. Exact. The record is the compound the library
            asserted, and enrichment adds nothing but tidier metadata.
  smiles    Structure string. Near-exact, but stereochemistry and salt/parent
            handling can shift which record you land on.
  name      A TEXT SEARCH. PubChem will happily return a plausible compound for
            an ambiguous or partial name. This is a lookup convenience, not an
            identification, and it can silently return the wrong molecule.

So: enrichment never raises identification confidence. A feature annotated at
MSI level 2 or 3 is still level 2 or 3 after a PubChem record is attached, no
matter how authoritative the formula and exact mass look sitting next to it in a
table. Report the level from your spectral evidence, and keep match_via next to
any enriched field you publish.

`parent_only = True` is the same warning in a different place: for
"Piperic acid_conjugated (dm = 71.037 Da)" PubChem resolves piperic acid. The
returned formula and mass describe the PARENT, not the modified metabolite you
actually detected. Do not report them as the feature's formula or mass. A
Candidate resolved through the library's own InChIKey/SMILES is different: that
structure is the library's proposal for the candidate itself, so parent_only
stays False.

Requires only the standard library (openpyxl, if installed, adds .xlsx input).
Network access to pubchem.ncbi.nlm.nih.gov is needed for the lookup. Without it
the cleaning still works, every row's note says PubChem did not answer, and the
run ends with a PUBCHEM NOT REACHABLE line instead of "lookup complete".
"""

from __future__ import annotations

import argparse
import collections
import csv
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from annotation_rules import make_modified_annotation  # noqa: E402
from annotation_fields import parse_fields, FIELD_NAMES  # noqa: E402

__all__ = ["enrich", "enrich_table", "search_normalize", "pubchem_lookup", "read_names",
           "read_table", "guess_columns", "clean_inchikey", "clean_smiles", "summarize"]

PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"

# Requested in this order; parsing is driven by the header row PubChem returns,
# so a renamed or dropped field degrades to a missing value instead of shifting
# every column by one. PubChem has renamed SMILES fields before.
DEFAULT_PROPERTIES = ("Title", "MolecularFormula", "MonoisotopicMass", "InChIKey", "SMILES")

# PubChem asks for no more than 5 requests/second.
RATE_DELAY = 0.21

# Save the lookup cache this often, so a run that is cut off (a sandbox time
# limit, a dropped connection) loses at most this many lookups.
FLUSH_EVERY = 25

# After this many failed requests in a row, stop asking for the rest of the run:
# PubChem is not reachable from here (no network, a sandbox that only allows
# package registries, PubChem down). The remaining rows are still cleaned.
UNREACHABLE_AFTER = 3

# Row notes for lookups that did not happen. summarize() counts them by prefix.
NOTE_PENDING = "lookup not finished - run the same command again to continue"
NOTE_NO_ANSWER = "not looked up - PubChem did not answer"

RESULT_FIELDS = [
    "input", "modified_annotation",
    # structured fields recovered from the raw string (see annotation_fields.py)
    "adduct", "delta_mass", "delta_formula",
    "sirius_formula", "buddy_formula", "literature_formula",
    "putative_explanation", "matched_spectrum_id", "match_name",
    "query", "match_via", "pubchem_cid",
    "pubchem_title", "molecular_formula", "monoisotopic_mass", "inchikey",
    "smiles", "synonyms", "pubchem_n_records", "parent_only", "note",
]

_GREEK = {
    "α": "alpha", "β": "beta", "γ": "gamma", "δ": "delta",
    "ε": "epsilon", "ω": "omega",
}

# What hits tables put in an empty cell. GNPS writes "N/A"; spreadsheets "NA";
# pandas "nan". All of them mean "no value", never a structure to look up.
MISSING_TOKENS = frozenset({"", "na", "n/a", "nan", "none", "null"})
INCHIKEY_RE = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")
SMILES_RE = re.compile(r"^[A-Za-z0-9@+\-\[\]()=#$%/\\.:*~]+$")

# Column names, tried in order. Names: exact spelling first; keys: compared after
# lower-casing and dropping everything but letters and digits, so "InChIKey",
# "INCHIKEY" and "inchi_key" all match while GNPS's "InChIKey-Planar" (a
# 14-character half key) and "INCHI" (a full InChI) do not.
NAME_COLUMNS = ["compound_name", "Compound_Name", "CompoundName", "Compound Name",
                "annotation", "Annotation", "modified_annotation",
                "Metabolite name", "metabolite_name",
                "LibraryID", "Library_ID", "NAME", "Name", "name", "compound", "Compound"]
INCHIKEY_COLUMNS = ("inchikey",)
SMILES_COLUMNS = ("smiles", "canonicalsmiles", "isomericsmiles")


# ---------------------------------------------------------------------------
# Turning a display label into something PubChem can actually find
# ---------------------------------------------------------------------------
def search_normalize(label: Optional[str]) -> Optional[str]:
    """Rewrite a cleaned display label into a PubChem-searchable query.

    Cleaning and searching want different strings. `Piperic acid_conjugated
    (dm = 71.037 Da)` is the right label for a figure and a guaranteed zero-hit
    query; PubChem needs `Piperic acid`. Likewise Greek letters have to go back
    to their spelled-out forms, because PubChem indexes "beta-carotene", not
    "b-carotene".

    Returns None when nothing searchable survives -- for example a bare
    `Candidate Carnitine (dm = 98.0911 Da)`, where the only content is a mass
    shift and there is no compound name to look up at all.
    """
    if label is None:
        return None
    s = str(label)
    for g, word in _GREEK.items():
        s = s.replace(g, word)
    s = re.sub(r"^[Cc]andidate[_ -]+", "", s)
    s = re.sub(r"_conjugated\s*\(.*\)$", "", s)
    s = re.sub(r"\s*\(Δm\s*=.*\)$", "", s)
    s = re.sub(r"\s*\(delta\s*m\s*=.*\)$", "", s, flags=re.I)
    s = re.sub(r"^[Pp]utative\s+", "", s)
    s = s.strip(" \t\r\n")
    # A bare CAS number is searchable; a bare mass or an empty string is not.
    if not s or re.fullmatch(r"[\d.\s]+", s):
        return None
    return s


def _is_conjugate(label: Optional[str]) -> bool:
    return bool(label) and bool(re.search(r"_conjugated \(Δm = ", label))


def _is_candidate(label: Optional[str]) -> bool:
    return bool(label) and bool(re.match(r"^Candidate\s+", label))


def clean_inchikey(value: Any) -> Optional[str]:
    """A usable InChIKey, or None. Anything that is not a full 27-character key
    (N/A, blanks, a planar 14-character half key) is treated as missing, so the
    lookup falls through to SMILES or the name instead of failing on it."""
    if value is None:
        return None
    s = str(value).strip().upper()
    return s if INCHIKEY_RE.match(s) else None


def clean_smiles(value: Any) -> Optional[str]:
    """A usable SMILES, or None (missing tokens, blanks, text with spaces)."""
    if value is None:
        return None
    s = str(value).strip()
    if s.lower() in MISSING_TOKENS or not SMILES_RE.match(s) or not re.search(r"[A-Za-z]", s):
        return None
    return s


# ---------------------------------------------------------------------------
# HTTP + cache
# ---------------------------------------------------------------------------
class _Cache:
    """Plain JSON file on disk. Lookups are pure functions of the URL, so the
    cache never goes stale in a way that matters, and a cached run is free.
    Without it every pipeline rerun pays the full PubChem round trip again --
    which is exactly how an enrichment step ends up quietly disabled."""

    def __init__(self, path: Optional[str]):
        self.path = path
        self.data: Dict[str, Any] = {}
        self.dirty = False
        if path and os.path.exists(path):
            try:
                with open(path, encoding="utf-8") as fh:
                    self.data = json.load(fh)
            except Exception:
                self.data = {}

    def get(self, key):
        return self.data.get(key)

    def put(self, key, value):
        self.data[key] = value
        self.dirty = True

    def flush(self):
        if self.path and self.dirty:
            os.makedirs(os.path.dirname(os.path.abspath(self.path)) or ".", exist_ok=True)
            with open(self.path, "w", encoding="utf-8") as fh:
                json.dump(self.data, fh)
            self.dirty = False


class _Pending(Exception):
    """Raised when a lookup needs the network but the time budget is spent."""


class _NoAnswer(Exception):
    """Raised when a request fails without an answer about the compound: no
    network, a blocked domain, a timeout, PubChem busy. Not cached, so a rerun
    retries it."""


def _short_reason(e: BaseException) -> str:
    if isinstance(e, urllib.error.HTTPError):
        s = "HTTP {} {}".format(e.code, e.reason)
    elif isinstance(e, urllib.error.URLError):
        s = str(e.reason)
    else:
        s = "{}: {}".format(type(e).__name__, e) if str(e) else type(e).__name__
    return " ".join(s.split())[:100]


def _fetch(url: str, cache: _Cache, timeout: float = 20.0, offline: bool = False) -> Optional[str]:
    hit = cache.get(url)
    if hit is not None:
        return hit if hit != "" else None
    if offline:
        raise _Pending(url)
    time.sleep(RATE_DELAY)
    req = urllib.request.Request(url, headers={"User-Agent": "metabolite-annotation-cleanup/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            body = resp.read().decode("utf-8", errors="replace")
    except urllib.error.HTTPError as e:
        # 404 = "no such compound", a real answer worth caching. PubChem answers
        # an unparseable SMILES with 400, which is just as final.
        if e.code not in (400, 404):
            raise _NoAnswer(_short_reason(e))
        body = ""
    except Exception as e:
        raise _NoAnswer(_short_reason(e))
    cache.put(url, body)
    return body or None


def _parse_property_csv(body: str) -> Optional[Dict[str, str]]:
    """Parse PubChem's property CSV using its own header row.

    Keying on the header rather than on column position is what makes this
    survive PubChem renaming or reordering properties -- a field we no longer
    recognise simply comes back empty instead of landing in the wrong column.

    A structure query can legitimately return several records -- L-phenylalanine
    by InChIKey returns both the neutral form and the zwitterion. The first row
    is taken (PubChem orders by CID) and the count is carried through as
    pubchem_n_records, so a reader can see the choice was ambiguous rather than
    discovering it later from a formula that does not match the mass.
    """
    rows = list(csv.reader(body.splitlines()))
    if len(rows) < 2:
        return None
    header = [h.strip() for h in rows[0]]
    rec = {header[i]: rows[1][i] for i in range(min(len(header), len(rows[1])))}
    rec["_n_records"] = str(len(rows) - 1)
    return rec


# ---------------------------------------------------------------------------
# One lookup
# ---------------------------------------------------------------------------
def pubchem_lookup(
    query: Optional[str],
    inchikey: Optional[str] = None,
    smiles: Optional[str] = None,
    cache: Optional[_Cache] = None,
    properties: Sequence[str] = DEFAULT_PROPERTIES,
    n_synonyms: int = 0,
    offline: bool = False,
) -> Dict[str, Any]:
    """Resolve one compound, trying the most reliable route first.

    Order is InChIKey -> SMILES -> name, because that is strongest-evidence
    first: a structure key identifies a record, a name merely searches for one.
    The route that succeeded is returned as match_via so a downstream reader can
    tell an exact structural match from a text guess.

    offline=True answers from the cache only; a lookup that would need the
    network comes back with match_via="pending". So does a lookup whose request
    failed (no network, blocked domain, timeout); its note says why.
    """
    cache = cache if cache is not None else _Cache(None)
    prop = ",".join(properties)
    out = {k: "" for k in RESULT_FIELDS}
    out["match_via"] = "none"

    routes = []
    ik, sm = clean_inchikey(inchikey), clean_smiles(smiles)
    if ik:
        routes.append(("inchikey", "inchikey/" + urllib.parse.quote(ik, safe="")))
    if sm:
        routes.append(("smiles", "smiles/" + urllib.parse.quote(sm, safe="")))
    if query:
        routes.append(("name", "name/" + urllib.parse.quote(query, safe="")))

    try:
        for via, path in routes:
            body = _fetch("{}/compound/{}/property/{}/CSV".format(PUG, path, prop), cache,
                          offline=offline)
            if not body:
                continue
            rec = _parse_property_csv(body)
            # A SMILES PubChem does not know comes back as a record with CID 0
            # and every field empty: that is a miss, not a match.
            if not rec or (rec.get("CID") or "").strip() in ("", "0"):
                continue
            out["match_via"] = via
            out["pubchem_cid"] = rec.get("CID", "")
            out["pubchem_title"] = rec.get("Title", "")
            out["molecular_formula"] = rec.get("MolecularFormula", "")
            out["monoisotopic_mass"] = rec.get("MonoisotopicMass", "")
            out["inchikey"] = rec.get("InChIKey", "")
            out["pubchem_n_records"] = rec.get("_n_records", "")
            out["smiles"] = rec.get("SMILES") or rec.get("CanonicalSMILES") or rec.get("ConnectivitySMILES") or ""
            if n_synonyms > 0:
                syn = _fetch("{}/compound/cid/{}/synonyms/TXT".format(PUG, out["pubchem_cid"]), cache,
                             offline=offline)
                if syn:
                    names = [s.strip() for s in syn.splitlines() if s.strip()][:n_synonyms]
                    out["synonyms"] = "; ".join(names)
            return out
    except _Pending:
        out = {k: "" for k in RESULT_FIELDS}
        out["match_via"] = "pending"
        out["note"] = NOTE_PENDING
        return out
    except _NoAnswer as e:
        out = {k: "" for k in RESULT_FIELDS}
        out["match_via"] = "pending"
        out["note"] = "{} ({})".format(NOTE_NO_ANSWER, e)
        return out

    return out


# ---------------------------------------------------------------------------
# The main entry point
# ---------------------------------------------------------------------------
def enrich(
    names,
    inchikeys: Optional[Sequence[Any]] = None,
    smiles: Optional[Sequence[Any]] = None,
    cache_path: Optional[str] = "pubchem_cache.json",
    properties: Sequence[str] = DEFAULT_PROPERTIES,
    n_synonyms: int = 0,
    lookup: bool = True,
    progress: bool = False,
    max_seconds: Optional[float] = None,
) -> List[Dict[str, Any]]:
    """Clean, then optionally enrich, any collection of messy compound names.

    `names` may be a single string or any iterable of strings. Nothing else is
    required -- no feature IDs, no table, no schema. Pass `inchikeys` and/or
    `smiles` (same length) when you have them; they make the lookup exact
    instead of a text search, which is the single biggest quality difference
    available here. Missing values in them ("N/A", blanks, half keys) are fine.

    Set lookup=False to clean only, with no network access at all.

    max_seconds caps the time spent on new PubChem requests. When it runs out,
    the remaining rows are answered from the cache where possible and marked
    match_via="pending" otherwise; the cache is saved, so running the same call
    again continues where this one stopped.

    A request that fails (no network, a blocked domain, a timeout) also leaves
    its row "pending", with the reason in the note -- never "no PubChem record
    found", which would claim an answer nobody gave. After UNREACHABLE_AFTER
    failures in a row the rest of the run is answered from the cache only.
    """
    if isinstance(names, str):
        names = [names]
    names = list(names)
    n = len(names)
    ik = list(inchikeys) if inchikeys is not None else [None] * n
    sm = list(smiles) if smiles is not None else [None] * n
    if len(ik) != n or len(sm) != n:
        raise ValueError("inchikeys/smiles must be the same length as names")

    cache = _Cache(cache_path)
    seen: Dict[tuple, Dict[str, Any]] = {}
    results: List[Dict[str, Any]] = []
    start = time.monotonic()
    new_lookups = 0
    failed_in_a_row = 0
    no_answer_note = None      # set once PubChem has stopped answering

    for i, raw in enumerate(names):
        row = {k: "" for k in RESULT_FIELDS}
        row["input"] = "" if raw is None else str(raw)
        cleaned = make_modified_annotation(raw)
        row["modified_annotation"] = "" if cleaned is None else cleaned
        # Adduct / delta-mass / predicted-formula columns come from the RAW
        # string, not the cleaned label -- the cascade has already discarded
        # them by this point, and that is the whole reason they need their own
        # columns rather than a longer name.
        row.update(parse_fields(raw))
        q = search_normalize(cleaned)
        row["query"] = q or ""
        row["parent_only"] = False
        row["match_via"] = "none"

        if not lookup:
            row["note"] = "cleaned only (lookup disabled)"
            results.append(row)
            continue

        if cleaned is None:
            row["note"] = "no usable name (input rejected as junk or empty)"
            results.append(row)
            continue
        key_ik, key_sm = clean_inchikey(ik[i]), clean_smiles(sm[i])
        if q is None and not (key_ik or key_sm):
            row["note"] = "nothing searchable (mass-shift label with no compound name)"
            results.append(row)
            continue

        key = (q, key_ik, key_sm)
        if key in seen:
            hit = seen[key]
        else:
            offline = (no_answer_note is not None or
                       (max_seconds is not None and time.monotonic() - start > max_seconds))
            hit = pubchem_lookup(q, key_ik, key_sm, cache=cache,
                                 properties=properties, n_synonyms=n_synonyms, offline=offline)
            if hit["match_via"] != "pending":
                failed_in_a_row = 0
                seen[key] = hit
                new_lookups += 1
                if new_lookups % FLUSH_EVERY == 0:
                    cache.flush()
                if progress and new_lookups % 100 == 0:
                    sys.stderr.write("[pubchem] {} lookups done, row {}/{}\n".format(new_lookups, i + 1, n))
                    sys.stderr.flush()
            elif hit["note"].startswith(NOTE_NO_ANSWER):
                failed_in_a_row += 1
                if failed_in_a_row >= UNREACHABLE_AFTER and no_answer_note is None:
                    no_answer_note = hit["note"]
                    sys.stderr.write("[pubchem] {} requests in a row got no answer ({}); "
                                     "the remaining rows are cleaned without a lookup\n".format(
                                         failed_in_a_row, hit["note"][len(NOTE_NO_ANSWER) + 2:-1]))
                    sys.stderr.flush()
            elif no_answer_note is not None:
                hit = dict(hit, note=no_answer_note)   # cache-only because PubChem stopped answering

        for k in ("match_via", "pubchem_cid", "pubchem_title", "molecular_formula",
                  "monoisotopic_mass", "inchikey", "smiles", "synonyms",
                  "pubchem_n_records"):
            row[k] = hit[k]

        via = hit["match_via"]
        if via == "pending":
            row["note"] = hit["note"]
        elif via == "none":
            row["note"] = "no PubChem record found"
        elif _is_conjugate(cleaned) or (via == "name" and _is_candidate(cleaned)):
            # The name query drops the conjugation / candidate part, so a name
            # hit is the parent. A conjugate's library structure is not trusted
            # to be the conjugate either. A Candidate's own InChIKey/SMILES is
            # the library's proposal for the candidate itself, so it is not here.
            row["parent_only"] = True
            row["note"] = ("PARENT compound only - formula and mass describe the "
                           "unmodified parent, not the detected feature")
        elif via == "name":
            row["note"] = "name search - a plausible match, not an identification"
        elif _is_candidate(cleaned):
            row["note"] = "structure match ({}) - the library's proposed structure for this candidate".format(via)
        else:
            row["note"] = "structure match ({})".format(via)

        results.append(row)

    cache.flush()
    return results


# ---------------------------------------------------------------------------
# Reading names from wherever they happen to live
# ---------------------------------------------------------------------------
def _norm_col(name: Any) -> str:
    return re.sub(r"[^a-z0-9]", "", str(name).lower())


def _looks_like_table_header(first_line: str) -> bool:
    cells = first_line.rstrip("\r\n").split("\t")
    if len(cells) < 2:
        return False
    norm = {_norm_col(c) for c in cells}
    return any(_norm_col(c) in norm for c in NAME_COLUMNS)


def read_table(path: str, sheet: Optional[str] = None) -> Optional[Tuple[List[str], List[Dict[str, str]]]]:
    """Read a CSV / TSV / XLSX table as (columns, rows). Returns None when the
    file is a plain list of names (.txt with one name per line).

    Text files go through the csv module, so a field GNPS wrote as
    \"\"\"Candidate ...\"\"\" comes back as the library's own name, "Candidate ...".
    """
    ext = os.path.splitext(path)[1].lower()
    if ext in (".xlsx", ".xlsm"):
        try:
            import openpyxl  # optional
        except ImportError:
            raise SystemExit("reading .xlsx needs openpyxl (pip install openpyxl), "
                             "or save the sheet as CSV first")
        wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
        ws = wb[sheet] if sheet else wb.worksheets[0]
        it = ws.iter_rows(values_only=True)
        header = next(it, None)
        if header is None:
            return [], []
        cols = [str(c) if c is not None else "column_{}".format(i + 1) for i, c in enumerate(header)]
        rows = []
        for vals in it:
            if vals is None or all(v is None for v in vals):
                continue
            rows.append({c: ("" if v is None else str(v)) for c, v in zip(cols, vals)})
        return cols, rows

    with open(path, encoding="utf-8-sig") as fh:
        first = fh.readline()
    if ext in (".tsv", ".tab"):
        delim = "\t"
    elif ext == ".csv":
        delim = ","
    elif _looks_like_table_header(first):
        delim = "\t"          # a GNPS/MZmine export saved as .txt
    else:
        return None
    with open(path, encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delim)
        cols = list(reader.fieldnames or [])
        rows = [{c: (r.get(c) if r.get(c) is not None else "") for c in cols} for r in reader]
    return cols, rows


def _has_value(v: Any) -> bool:
    return v is not None and str(v).strip().lower() not in MISSING_TOKENS


def guess_columns(columns: Sequence[str], column: Optional[str] = None,
                  inchikey_column: Optional[str] = "auto",
                  smiles_column: Optional[str] = "auto",
                  rows: Optional[Sequence[Dict[str, Any]]] = None) -> Dict[str, Any]:
    """Pick the name column and the structure-key columns of a table.

    column: the compound-name column, or None to guess. inchikey_column and
    smiles_column: "auto" to guess, a column name, or None / "none" for no keys.
    rows: the table's rows, when available. The guess then skips a candidate
    name column that is empty in every row, and info["name_empty"] says whether
    the chosen column holds any name at all.
    """
    cols = list(columns)
    info: Dict[str, Any] = {"name": None, "name_guessed": column is None,
                            "inchikey": None, "smiles": None, "name_fallback": False,
                            "name_empty": False}
    if column is not None:
        if column not in cols:
            raise KeyError("column {!r} not in file. Columns: {}".format(column, ", ".join(cols)))
        info["name"] = column
    else:
        cands = [c for c in NAME_COLUMNS if c in cols]
        for w in (_norm_col(c) for c in NAME_COLUMNS):
            cands += [c for c in cols if _norm_col(c) == w and c not in cands]
        if rows is not None:
            filled = [c for c in cands if any(_has_value(r.get(c)) for r in rows)]
            cands = filled or cands
        hit = cands[0] if cands else None
        if hit is None and cols:
            hit, info["name_fallback"] = cols[0], True
        info["name"] = hit
    if rows is not None and info["name"] is not None:
        info["name_empty"] = not any(_has_value(r.get(info["name"])) for r in rows)

    def _key(choice, wanted):
        if choice is None or str(choice).lower() == "none":
            return None
        if choice != "auto":
            if choice not in cols:
                raise KeyError("column {!r} not in file. Columns: {}".format(choice, ", ".join(cols)))
            return choice
        return next((c for c in cols if _norm_col(c) in wanted and c != info["name"]), None)

    info["inchikey"] = _key(inchikey_column, INCHIKEY_COLUMNS)
    info["smiles"] = _key(smiles_column, SMILES_COLUMNS)
    return info


def read_names(path: str, column: Optional[str] = None) -> List[str]:
    """Pull a list of names out of a file, whatever shape it is in.

    .txt  -> one name per line
    .csv/.tsv/.xlsx -> the named column, or a guessed one

    The guess looks for the names tools actually use (compound_name,
    Compound_Name, annotation, LibraryID, NAME, ...) and falls back to the first
    column, so a single pasted column of messy strings works with no arguments.
    """
    tab = read_table(path)
    if tab is None:
        with open(path, encoding="utf-8-sig") as fh:
            return [ln.rstrip("\n\r") for ln in fh if ln.strip()]
    cols, rows = tab
    if not rows:
        return []
    info = guess_columns(cols, column, inchikey_column=None, smiles_column=None, rows=rows)
    return [r[info["name"]] for r in rows]


def enrich_table(path: str, column: Optional[str] = None,
                 inchikey_column: Optional[str] = "auto",
                 smiles_column: Optional[str] = "auto",
                 sheet: Optional[str] = None, **kwargs) -> Tuple[List[str], List[Dict[str, Any]], Dict[str, Any]]:
    """Clean and enrich every row of a hits table, keeping the table intact.

    Returns (header, rows, info): the original columns in their original order,
    then the new columns; one output row per input row, in order. A new column
    whose name already exists in the table (in any letter case -- GNPS has its
    own Adduct, Smiles, InChIKey and molecular_formula) gets a "pc_" prefix, so
    nothing the library supplied is overwritten. The raw name stays in its own
    column, so no `input` column is added. `info` says which columns were used.
    """
    tab = read_table(path, sheet=sheet)
    if tab is None:
        raise ValueError("{} is a plain list of names, not a table".format(path))
    cols, rows = tab
    info = guess_columns(cols, column, inchikey_column, smiles_column, rows=rows)
    info.update(path=path, n_rows=len(rows), n_columns=len(cols))
    names = [r.get(info["name"], "") for r in rows] if info["name"] else [""] * len(rows)
    iks = [r.get(info["inchikey"], "") for r in rows] if info["inchikey"] else None
    sms = [r.get(info["smiles"], "") for r in rows] if info["smiles"] else None
    info["n_unique_names"] = len(set(names))
    info["n_inchikey"] = sum(1 for v in (iks or []) if clean_inchikey(v))
    info["n_smiles"] = sum(1 for v in (sms or []) if clean_smiles(v))

    res = enrich(names, inchikeys=iks, smiles=sms, **kwargs)
    added = [f for f in RESULT_FIELDS if f != "input"]
    taken = {c.lower() for c in cols}
    rename = {f: ("pc_" + f if f.lower() in taken else f) for f in added}
    header = cols + [rename[f] for f in added]
    out = []
    for r, e in zip(rows, res):
        d = dict(r)
        for f in added:
            d[rename[f]] = e[f]
        out.append(d)
    info["renamed"] = {f: v for f, v in rename.items() if f != v}
    info["results"] = res
    return header, out, info


def summarize(results: Sequence[Dict[str, Any]]) -> Dict[str, Any]:
    """Counts worth reporting after a run.

    pending    rows the --max-minutes budget left for the next run
    no_answer  rows whose request failed (no_answer_reason says why)
    answered   rows PubChem actually answered: a record, or "no record"
    """
    via = collections.Counter(r["match_via"] for r in results)
    changed = sum(1 for r in results
                  if (r["modified_annotation"] or "") != str(r["input"] or "").strip())
    failed = [r["note"] for r in results if str(r["note"]).startswith(NOTE_NO_ANSWER)]
    return {
        "rows": len(results),
        "unique_names": len({r["input"] for r in results}),
        "labels_changed": changed,
        "match_via": {k: via.get(k, 0) for k in ("inchikey", "smiles", "name", "none", "pending") if via.get(k, 0) or k != "pending"},
        "parent_only": sum(1 for r in results if r["parent_only"] in (True, "True", "TRUE")),
        "pending": sum(1 for r in results if r["note"] == NOTE_PENDING),
        "no_answer": len(failed),
        "no_answer_reason": failed[0][len(NOTE_NO_ANSWER) + 2:-1] if failed else "",
        "answered": sum(1 for r in results if r["match_via"] in ("inchikey", "smiles", "name")
                        or r["note"] == "no PubChem record found"),
    }


def _status_lines(s: Dict[str, Any]) -> List[str]:
    """What the lookup did, in words a reader cannot misread."""
    lines = []
    if s["no_answer"] and not s["answered"]:
        lines.append("PUBCHEM NOT REACHABLE ({}): no lookup succeeded, so the PubChem columns are empty "
                     "for {} rows. The cleaned labels and the columns read from the names are complete. "
                     "Run the same command where pubchem.ncbi.nlm.nih.gov can be reached to fill them."
                     .format(s["no_answer_reason"], s["no_answer"]))
    elif s["no_answer"]:
        lines.append("LOOKUP NOT FINISHED: {} rows not looked up (PubChem did not answer: {}). Run the same "
                     "command again to retry them (finished lookups are cached)."
                     .format(s["no_answer"], s["no_answer_reason"]))
    if s["pending"]:
        lines.append("LOOKUP NOT FINISHED: {} rows pending. Run the same command again to continue "
                     "(finished lookups are cached).".format(s["pending"]))
    if not lines:
        lines.append("lookup complete")
    return lines


def _print_summary(s: Dict[str, Any], lookup: bool) -> None:
    print("rows: {rows} | unique names: {unique_names} | labels changed: {labels_changed}".format(**s))
    if lookup:
        print("match_via: " + ", ".join("{} {}".format(k, v) for k, v in s["match_via"].items())
              + " | parent_only: {}".format(s["parent_only"]))
        for line in _status_lines(s):
            print(line)


def _write(path: str, header: Sequence[str], rows: Iterable[Dict[str, Any]]) -> None:
    delim = "\t" if path.lower().endswith((".tsv", ".tab", ".txt")) else ","
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(header), delimiter=delim, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main(argv=None) -> int:
    p = argparse.ArgumentParser(
        description="Clean messy spectral-library compound names and enrich them from PubChem. "
                    "Give names, a text file of names, or a hits table (CSV/TSV/XLSX).")
    p.add_argument("names", nargs="*", help="one or more messy names")
    p.add_argument("--file", help="a text file (one name per line) or a hits table (csv/tsv/xlsx)")
    p.add_argument("--column", help="compound-name column of a table (guessed otherwise)")
    p.add_argument("--inchikey-column", default="auto",
                   help="InChIKey column of a table: auto (default), a column name, or none")
    p.add_argument("--smiles-column", default="auto",
                   help="SMILES column of a table: auto (default), a column name, or none")
    p.add_argument("--sheet", help="sheet name for .xlsx (default: first sheet)")
    p.add_argument("--out", help="output file (.csv, or .tsv); a table defaults to <name>_cleaned.csv")
    p.add_argument("--cache", default="pubchem_cache.json", help="cache file (default: ./pubchem_cache.json)")
    p.add_argument("--synonyms", type=int, default=0, metavar="N", help="also fetch N PubChem synonyms")
    p.add_argument("--no-lookup", action="store_true", help="clean only, no network")
    p.add_argument("--max-minutes", type=float, default=None,
                   help="stop new PubChem requests after this long; rerun to continue")
    a = p.parse_args(argv)

    # Labels contain Δ, β and α. A Windows console defaults to cp1252, which
    # cannot encode any of them, so printing a single conjugate label raises
    # UnicodeEncodeError and the whole run dies with a traceback that looks like
    # a broken tool. Force UTF-8 on the streams we print to; fall back quietly
    # on the rare stream that cannot be reconfigured.
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8", errors="replace")
        except (AttributeError, ValueError):
            pass

    lookup = not a.no_lookup
    max_seconds = a.max_minutes * 60 if a.max_minutes else None
    common = dict(cache_path=a.cache, n_synonyms=a.synonyms, lookup=lookup, max_seconds=max_seconds)

    table = read_table(a.file, sheet=a.sheet) if a.file else None
    if table is not None:
        if a.names:
            p.error("give names or a table, not both")
        stem = os.path.splitext(os.path.basename(a.file))[0]
        out = a.out or "{}_cleaned.csv".format(stem)
        cols, trows = table
        info = guess_columns(cols, a.column, a.inchikey_column, a.smiles_column, rows=trows)
        names = [r.get(info["name"], "") for r in trows] if info["name"] else []
        print("file: {} ({} rows, {} columns)".format(a.file, len(trows), len(cols)))
        print("names: column {!r}{}, {} unique".format(
            info["name"], " (guessed)" if info["name_guessed"] else "",
            len({n for n in names if _has_value(n)})))
        if info["name_fallback"]:
            print("WARNING: no usual compound-name column found; used the first column. "
                  "Rerun with --column <name> if that is wrong. Columns: " + ", ".join(cols))
        if info["name_empty"]:
            print("NOTHING TO CLEAN: column {!r} is empty in all {} rows, so this file has no compound "
                  "names (a search against your own spectra looks like this). If the names are in "
                  "another column, rerun with --column <name>. No output written.".format(
                      info["name"], len(trows)))
            return 1
        if lookup:
            keys = []
            if info["inchikey"]:
                keys.append("InChIKey from {!r} ({} usable)".format(
                    info["inchikey"], sum(1 for r in trows if clean_inchikey(r.get(info["inchikey"])))))
            if info["smiles"]:
                keys.append("SMILES from {!r} ({} usable)".format(
                    info["smiles"], sum(1 for r in trows if clean_smiles(r.get(info["smiles"])))))
            print("lookup keys: " + ("; ".join(keys) if keys else "none in the table, so names only"))
            sys.stdout.flush()
        header, rows, info = enrich_table(a.file, a.column, a.inchikey_column, a.smiles_column,
                                          sheet=a.sheet, progress=lookup, **common)
        if info["renamed"]:
            print("already in the table, so prefixed pc_: " + ", ".join(sorted(info["renamed"])))
        _write(out, header, rows)
        _print_summary(summarize(info["results"]), lookup)
        print("wrote {} rows x {} columns -> {}".format(len(rows), len(header), out))
        return 0

    names = list(a.names)
    if a.file:
        names += read_names(a.file, a.column)
    if not names:
        p.error("give at least one name, or --file")

    rows = enrich(names, progress=bool(a.out) and lookup, **common)

    if a.out:
        _write(a.out, RESULT_FIELDS, rows)
        _print_summary(summarize(rows), lookup)
        print("wrote {} rows -> {}".format(len(rows), a.out))
    else:
        for r in rows:
            print("input   : {}".format(r["input"]))
            print("cleaned : {}".format(r["modified_annotation"]))
            if lookup:
                print("pubchem : {} (CID {}) [{}]".format(
                    r["pubchem_title"] or "-", r["pubchem_cid"] or "-", r["match_via"]))
                print("formula : {}   mono mass: {}".format(
                    r["molecular_formula"] or "-", r["monoisotopic_mass"] or "-"))
                if r["synonyms"]:
                    print("synonyms: {}".format(r["synonyms"]))
                print("note    : {}".format(r["note"]))
            print("")
        if lookup:
            for line in _status_lines(summarize(rows)):
                print(line)
    return 0


if __name__ == "__main__":
    sys.exit(main())
