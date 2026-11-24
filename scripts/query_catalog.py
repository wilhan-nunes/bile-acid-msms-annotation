"""Loads the three rule sources: the isomer query catalog, the core-class
screening queries, and the classification tree.

Paths resolve relative to the repository root (the directory containing
`massql_queries/`), discovered by walking up from this file, so the scripts work
regardless of the working directory they are invoked from.
"""

from __future__ import annotations

import csv
import os
import re
from functools import lru_cache
from typing import Optional

import yaml

from msql_eval import normalize_query

SCRIPTS_DIR = os.path.dirname(os.path.abspath(__file__))
TREE_PATH = os.path.join(SCRIPTS_DIR, "bile_acid_tree.yaml")
RULES_DIR = os.path.join(SCRIPTS_DIR, "rules")

ISOMER_QUERIES_FILENAME = "massql_queries.yaml"
CORE_SCREEN_FILENAME = "BA track sheet - PostMN MassQL table.tsv"

# Adaptation of the published C24 core-pair queries ([TrackSheet] rows, from [Mohanty2026-AC]),
# decided by the skill owner on 2026-10-18 ([Adaptation-2026-10-18]): the intensity floor on both
# ions is lowered from INTENSITYPERCENT=5 to 1. The rule file keeps the published 5 %; the
# adaptation is applied here, at load time, so the original reference stays verbatim. The
# published FDR/FNR were measured at 5 %, so a pair that passes only below 5 % is a "relaxed gate"
# pass and is capped at `tentative` (verdict.py; [Benchmark201]: pair gate ~30 % sensitive at 5 %,
# ~51 % at 1 %, false-positive rate at 1 % not measured).
PUBLISHED_PAIR_FLOOR_PCT = 5.0
ADAPTED_PAIR_FLOOR_PCT = 1.0
PAIR_FLOOR_ADAPTED = ("C24 - Nonhydroxy", "C24 - Monohydroxy", "C24 - Dihydroxy", "C24 - Trihydroxy",
                      "C24 - Tetrahydroxy", "C24 - Pentahydroxy")
_FLOOR_RE = re.compile(r"INTENSITYPERCENT=5(?![0-9.])")


def adapt_pair_floor(name: str, query: str) -> str:
    """The query as executed: the published one, with the [Adaptation-2026-10-18] floor applied."""
    if name not in PAIR_FLOOR_ADAPTED:
        return query
    return _FLOOR_RE.sub(f"INTENSITYPERCENT={ADAPTED_PAIR_FLOOR_PCT:g}", query)


# Precursor bound for the C28 bile-alcohol queries. The published rows constrain only two low-mass
# side-chain ions (m/z 121-143), so a scan whose own precursor is that small (e.g. precursor 139.11)
# satisfies them trivially; 605 such spectra (precursor < m/z 300) were called C28 bile alcohols.
# A C28 trihydroxy bile alcohol is ~434 Da, so the executed query also requires a precursor in
# [C28_PRECURSOR_MIN, C28_PRECURSOR_MAX]. The lower bound sits below [M+H-3H2O]+ (~381) to keep
# in-source water losses. Applied at load time; `published=True` keeps the rule file verbatim.
C28_QUERIES = ("C28 alcohol - 1OH", "C28 alcohol - 2OH", "C28 alcohol - 3OH")
C28_PRECURSOR_MIN = 350
C28_PRECURSOR_MAX = 2000


def adapt_c28_precursor(name: str, query: str) -> str:
    """The query as executed: C28 rows gain `MS2PREC=X AND X=range(min,max)` (a valid MassQL form)."""
    if name not in C28_QUERIES or "MS2PREC=X" in query:
        return query
    return query.replace(" WHERE ", f" WHERE MS2PREC=X AND X=range(min={C28_PRECURSOR_MIN},"
                                    f"max={C28_PRECURSOR_MAX}) AND ", 1)


def resolve_rule_file(filename: str) -> str:
    """Locate a rule file inside the skill.

    The skill owns its rules: `scripts/rules/` is the single source of truth, so
    the skill behaves identically whether it runs inside this repository or is
    unpacked somewhere else entirely. Edit the files there to change behaviour.
    """
    path = os.path.join(RULES_DIR, filename)
    if not os.path.exists(path):
        raise FileNotFoundError(
            f"rule file {filename!r} is missing from {RULES_DIR}. "
            "The skill cannot run without it."
        )
    return path


@lru_cache(maxsize=None)
def load_isomer_queries(path: Optional[str] = None) -> dict[str, str]:
    """The stage1 / stage2 / isomer-discriminating catalog."""
    path = path or resolve_rule_file(ISOMER_QUERIES_FILENAME)
    with open(path, "r", encoding="utf-8") as handle:
        data = yaml.safe_load(handle)

    queries = data.get("ALL_MASSQL_QUERIES")
    if not queries:
        raise ValueError(f"{path} has no ALL_MASSQL_QUERIES key")

    return {name: normalize_query(query) for name, query in queries.items()}


@lru_cache(maxsize=None)
def load_core_screen_queries(path: Optional[str] = None, published: bool = False) -> dict[str, str]:
    """Core-carbon/hydroxylation-class screening queries from the track sheet.

    These are the broad screen (C23/C24/C27/aceto/C24-alkamine/C28-alcohol)
    used to decide whether a scan is worth full isomer interrogation at all.
    The C24 pair queries are returned with the [Adaptation-2026-10-18] 1 % floor;
    `published=True` returns the table exactly as written.
    """
    path = path or resolve_rule_file(CORE_SCREEN_FILENAME)
    queries: dict[str, str] = {}
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            name = (row.get("Bile acid core") or "").strip()
            query = (row.get("Query") or "").strip()
            if name and query:
                query = normalize_query(query)
                queries[name] = query if published else adapt_c28_precursor(name, adapt_pair_floor(name, query))

    if not queries:
        raise ValueError(f"no queries parsed from {path}")
    return queries


@lru_cache(maxsize=None)
def load_tree(path: Optional[str] = None) -> dict:
    with open(path or TREE_PATH, "r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def validate_tree_against_catalog(tree: Optional[dict] = None,
                                  queries: Optional[dict[str, str]] = None) -> list[str]:
    """Return tree node names that have no matching query.

    Top-level category names are grouping labels and are exempt. Anything else
    missing means the tree would silently never reach that branch.
    """
    tree = tree if tree is not None else load_tree()
    queries = queries if queries is not None else load_isomer_queries()

    missing: list[str] = []

    def walk(node: dict):
        for name, children in (node or {}).items():
            if name not in queries:
                missing.append(name)
            walk(children)

    for category, children in tree.items():
        walk(children)

    return missing
