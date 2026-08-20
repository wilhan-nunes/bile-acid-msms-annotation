"""Loads the three rule sources: the isomer query catalog, the core-class
screening queries, and the classification tree.

Paths resolve relative to the repository root (the directory containing
`massql_queries/`), discovered by walking up from this file, so the scripts work
regardless of the working directory they are invoked from.
"""

from __future__ import annotations

import csv
import os
from functools import lru_cache
from typing import Optional

import yaml

from msql_eval import normalize_query

SCRIPTS_DIR = os.path.dirname(os.path.abspath(__file__))
TREE_PATH = os.path.join(SCRIPTS_DIR, "bile_acid_tree.yaml")
RULES_DIR = os.path.join(SCRIPTS_DIR, "rules")

ISOMER_QUERIES_FILENAME = "massql_queries.yaml"
CORE_SCREEN_FILENAME = "BA track sheet - PostMN MassQL table.tsv"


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
def load_core_screen_queries(path: Optional[str] = None) -> dict[str, str]:
    """Core-carbon/hydroxylation-class screening queries from the track sheet.

    These are the broad screen (C23/C24/C27/aceto/C24-alkylamine/C28-alcohol)
    used to decide whether a scan is worth full isomer interrogation at all.
    """
    path = path or resolve_rule_file(CORE_SCREEN_FILENAME)
    queries: dict[str, str] = {}
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            name = (row.get("Bile acid core") or "").strip()
            query = (row.get("Query") or "").strip()
            if name and query:
                queries[name] = normalize_query(query)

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
