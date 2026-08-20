"""Turn a set of satisfied query names into a putative isomer call.

Ported from wilhan-nunes/streamlit-Multi-Step-MassQL `tree_classifier.py`:
enumerate every root-to-leaf path in the classification tree, keep the longest
path whose every node the scan satisfied, and do that independently per
top-level category. More than one surviving category is a flag, not a call --
it usually means a chimeric or co-isolated spectrum.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Iterator, Optional


def enumerate_paths(node: dict, prefix: Optional[list[str]] = None) -> Iterator[list[str]]:
    """Yield every root-to-node path, including partial (internal) ones.

    Partial paths matter: a spectrum that satisfies stage1 and stage2 but no
    isomer rule should still be reported as "dihydroxy, isomer unresolved"
    rather than as no match at all.
    """
    prefix = prefix or []
    for name, children in (node or {}).items():
        path = prefix + [name]
        yield path
        if children:
            yield from enumerate_paths(children, path)


@dataclass
class CategoryResult:
    category: str
    path: list[str]
    terminal: str
    is_leaf: bool
    unresolved_children: list[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        return {
            "category": self.category,
            "path": self.path,
            "terminal": self.terminal,
            "is_leaf": self.is_leaf,
            "unresolved_children": self.unresolved_children,
        }


@dataclass
class Classification:
    matched: list[CategoryResult] = field(default_factory=list)
    chimeric: bool = False

    @property
    def call(self) -> Optional[str]:
        """The single putative isomer bin, or None if there isn't exactly one."""
        if len(self.matched) == 1:
            return self.matched[0].terminal
        return None

    def to_dict(self) -> dict:
        return {
            "call": self.call,
            "chimeric": self.chimeric,
            "matched": [m.to_dict() for m in self.matched],
        }


def _children_of(tree: dict, path: list[str]) -> dict:
    node = tree
    for step in path:
        node = (node or {}).get(step, {})
    return node or {}


def check_classification_paths(passed_queries, tree: dict) -> Classification:
    """Find the most specific satisfied path per top-level category."""
    passed = set(passed_queries)
    classification = Classification()

    for category, children in tree.items():
        best: Optional[list[str]] = None
        for path in enumerate_paths(children):
            if all(node in passed for node in path):
                if best is None or len(path) > len(best):
                    best = path
        if best is None:
            continue

        full_path = [category] + best
        remaining = _children_of(tree, full_path)
        classification.matched.append(
            CategoryResult(
                category=category,
                path=full_path,
                terminal=best[-1],
                is_leaf=not remaining,
                unresolved_children=sorted(remaining.keys()),
            )
        )

    classification.chimeric = len(classification.matched) > 1
    return classification
