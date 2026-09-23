"""Bile-acid consistency verdict -- the decision matrix from references/dust_region_rules.md §3.

This is the one place that turns two facts into a call:

    pair_present  -- a core-class screening query fired (the dehydrated-core ion pair)
    dust_passes   -- >= min_ions odd-mass ring-derived ions in the dust window

The surrounding gates (negative mode, dust not assessable) live in `annotate_spectrum.py`
and are NOT decided here: `decide_verdict` is only called when the dust could be assessed.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

# Wording fixed by the specialist's rule: a statement about current knowledge, not a proof.
NOT_CONSISTENT_MESSAGE = "The data are not consistent with anything we know about bile acids at the moment."

# Labels other modules key on (library reconciliation, report rendering, tests).
BILE_ACID = "bile_acid"
BILE_ACID_LIKE_DUST_ONLY = "bile_acid_like_dust_only"
NOT_CONSISTENT = "not_consistent"
UNRESOLVED = "unresolved"

TIERS = ("unresolved", "tentative", "probable", "confirmed")


@dataclass
class Verdict:
    label: str                      # one of the four labels above
    max_tier: str                   # highest confidence tier this verdict permits
    reason: str
    required_checks: list = field(default_factory=list)   # must be done before reporting
    message: Optional[str] = None   # verbatim wording for the report, when the rule fixes one

    def to_dict(self) -> dict:
        return dict(self.__dict__)


def decide_verdict(pair_present: bool, dust_passes: bool) -> Verdict:
    """The four-row matrix. Called only when the dust region could be assessed.

    Rows (dust_region_rules.md §3):
      pair present, dust passes   -> bile acid; graded by the normal tiers
      pair present, dust fails    -> STILL a bile acid; dust-ratio rules cannot fire
      pair absent,  dust passes   -> bile-acid-like from dust alone; at most 'tentative';
                                     bile-alcohol / non-bile-acid-steroid checks required
      pair absent,  dust fails    -> NOT_CONSISTENT_MESSAGE; no structure proposed

    Return a `Verdict` for each row: pick `label` from the constants above, `max_tier`
    from TIERS, a one-sentence `reason`, and -- where the reference file requires it --
    `required_checks` (a list of short strings) and/or `message`.
    """
    # TODO(human): implement the four-row decision matrix above.
    # Until this is filled in the function fails SAFE: it returns UNRESOLVED, so the
    # pipeline can never emit a confident verdict by accident.
    return Verdict(
        label=UNRESOLVED,
        max_tier="unresolved",
        reason="verdict matrix not implemented yet (verdict.decide_verdict)",
    )


def negative_mode_verdict() -> Verdict:
    """Gate: the specialist's rules were built in positive mode and are not applied silently."""
    return Verdict(
        label=UNRESOLVED,
        max_tier="tentative",
        reason=("negative-mode input: the core-pair, dust and ammonium rules were derived in positive mode "
                "and are not validated here"),
        message=("No positive-mode-derived rule applies to this spectrum. This is a statement about the "
                 "rules, not about the compound."),
    )


def not_assessable_verdict(reason: str) -> Verdict:
    """Gate: the dust region could not be assessed at all (no peaks, no precursor context)."""
    return Verdict(label=UNRESOLVED, max_tier="unresolved", reason=reason)


def cap_tier(requested: str, verdict: Verdict) -> str:
    """The tier a later step may report: never above what the verdict permits."""
    return TIERS[min(TIERS.index(requested), TIERS.index(verdict.max_tier))]
