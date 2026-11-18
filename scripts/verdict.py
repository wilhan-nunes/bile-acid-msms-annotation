"""Bile-acid consistency verdict -- the decision matrix from references/dust_region_rules.md §3.

This is the one place that turns these facts into a call:

    pair_present  -- a core-class screening query fired (the dehydrated-core ion pair)
    dust_passes   -- >= min_ions odd-mass ring-derived ions in the dust window
    pair_relaxed  -- the pair passed only under the adapted 1 % floor, not the published 5 %
                     ([Adaptation-2026-10-18]): a "relaxed gate" pass. The core call and the
                     overall tier are capped at `tentative` (cap_scope "core_call"); Steps 2-10
                     still run and each later claim is graded on its own evidence
    step0_hit     -- the Step 0 screen (core_loss_screen.py) found a core neutral loss or, in
                     negative mode, a cargo anion: bile-acid evidence that does not depend on the
                     ion form, capped at `tentative` [Benchmark201]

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
BILE_ACID_LIKE_STEP0 = "bile_acid_like_step0"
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
    # What max_tier caps. None: the verdict's own ceiling, applied as cap_tier documents.
    # "core_call": a relaxed-gate pass -- only the core (bile-acid) call and the overall /
    # verdict-box tier; Steps 2-10 continue and are graded on their own evidence.
    cap_scope: Optional[str] = None

    def to_dict(self) -> dict:
        return dict(self.__dict__)


def decide_verdict(pair_present: bool, dust_passes: bool, step0_hit: bool = False,
                   pair_relaxed: bool = False) -> Verdict:
    """The decision matrix. Called only when the dust region could be assessed.

    Rows (dust_region_rules.md §3; the last row split by SKILL.md Step 0):
      pair present, dust passes   -> bile acid; graded by the normal tiers
      pair present, dust fails    -> STILL a bile acid; dust-ratio rules cannot fire
      pair absent,  dust passes   -> bile-acid-like from dust alone; at most 'tentative';
                                     bile-alcohol / non-bile-acid-steroid checks required
      pair absent,  dust fails,
        Step 0 core loss found    -> bile-acid-like from the core neutral loss; at most 'tentative'
        no core loss              -> NOT_CONSISTENT_MESSAGE; no structure proposed

    A pair that passes only below the published 5 % floor (pair_relaxed) keeps its row; the core
    call and the overall tier are capped at 'tentative' (the published FDR/FNR do not cover it),
    and nothing else changes: the analysis continues through Steps 2-10 as after a published-floor
    pass (cap_scope "core_call").
    """
    verdict = _decide(pair_present, dust_passes, step0_hit)
    if pair_present and pair_relaxed:
        verdict.max_tier = cap_tier("tentative", verdict)
        verdict.cap_scope = "core_call"
        verdict.reason += ("; the pair passed only under the adapted 1 % floor (published floor 5 %), a "
                           "relaxed-gate pass: the core (bile-acid) call and the overall / verdict-box tier "
                           "are capped at 'tentative' [Adaptation-2026-10-18]. Nothing is skipped: Steps 2-10 "
                           "(hydroxyl count, cargo, carbon number, position tree or fingerprint / dust-ratio "
                           "fallback, Section 10 final structures) continue exactly as after a published-floor "
                           "pass, each later claim graded on its own evidence")
        verdict.required_checks.append("state each pair ion's intensity and that the published 5 % floor "
                                       "was not met; the published FDR does not apply to the core call "
                                       "(the cap covers the core call and overall tier only; Steps 2-10 "
                                       "continue)")
    return verdict


def _decide(pair_present: bool, dust_passes: bool, step0_hit: bool) -> Verdict:
    if pair_present and dust_passes:
        return Verdict(
            label=BILE_ACID,
            max_tier="confirmed",
            reason="diagnostic core-ion pair present and the dust region passes; graded with the normal tiers",
        )
    if pair_present:
        # The class rests on the pair alone, so it is capped below 'confirmed'.
        return Verdict(
            label=BILE_ACID,
            max_tier="probable",
            reason=("diagnostic core-ion pair present but the dust region did not pass: still a bile acid, "
                    "but every dust-ratio rule cannot fire (likely cause: energy diverted to the cargo)"),
        )
    if dust_passes:
        return Verdict(
            label=BILE_ACID_LIKE_DUST_ONLY,
            max_tier="tentative",
            reason=("no core-class screening query matched; bile-acid-like from the dust region alone, "
                    "which cannot separate a bile acid from a bile alcohol"),
            required_checks=[
                "bile-alcohol confound (diagnostic_core_ions.md §3)",
                "non-bile-acid-steroid confound (diagnostic_core_ions.md §3, "
                "hydroxylation_position_rules.md §D last rows)",
            ],
        )
    if step0_hit:
        return step0_verdict("no core-class screening query matched and the dust region does not pass, but "
                             "the Step 0 screen found a dehydrated-core neutral loss")
    return Verdict(
        label=NOT_CONSISTENT,
        max_tier="unresolved",
        reason=("no core-class screening query matched, the dust region does not pass and the Step 0 screen "
                "found no core neutral loss; no structure proposed"),
        message=NOT_CONSISTENT_MESSAGE,
    )


def step0_verdict(reason: str) -> Verdict:
    """Bile-acid-like on Step 0 evidence alone (core neutral loss or cargo anion)."""
    return Verdict(
        label=BILE_ACID_LIKE_STEP0,
        max_tier="tentative",
        reason=reason + "; every call resting on it is capped at 'tentative' [Benchmark201]",
        required_checks=[
            "hydroxyl count from the core-loss rung cross-checked against Step 2 (a disagreement is a conflict)",
            "cargo named only when >= 2 independent ions support it (SKILL.md Step 3, cargo rule b)",
        ],
    )


def negative_mode_verdict(step0_hit: bool = False) -> Verdict:
    """Gate: the specialist's rules were built in positive mode and are not applied silently.

    The Step 0 core loss and the cargo anions do apply in negative mode; with either, the
    spectrum is bile-acid-like at 'tentative' at most. With neither, the call stays unresolved
    (and the user is asked whether positive-mode data exist), never 'not a bile acid'."""
    if step0_hit:
        return step0_verdict("negative-mode input: the positive-mode pair, dust and ammonium rules do not "
                             "apply, but the Step 0 screen found a core neutral loss or a cargo anion")
    return Verdict(
        label=UNRESOLVED,
        max_tier="tentative",
        reason=("negative-mode input: the core-pair, dust and ammonium rules were derived in positive mode "
                "and are not validated here, and the Step 0 screen found neither a core neutral loss nor a "
                "cargo anion"),
        message=("No positive-mode-derived rule applies to this spectrum. This is a statement about the "
                 "rules, not about the compound."),
        required_checks=["ask the user whether positive-mode data exist for this feature"],
    )


def not_assessable_verdict(reason: str) -> Verdict:
    """Gate: the dust region could not be assessed at all (no peaks, no precursor context)."""
    return Verdict(label=UNRESOLVED, max_tier="unresolved", reason=reason)


def cap_tier(requested: str, verdict: Verdict) -> str:
    """`requested`, lowered to the verdict's ceiling: never above `verdict.max_tier`.

    Apply it to the calls the verdict governs. With cap_scope "core_call" (a relaxed-gate pass)
    that is the core (bile-acid) call and the overall / verdict-box tier only; hydroxyl count,
    cargo, carbon number and position calls are graded on their own evidence and their own
    caps (SKILL.md Steps 2-10), not lowered by this function."""
    return TIERS[min(TIERS.index(requested), TIERS.index(verdict.max_tier))]
