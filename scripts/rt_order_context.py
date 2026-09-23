"""RT-order corroboration among already-identified bile acids in the same LC-MS run.

Rule (`references/stereochemistry_and_caveats.md` §1b): retention time alone never
identifies a compound (§1/§5's standing caveat still holds), but *within the same run*
(same FILENAME, same fixed gradient), a set of already-identified bile acids elutes in a
fixed order. If a query spectrum's RT falls between two known, RT-ordered library
compounds, and independent fragment evidence already points to a specific candidate
identity, the candidate being chromatographically consistent with that bracketing
position is corroborating evidence -- never standalone, never above the tier the
fragment evidence itself supports, and only when the query spectrum was acquired on the
same file/method as the library entries (cross-run RT is not comparable).

Data source: `references/rt_order_reference.json`, distilled from
`assets/orbitrap-library/Bile_Acid_Orbitrap_Reference_Library_BileAcidsOnly.mgf`
(itself filtered from the specialist-annotated `Bile_Acid_Orbitrap_Reference_Library.mgf`
to remove lipids/PEGs/phthalates/unlabeled entries -- see that file's `_provenance` field).
"""

from __future__ import annotations

import argparse
import json
import os
from dataclasses import dataclass, field
from typing import Optional

_DEFAULT_TABLE = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "references", "rt_order_reference.json",
)


@dataclass
class RTOrderContext:
    state: str  # "bracketed" | "before_first" | "after_last" | "run_not_in_library" | "exact_or_near_match"
    filename: str
    query_rt_min: Optional[float] = None
    previous: Optional[dict] = None
    next: Optional[dict] = None
    nearest: Optional[dict] = None
    all_in_run: list = field(default_factory=list)
    note: str = ""

    def to_dict(self) -> dict:
        return dict(self.__dict__)


def load_table(path: str = _DEFAULT_TABLE) -> dict:
    with open(path) as f:
        return json.load(f)


def rt_order_context(filename: str, query_rt_min: float, table: Optional[dict] = None,
                      near_tol_min: float = 0.05) -> RTOrderContext:
    """Where does `query_rt_min` fall among the known, RT-ordered bile acids in `filename`?

    Returns bracketing neighbours (for the "falls between compound A and compound C"
    check) -- it does NOT decide identity. That judgment belongs to the annotation
    workflow, weighed against the fragment-ion evidence per §1b.
    """
    table = table or load_table()
    by_file = table.get("by_file", {})

    if filename not in by_file:
        return RTOrderContext(
            state="run_not_in_library", filename=filename, query_rt_min=query_rt_min,
            note="This FILENAME has no entries in the RT-order reference table -- "
                 "no same-run RT-order corroboration is possible for this spectrum.",
        )

    compounds = by_file[filename]["compounds"]
    if not compounds:
        return RTOrderContext(state="run_not_in_library", filename=filename,
                               query_rt_min=query_rt_min,
                               note="Run is in the table but has no bile-acid-like entries.")

    for c in compounds:
        if abs(c["retention_time_min"] - query_rt_min) <= near_tol_min:
            return RTOrderContext(
                state="exact_or_near_match", filename=filename, query_rt_min=query_rt_min,
                nearest=c, all_in_run=compounds,
                note=f"Query RT is within {near_tol_min} min of an already-identified "
                     f"compound in this same run ({c['compound_name']!r} at "
                     f"{c['retention_time_min']:.2f} min) -- check whether this is the "
                     "same feature (in which case it is a match, not RT-order corroboration) "
                     "before using it as a bracketing pair.",
            )

    before = [c for c in compounds if c["retention_time_min"] < query_rt_min]
    after = [c for c in compounds if c["retention_time_min"] > query_rt_min]

    if before and after:
        return RTOrderContext(
            state="bracketed", filename=filename, query_rt_min=query_rt_min,
            previous=before[-1], next=after[0], all_in_run=compounds,
            note=(f"Query RT ({query_rt_min:.2f} min) falls between "
                  f"{before[-1]['compound_name']!r} ({before[-1]['retention_time_min']:.2f} min) "
                  f"and {after[0]['compound_name']!r} ({after[0]['retention_time_min']:.2f} min) "
                  "in this run. Use ONLY as corroboration for a candidate identity already "
                  "supported by fragment evidence -- if the candidate's expected elution "
                  "order relative to these two neighbours matches, note it as supporting; "
                  "if it conflicts, note it as a conflict to resolve, not to override the "
                  "fragment-based call."),
        )
    if not before:
        return RTOrderContext(
            state="before_first", filename=filename, query_rt_min=query_rt_min,
            next=after[0] if after else None, all_in_run=compounds,
            note="Query RT is earlier than every already-identified compound in this run -- "
                 "no bracketing pair; at most an ordering relative to the single earliest entry.",
        )
    return RTOrderContext(
        state="after_last", filename=filename, query_rt_min=query_rt_min,
        previous=before[-1] if before else None, all_in_run=compounds,
        note="Query RT is later than every already-identified compound in this run -- "
             "no bracketing pair; at most an ordering relative to the single latest entry.",
    )


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--filename", required=True,
                   help="FILENAME as it appears in the RT-order table, e.g. BAXplate23_A8.mzML")
    p.add_argument("--rt", type=float, required=True, dest="rt_min",
                   help="query spectrum's retention time, in minutes")
    p.add_argument("--table", default=_DEFAULT_TABLE, help="path to rt_order_reference.json")
    p.add_argument("--json", dest="json_out", action="store_true", help="print JSON instead of text")
    return p


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    table = load_table(args.table)
    ctx = rt_order_context(args.filename, args.rt_min, table=table)
    if args.json_out:
        print(json.dumps(ctx.to_dict(), indent=2))
    else:
        print(f"[{ctx.state}] {args.filename} @ {args.rt_min} min")
        print(ctx.note)
        if ctx.previous:
            print(f"  previous: {ctx.previous['compound_name']} "
                  f"({ctx.previous['retention_time_min']:.2f} min, {ctx.previous['confidence']})")
        if ctx.next:
            print(f"  next:     {ctx.next['compound_name']} "
                  f"({ctx.next['retention_time_min']:.2f} min, {ctx.next['confidence']})")
        if ctx.nearest:
            print(f"  nearest:  {ctx.nearest['compound_name']} "
                  f"({ctx.nearest['retention_time_min']:.2f} min, {ctx.nearest['confidence']})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
