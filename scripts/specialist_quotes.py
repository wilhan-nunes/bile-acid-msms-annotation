#!/usr/bin/env python3
"""Attach the specialist's own words, with their transcript/notebook tags, to Section 4 evidence rows.

    python3 specialist_quotes.py --context OUT/ctx.json          # list what each row would get

The quotes live in references/specialist_quotes.json, copied verbatim from the reference files.
A row gets a quote in one of three ways, in this order:

  * `quote_ids` on the row names the entries to use ([] means none -- the row opts out);
  * `kind` (passed by prefill_context.py: core_pair, dust, precursor_arithmetic, ammonium_absent);
  * by ion: every m/z of an entry is within its `tol` of an m/z in the row (confirmatory rows: the
    `mz` cell; exclusionary rows: the m/z values in `not_observed`, and for a one-ion entry only the
    first of them, since those rows name other ions in passing), in a table the entry allows,
    and for a confirmatory row at or above the entry's `min_pct`. The match with the most
    ions wins; one automatic quote per row.

The quote is appended to `interpretation` (confirmatory) or `rules_out` (exclusionary) as
' — “…”', and each tag the source does not already cite is appended to `source`. Attaching is
idempotent: a quote already in the text, or a tag already in the source, is not added twice.
prefill_context.py attaches to the rows it writes; render_report.py attaches again just before
rendering, so rows written by hand get their quotes too.
"""

from __future__ import annotations

import argparse
import html
import json
import os
import re
from functools import lru_cache

HERE = os.path.dirname(os.path.abspath(__file__))
QUOTES_PATH = os.path.join(os.path.dirname(HERE), "references", "specialist_quotes.json")
MZ_TOKEN = re.compile(r"(?<![\d.])\d{2,4}\.\d{2,}")
TEXT_FIELD = {"confirmatory": "interpretation", "exclusionary": "rules_out"}


@lru_cache(maxsize=1)
def load(path: str = QUOTES_PATH) -> dict:
    with open(path, encoding="utf-8") as fh:
        return {q["id"]: q for q in json.load(fh)["quotes"]}


def _floats(values) -> list:
    if not isinstance(values, list):
        values = [values]
    out = []
    for v in values:
        out += [float(t) for t in MZ_TOKEN.findall(str(v))]
    return out


def _pcts(row: dict) -> list:
    values = row.get("pct_base")
    values = values if isinstance(values, list) else [values]
    out = []
    for v in values:
        try:
            out.append(float(str(v).rstrip("*%")))
        except ValueError:
            out.append(None)
    return out


def match(row: dict, table: str, kind: str | None = None) -> list:
    """The quote ids this row should carry (see the module docstring for the order)."""
    quotes = load()
    if "quote_ids" in row:
        unknown = [q for q in row["quote_ids"] if q not in quotes]
        if unknown:
            raise KeyError(f"row {row.get('id')}: unknown quote id(s) {unknown}; see {QUOTES_PATH}")
        return list(row["quote_ids"])
    if kind:
        return [q["id"] for q in quotes.values() if q.get("kind") == kind and table in q.get("tables", ())]
    if table == "confirmatory":
        mzs, pcts = _floats(row.get("mz")), _pcts(row)
    else:
        mzs, pcts = _floats(row.get("not_observed")), []
    best = None
    for q in quotes.values():
        if not q.get("ions") or table not in q.get("tables", ()):
            continue
        # an exclusionary row names other ions in passing, so a one-ion quote needs the row's first m/z
        pool = mzs[:1] if table == "exclusionary" and len(q["ions"]) == 1 else mzs
        hits = [next((i for i, m in enumerate(pool) if abs(m - ion) <= q["tol"]), None) for ion in q["ions"]]
        if None in hits:
            continue
        if table == "confirmatory" and q.get("min_pct") is not None:
            seen = [pcts[i] for i in hits if i < len(pcts) and pcts[i] is not None]
            if not seen or max(seen) < q["min_pct"]:
                continue
        if best is None or len(q["ions"]) > len(best["ions"]):
            best = q
    return [best["id"]] if best else []


def _words(text: str) -> str:
    return " ".join(re.sub(r"[^a-z0-9]+", " ", html.unescape(re.sub(r"<[^>]+>", " ", text)).lower()).split())


def attach(row: dict, table: str, kind: str | None = None) -> dict:
    """Add the matched quotes and tags to the row in place; record them in `quote_ids`. Returns the row."""
    field = TEXT_FIELD[table]
    ids = match(row, table, kind)
    quotes = load()
    for qid in ids:
        q = quotes[qid]
        text = row.get(field) or ""
        lead = " ".join(_words(q["quote"]).split()[:3])
        if lead not in _words(text):
            quoted = html.escape(q["quote"], quote=False) if table == "confirmatory" else q["quote"]
            row[field] = (text.rstrip() + " — " if text.strip() else "") + f"“{quoted}”"
        source = row.get("source") or ""
        for tag in q["tags"]:
            key = tag.strip("[]").split(",")[0]
            if key not in source:
                source = f"{source}, {tag}" if source else tag
        row["source"] = source
    row["quote_ids"] = ids
    return row


def attach_all(context: dict) -> dict:
    """attach() every confirmatory and exclusionary row of a report context."""
    for table in TEXT_FIELD:
        for row in context.get(f"{table}_evidence_rows") or []:
            if isinstance(row, dict):
                attach(row, table)
    return context


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--context", required=True, help="a report context JSON")
    args = parser.parse_args(argv)
    with open(args.context, encoding="utf-8") as fh:
        context = json.load(fh)
    quotes = load()
    for table in TEXT_FIELD:
        for row in context.get(f"{table}_evidence_rows") or []:
            for qid in match(row, table):
                print(f"{row.get('id')}: {qid} — “{quotes[qid]['quote']}” {' '.join(quotes[qid]['tags'])}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
