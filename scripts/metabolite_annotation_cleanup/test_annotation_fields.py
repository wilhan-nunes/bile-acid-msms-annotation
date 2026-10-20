#!/usr/bin/env python3
"""Regression test: annotation_fields.py against scripts/fields_fixtures.tsv.

    python3 test_annotation_fields.py [fields_fixtures.tsv]

Every row is a real library string paired with the value each field must take;
an empty cell means the field must come back empty. Run this after any change
to annotation_fields.py, and after any change to annotation_rules.py too --
match_name is cleaned with the label cascade.

Exit code 0 = all pass, 1 = at least one mismatch (mismatches are printed).
"""

import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from annotation_fields import FIELD_NAMES, parse_fields  # noqa: E402


def main(path: str) -> int:
    with open(path, encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    missing = [f for f in FIELD_NAMES if rows and f not in rows[0]]
    if missing:
        print("fixture file is missing columns: {}".format(", ".join(missing)))
        return 1

    failures = []
    by_field = {f: 0 for f in FIELD_NAMES}
    for i, row in enumerate(rows, start=1):
        got = parse_fields(row["raw"])
        for f in FIELD_NAMES:
            if got[f] != row[f]:
                by_field[f] += 1
                failures.append((i, row["case"], f, row[f], got[f]))

    print("cases    : {}".format(len(rows)))
    print("checks   : {}".format(len(rows) * len(FIELD_NAMES)))
    print("failed   : {}".format(len(failures)))
    print("")
    print("{:<22} {}".format("field", "failures"))
    for f in FIELD_NAMES:
        print("{:<22} {}".format(f, by_field[f] or ""))

    if failures:
        print("\n--- mismatches ---")
        for i, case, f, exp, got in failures:
            print("[case {}] {} :: {}".format(i, case, f))
            print("  expected : {!r}".format(exp))
            print("  got      : {!r}".format(got))
            print("")
        return 1

    print("\nOK - all field fixtures reproduced.")
    return 0


if __name__ == "__main__":
    default = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fields_fixtures.tsv")
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else default))
