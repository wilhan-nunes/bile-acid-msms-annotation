#!/usr/bin/env python3
"""Regression test: annotation_rules.py against scripts/fixtures.tsv.

    python3 test_annotation_rules.py [fixtures.tsv]

Every fixture is a real string pulled from a GNPS/MassBank/NIST/NCGC library
hit, paired with the label the cascade is expected to produce. Run this after
any rule change, and add a fixture BEFORE adding a rule -- a rule with no
fixture is a rule nobody can safely touch later.

Exit code 0 = all pass, 1 = at least one mismatch (mismatches are printed).
"""

import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from annotation_rules import make_modified_annotation  # noqa: E402


def main(path: str) -> int:
    with open(path, encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    failures = []
    by_rule = {}
    for i, row in enumerate(rows, start=1):
        got = make_modified_annotation(row["raw"])
        got_s = "NA" if got is None else got
        exp_s = row["expected"]
        ok = got_s == exp_s
        rule = row["rule"]
        p, t = by_rule.get(rule, (0, 0))
        by_rule[rule] = (p + (1 if ok else 0), t + 1)
        if not ok:
            failures.append((i, rule, row["raw"], exp_s, got_s))

    print("fixtures : {}".format(len(rows)))
    print("passed   : {}".format(len(rows) - len(failures)))
    print("failed   : {}".format(len(failures)))
    print("")
    print("{:<24} {:>7}".format("rule class", "pass/total"))
    for rule in sorted(by_rule):
        p, t = by_rule[rule]
        print("{:<24} {:>4}/{:<4} {}".format(rule, p, t, "" if p == t else "  <-- FAIL"))

    if failures:
        print("\n--- mismatches ---")
        for i, rule, raw, exp, got in failures:
            print("[line {}] {}".format(i, rule))
            print("  raw      : {}".format(raw))
            print("  expected : {}".format(exp))
            print("  got      : {}".format(got))
            print("")
        return 1

    print("\nOK - all fixtures reproduced.")
    return 0


if __name__ == "__main__":
    default = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fixtures.tsv")
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else default))
