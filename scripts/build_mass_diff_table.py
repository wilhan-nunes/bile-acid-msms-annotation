#!/usr/bin/env python3
"""Build references/nash_dunn_2024_mass_differences.tsv from the Nash & Dunn 2024 SI workbook.

    python3 build_mass_diff_table.py --xlsx Papers/ac4c00966_si_001.xlsx \
        --out references/nash_dunn_2024_mass_differences.tsv

Source: [NashDunn2024] Supplementary File 3 (sheet "SI3_277 mz differences", 271 m/z
differences between co-eluting, correlated MS1 features across 142 public datasets) joined to
Supplementary File 7 (sheet "SI7_Ion mode", number of negative / positive mode datasets each
annotated difference was detected in, out of 64 / 78).

Every one of the 271 rows is written. The `keep` column marks the rows the skill uses:

  * annotated (the 62 "Not annotated" rows are dropped);
  * charge 1 (multiply charged rows are dropped: a bile acid MS2 is singly charged);
  * not a 13C offset copy of another row (annotations ending "(+/-1.0034, 13C-12C difference)").

`delta_theo` is recomputed from the formula whenever the annotation is a plain formula, and
the paper's value is kept otherwise (`theo_source` says which). Rows where the recomputed
value and the paper's differ by more than 0.0005 are listed in `note`; two are typos in the SI
(rank 149 C4H8O printed as 72.0211, rank 244 C2HN printed as 30.0109).

`bile_acid_use` is read mechanically from the paper's annotation class: ms1_isotope,
ms1_adduct, ms1_neutral_adduct (between two ions in one MS1 scan or between co-eluting
features), ms2_loss (in-source fragment, so a candidate MS2 neutral loss), network_delta
(biological transformation, a candidate modification between network neighbours) and
unassigned ("Other"). The paper measured MS1 feature pairs only; using a row as an MS2 loss or
a network delta is an extrapolation, so calls that rest on this table stay `tentative`.
"""

from __future__ import annotations

import argparse
import csv
import re
import sys

import openpyxl

SI3 = "SI3_277 mz differences"
SI7 = "SI7_Ion mode"
CHECK_DA = 0.0005           # SI grouping window is +/-0.0005 to +/-0.001 m/z

# Monoisotopic masses (u) for the elements that appear in plain-formula annotations.
MASS = {
    "C": 12.0,
    "H": 1.00782503207,
    "N": 14.0030740048,
    "O": 15.99491461956,
    "S": 31.97207100,
    "P": 30.97376163,
    "Na": 22.9897692809,
    "K": 38.96370668,
    "Cl": 34.96885268,
}
FORMULA_RE = re.compile(r"^(?:(?:Na|Cl|[CHNOSPK])\d*)+$")
ELEMENT_RE = re.compile(r"(Na|Cl|[CHNOSPK])(\d*)")
OFFSET_RE = re.compile(r"\([+-]1\.0034, 13C-12C difference\)")
ISOTOPE_LABEL_RE = re.compile(r"\d{2}(?:Cl|K|Ca|Fe|Cu|Zn|Mg|S|C|N|O)")   # e.g. Na35Cl, (41K)
COLUMNS = [
    "rank", "delta_exp", "delta_theo", "theo_source", "delta_theo_paper", "formula",
    "annotation", "charge", "annotation_class", "density", "n_neg_of_64", "n_pos_of_78",
    "keep", "exclude_reason", "bile_acid_use", "note",
]


def _formula(annotation: str) -> str | None:
    """The formula when the annotation is a plain formula, optionally followed by a name."""
    if ISOTOPE_LABEL_RE.search(annotation):
        return None
    head = annotation.split(" (")[0].strip().replace("H20", "H2O")
    return head if FORMULA_RE.match(head) else None


def _formula_mass(formula: str) -> float:
    return sum(MASS[el] * (int(n) if n else 1) for el, n in ELEMENT_RE.findall(formula))


def _first_number(value) -> float | None:
    m = re.search(r"\d+(?:\.\d+)?", str(value))
    return float(m.group()) if m else None


def _use(annotation_class: str) -> str:
    cls = annotation_class.lower()
    uses = [tag for key, tag in (
        ("isotope", "ms1_isotope"),
        ("charged adduct", "ms1_adduct"),
        ("neutral adduct", "ms1_neutral_adduct"),
        ("in-source fragment", "ms2_loss"),
        ("biological transformation", "network_delta"),
    ) if key in cls]
    if "other" in cls or not uses:
        uses.append("unassigned")
    return ";".join(uses)


def _ion_mode_counts(wb) -> dict:
    """(rank, delta_exp) -> (n_neg, n_pos) from SI7; the counts sit in the last two columns."""
    rows = list(wb[SI7].iter_rows(values_only=True))
    neg_col = next(j for j, v in enumerate(rows[10]) if v == "Negative ion mode")
    pos_col = next(j for j, v in enumerate(rows[10]) if v == "Positive ion mode")
    out = {}
    for r in rows[12:]:
        if r[1] is None:
            continue
        out[(int(r[1]), round(float(r[2]), 4))] = (r[neg_col], r[pos_col])
    return out


def build(xlsx: str) -> list[dict]:
    wb = openpyxl.load_workbook(xlsx, read_only=True, data_only=True)
    counts = _ion_mode_counts(wb)
    table = []
    for r in wb[SI3].iter_rows(min_row=2, values_only=True):
        if r[0] is None:
            continue
        rank, _, exp, theo, annotation, charge, cls, density = r[:8]
        annotation = str(annotation).strip()
        cls = str(cls).strip()
        exp = round(float(exp), 4)
        row = {"rank": int(rank), "delta_exp": f"{exp:.4f}", "annotation": annotation,
               "charge": charge, "annotation_class": cls, "density": f"{float(density):.3f}",
               "delta_theo_paper": theo, "formula": "", "note": ""}
        n_neg, n_pos = counts.get((int(rank), exp), ("", ""))
        row["n_neg_of_64"], row["n_pos_of_78"] = n_neg, n_pos
        if n_neg == "" and cls != "Not annotated":
            row["note"] = "absent from SI7 (no ion mode counts)"

        paper = _first_number(theo) if cls != "Not annotated" else None
        formula = _formula(annotation) if cls != "Not annotated" else None
        if formula and isinstance(charge, int) and not OFFSET_RE.search(annotation):
            calc = _formula_mass(formula) / charge
            row.update(formula=formula, delta_theo=f"{calc:.4f}", theo_source="formula")
            if paper is not None and abs(calc - paper) > CHECK_DA:
                row["note"] = f"SI theoretical {paper} disagrees with {formula}; recomputed"
        else:
            row["delta_theo"] = f"{paper:.4f}" if paper is not None else ""
            row["theo_source"] = "paper" if paper is not None else ""

        if cls == "Not annotated":
            reason = "not annotated"
        elif charge != 1:
            reason = f"charge {charge}"
        elif OFFSET_RE.search(annotation):
            reason = "13C offset copy"
        else:
            reason = ""
        row["keep"] = 0 if reason else 1
        row["exclude_reason"] = reason
        row["bile_acid_use"] = _use(cls) if cls != "Not annotated" else ""
        table.append(row)
    return table


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--xlsx", required=True, help="ac4c00966_si_001.xlsx")
    ap.add_argument("--out", required=True, help="output TSV")
    args = ap.parse_args(argv)

    table = build(args.xlsx)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(table)
    kept = sum(r["keep"] for r in table)
    flagged = [r for r in table if r["note"]]
    print(f"{len(table)} rows, {kept} kept -> {args.out}")
    for r in flagged:
        print(f"  rank {r['rank']} {r['delta_exp']}: {r['note']}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
