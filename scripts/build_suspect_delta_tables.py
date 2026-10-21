#!/usr/bin/env python3
"""Build references/suspect_library_deltas/ from the supplementary tables of [Bittremieux2023]:
Bittremieux W, ..., Dorrestein PC. "Open access repository-scale propagated nearest neighbor
suspect spectral library for untargeted metabolomics." Nature Communications 14:8488 (2023),
doi:10.1038/s41467-023-44035-y.

    python3 build_suspect_delta_tables.py MOESM4.csv MOESM5.csv MOESM6.csv \
        ../references/suspect_library_deltas

Inputs
  MOESM4  Supplementary Data 1: one row per (library compound, adduct, delta); used only
          to count distinct library compounds per delta.
  MOESM5  Supplementary Data 2: the 1,350 frequent deltas with Rationale, AtomicDifference
          (formula per rationale token, pipe-aligned) and Count (>= 10).
  MOESM6  Supplementary Data 3: the curated list of modifications / monomers / adducts.

Outputs (in OUTPUT_DIR)
  delta_masses.tsv, delta_masses_explained.md, curated_modifications.tsv

delta = suspect (unknown) minus library-annotated compound. delta_lookup.py reads these tables
together with the [NashDunn2024] table and references/bile_acid_deltas.tsv; the skill uses them
only for network analogs, when a graphml is supplied (SKILL.md, "Delta mass reference").

Usage: build_suspect_delta_tables.py MOESM4.csv MOESM5.csv MOESM6.csv OUTPUT_DIR
"""
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

SUBST_RE = re.compile(r"^\s*(.+?)\s*->\s*(.+?)\s+substitution\s*$", re.I)

AA = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
    "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
    "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
    "Tyr": "Y", "Val": "V", "Leu/Ile": "L/I",
}

# Monoisotopic masses of the elements that occur in the source formulas.
MASS = {
    "C": 12.0, "H": 1.00782503207, "N": 14.0030740048, "O": 15.99491461956,
    "P": 30.97376163, "S": 31.972071, "Cl": 34.96885268, "Br": 78.9183371,
    "F": 18.99840322, "I": 126.904473, "Na": 22.9897692809, "K": 38.96370668,
    "Se": 79.9165218, "Si": 27.9769265325, "Mg": 23.9850417, "Cu": 62.9295975,
    "Li": 7.016003, "As": 74.9215965,
}
TOL_FORMULA = 0.01  # Da; formula mass must agree with the delta within this

EL_RE = re.compile(r"([+-]?)\s*(\d*)\s*([A-Z][a-z]?)")

# Interpretations stated in the paper's text (paraphrased). Key = delta as given in the
# paper; attached to the nearest table delta within TOL_NOTE.
TOL_NOTE = 0.0015
PAPER_NOTES = [
    (2.016, "gain or loss of 2H (e.g. a double bond or ring); most common offset in the library"),
    (-2.016, "gain or loss of 2H (e.g. a double bond or ring); paper example: hexanoylcarnitine - 2.016 = hexenoylcarnitine (C6:1)"),
    (28.031, "C2H4 (e.g. di(de)methylation or (de)ethylation)"),
    (-28.031, "C2H4 (e.g. di(de)methylation or (de)ethylation); paper example: apratoxin A, dimethylation difference"),
    (14.016, "CH2 (e.g. (de)methylation)"),
    (-14.016, "CH2 loss (e.g. missing methyl); paper examples: apratoxin with unmethylated tyrosine, azithromycin analog (tentatively the cladinose methoxy)"),
    (18.010, "H2O (water gain or loss)"),
    (-18.011, "H2O (water gain or loss)"),
    (15.995, "O (e.g. (de)oxidation or (de)hydroxylation); paper example: hexanoylcarnitine + 15.995 = 3-hydroxyhexanoylcarnitine"),
    (-15.995, "O (e.g. (de)oxidation or (de)hydroxylation)"),
    (-79.966, "phosphate loss (paper gives -79.966); one of only two explained offsets near -80 Da"),
    (-79.957, "sulfate loss; one of only two explained offsets near -80 Da"),
    (-30.010, "CH2O (e.g. methoxy loss); paper examples: apratoxin Tyr(OMe) replaced by Phe; pentose vs hexose in flavonoid glycosides"),
    (-26.015, "C2H2, or CH2 + C loss (complex); paper example: apratoxin A with Pro replaced by N-methylalanine and a different starter unit"),
    (-42.010, "loss of an acetyl group; paper example: acetylcarnitine-related suspect that is actually carnitine"),
    (-12.036, "NOT loss of C (12.000): C2H4 lost with O gained; paper example: hexanoylcarnitine -> 3-hydroxybutyrylcarnitine"),
    (5.955, "gain of one C with loss of six H; paper example: hexanoylcarnitine -> benzoylcarnitine"),
]


# ---------------------------------------------------------------- formulas
def parse_formula(f):
    """Element -> signed count, or None when empty / unspecified / not a plain formula."""
    f = f.strip()
    if not f or f.lower() == "unspecified" or "nan" in f.lower():
        return None
    if EL_RE.sub("", f).replace(",", "").replace(" ", ""):
        return None  # leftovers such as '(13)C', 'Cu2+', 'none_adduct'
    out = {}
    for sign, num, el in EL_RE.findall(f):
        n = int(num) if num else 1
        out[el] = out.get(el, 0) + (-n if sign == "-" else n)
    return {e: n for e, n in out.items() if n} or None


def formula_mass(p):
    return sum(MASS[e] * n for e, n in p.items())


def format_formula(p):
    """Positives first, then negatives, C and H leading: '+C2H4', '-H2O', '+C5H2 -O'."""
    def order(e):
        return (0 if e == "C" else 1 if e == "H" else 2, e)

    def part(items, sign):
        s = "".join(f"{e}{abs(n) if abs(n) != 1 else ''}" for e, n in sorted(items, key=lambda x: order(x[0])))
        return f"{sign}{s}" if s else ""

    pos = [(e, n) for e, n in p.items() if n > 0]
    neg = [(e, n) for e, n in p.items() if n < 0]
    return " ".join(x for x in (part(pos, "+"), part(neg, "-")) if x)


def check_formula(f, delta):
    """Return (kind, text). kind: none | unchecked | ok | sign-corrected | inconsistent."""
    raw = f.strip()
    if not raw or raw.lower() == "unspecified" or "nan" in raw.lower():
        return "none", ""
    p = parse_formula(raw)
    if p is None:
        return "unchecked", raw
    fm = formula_mass(p)
    if abs(fm - delta) <= TOL_FORMULA:
        return "ok", format_formula(p)
    if abs(fm + delta) <= TOL_FORMULA:
        return "sign-corrected", format_formula({e: -n for e, n in p.items()})
    return "inconsistent", raw


# ------------------------------------------------------------ main table
def short_aa(name):
    return AA.get(name.strip(), name.strip())


def build_candidates(delta, rationale, formulas):
    """Pair each rationale token with its formula and group by formula."""
    rts = [t.strip() for t in rationale.split("|")]
    fts = [t.strip() for t in formulas.split("|")]
    assert len(rts) == len(fts), f"rationale/formula token mismatch at {delta}"
    groups = {}
    notes = set()
    for r, f in zip(rts, fts):
        kind, text = check_formula(f, delta)
        if kind == "sign-corrected":
            notes.add("formula sign corrected")
        elif kind == "inconsistent":
            notes.add("inconsistent source formula dropped")
        elif kind == "none" and f.strip() and f.strip().lower() != "unspecified":
            notes.add("missing source formula (nan)")
        key = text if kind in ("ok", "sign-corrected", "unchecked") else None
        g = groups.setdefault(key, {"rats": set(), "subs": set(), "corrected": False, "unchecked": False})
        g["corrected"] |= kind == "sign-corrected"
        g["unchecked"] |= kind == "unchecked"
        if not r or r.lower() == "unspecified":
            continue
        m = SUBST_RE.match(r)
        if m:
            g["subs"].add(f"{short_aa(m.group(1))}>{short_aa(m.group(2))}")
        else:
            g["rats"].add(r)
    texts, has_rat, has_sub, has_formula = [], False, False, False
    for key in sorted(groups, key=lambda k: (k is None, k or "")):
        g = groups[key]
        rats = sorted(g["rats"], key=str.lower)
        subs = sorted(g["subs"])
        has_rat |= bool(rats)
        has_sub |= bool(subs)
        parts = []
        if rats:
            parts.append("; ".join(rats))
        if subs:
            parts.append("AA substitution " + ",".join(subs))
        body = "; ".join(parts)
        if key is None:
            if body:
                texts.append(body)
            continue
        has_formula = True
        label = key + (" (sign-corrected)" if g["corrected"] else "") + (" (unchecked)" if g["unchecked"] else "")
        texts.append(f"{label}: {body}" if body else f"{label}: (no rationale)")
    if has_rat:
        status = "rationale"
    elif has_sub:
        status = "aa_substitution_only"
    elif has_formula:
        status = "formula_only"
    else:
        status = "none"
    return texts, status, sorted(notes)


def main(p4, p5, p6, outdir):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # distinct library compounds per delta (Supp Data 1)
    comp = defaultdict(set)
    with open(p4, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            comp[round(float(r["GroupDeltaMass"]), 3)].add(r["CompoundName"])

    with open(p5, newline="", encoding="utf-8") as fh:
        src = list(csv.DictReader(fh))
    assert len(src) == 1350 and len({r["GroupDeltaMass"] for r in src}) == 1350
    deltas = sorted(round(float(r["GroupDeltaMass"]), 3) for r in src)
    assert set(deltas) == set(comp), "Supp Data 1 and 2 delta sets differ"

    notes = defaultdict(list)
    for value, text in PAPER_NOTES:
        near = [d for d in deltas if abs(d - value) <= TOL_NOTE]
        if not near:
            raise SystemExit(f"paper note for {value} has no matching delta in the table")
        notes[min(near, key=lambda d: abs(d - value))].append(text)

    rows = []
    for r in sorted(src, key=lambda r: float(r["GroupDeltaMass"])):
        d = round(float(r["GroupDeltaMass"]), 3)
        texts, status, fnotes = build_candidates(d, r["Rationale"], r["AtomicDifference"])
        rows.append({
            "delta_mass": d,
            "count": int(r["Count"]),
            "n_compounds": len(comp[d]),
            "status": status,
            "candidates": " || ".join(texts),
            "paper_note": " / ".join(notes.get(d, [])),
            "formula_note": "; ".join(fnotes),
        })

    tsv = outdir / "delta_masses.tsv"
    with open(tsv, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    by = defaultdict(list)
    for r in rows:
        by[r["status"]].append(r)
    with_note = [r for r in rows if r["paper_note"]]

    def table(fh, items, header):
        fh.write(f"| delta | count | {header} |\n|---:|---:|---|\n")
        for r in items:
            fh.write(f"| {r['delta_mass']:+.3f} | {r['count']} | {r['candidates'].replace(' || ', ' / ')} |\n")

    md = outdir / "delta_masses_explained.md"
    with open(md, "w", encoding="utf-8") as fh:
        fh.write("# Delta masses between suspect and library-annotated spectra\n\n")
        fh.write(
            "Source: the nearest neighbor suspect spectral library, Nature Communications 14:8488 "
            "(2023), doi:10.1038/s41467-023-44035-y (Supplementary Data 2, with formulas checked "
            "against the delta masses). A *suspect* is an unannotated spectrum linked in a molecular "
            "network to a library-annotated spectrum with a non-zero precursor mass difference. "
            "**delta = suspect minus library-annotated compound**: positive = the unknown is heavier "
            "(gain), negative = lighter (loss). `count` = occurrences of the delta in the library "
            "(the paper's frequency measure; the paper kept only deltas with count >= 10, so a delta "
            "missing here is infrequent, not impossible).\n\n"
            "Candidates are matches of the calibrated delta to Unimod and a manually curated list, "
            "not confirmed assignments; several can share one delta. Each is written "
            "`formula change: rationale`. `(reverse)` means the listed entry is the opposite "
            "direction (e.g. a loss matched to a known addition). `A>B` = amino-acid substitution "
            "(peptides only). Formulas whose mass disagreed with the delta were dropped, and 3 with "
            "the wrong sign were flipped and marked `(sign-corrected)`. "
            f"{len(by['none'])} of {len(rows)} deltas have neither rationale nor formula "
            "(the paper's 852 unexplained); they are listed in `delta_masses.tsv` only.\n\n"
        )
        fh.write(f"## 0. Interpretations stated in the paper's text ({len(with_note)} deltas)\n\n")
        fh.write("| delta | paper-stated interpretation |\n|---:|---|\n")
        for r in with_note:
            fh.write(f"| {r['delta_mass']:+.3f} | {r['paper_note']} |\n")
        fh.write(f"\n## 1. With a rationale: modification, adduct, loss, monomer or other ({len(by['rationale'])} deltas)\n\n")
        table(fh, by["rationale"], "candidates (formula change: rationale)")
        fh.write(f"\n## 2. Formula only: curated-list match without a rationale ({len(by['formula_only'])} deltas)\n\n")
        table(fh, by["formula_only"], "formula change")
        fh.write(f"\n## 3. Amino-acid substitution only ({len(by['aa_substitution_only'])} deltas)\n\n")
        fh.write("Peptide residue swaps and nothing else; treat as having no useful rationale for non-peptides.\n\n")
        table(fh, by["aa_substitution_only"], "candidates")

    # curated list (Supp Data 3)
    merged = {}
    with open(p6, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            mz = float(r["mz delta"])
            f = r["atomic difference"].strip()
            rat = r["rationale"].strip()
            kind, text = check_formula(f, mz)
            check = {"ok": "ok", "sign-corrected": "sign-corrected", "inconsistent": "mismatch",
                     "unchecked": "unparsed", "none": "none"}[kind]
            shown = text if kind in ("ok", "sign-corrected") else f
            key = (round(mz, 6), shown, rat)
            e = merged.setdefault(key, {"mz": mz, "formula": shown, "check": check, "rat": rat,
                                        "coll": [], "src": []})
            for lst, v in ((e["coll"], r["collection"].strip()), (e["src"], r["source"].strip())):
                if v and v not in lst:
                    lst.append(v)
    cur = sorted(merged.values(), key=lambda e: (e["mz"], e["rat"]))
    ctsv = outdir / "curated_modifications.tsv"
    with open(ctsv, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["mz_delta", "formula", "formula_check", "rationale", "collection", "source"])
        for e in cur:
            w.writerow([f"{e['mz']:.6f}", e["formula"], e["check"], e["rat"],
                        "; ".join(e["coll"]), "; ".join(e["src"])])

    print("statuses:", {k: len(v) for k, v in by.items()})
    print(f"paper notes: {len(with_note)}; curated entries: {len(cur)}")
    for pth in (tsv, md, ctsv):
        print(f"wrote {pth} ({pth.stat().st_size} bytes)")


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    main(*sys.argv[1:5])
