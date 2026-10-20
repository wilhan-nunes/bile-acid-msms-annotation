#!/usr/bin/env python3
"""Table-mode regression test: a library-hits file goes in, the same table comes out
with the new columns on the right. No network (lookup disabled).

    python3 test_table_mode.py

table_fixture.tsv holds 9 real rows of a GNPS2 library-search export (MATCH urine,
bile-acid / carnitine / conjugated-metabolome libraries), cut to 10 of its 46
columns, with GNPS's own triple quoting around Candidate names and "N/A" cells kept.
test_table_mode.R checks the R side against the same expectations.
"""
import csv
import os
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from pubchem_enrich import (read_table, guess_columns, enrich_table, clean_inchikey,  # noqa: E402
                            clean_smiles, main)
from annotation_rules import make_modified_annotation  # noqa: E402

FIXTURE = os.path.join(HERE, "table_fixture.tsv")
ORIGINAL = ["SpectrumID", "#Scan#", "LibraryName", "Compound_Name", "Adduct", "Smiles",
            "INCHI", "molecular_formula", "InChIKey", "InChIKey-Planar"]
ADDED = ["modified_annotation", "pc_adduct", "delta_mass", "delta_formula", "sirius_formula",
         "buddy_formula", "literature_formula", "putative_explanation", "matched_spectrum_id",
         "match_name", "query", "match_via", "pubchem_cid", "pubchem_title",
         "pc_molecular_formula", "monoisotopic_mass", "pc_inchikey", "pc_smiles", "synonyms",
         "pubchem_n_records", "parent_only", "note"]

failures = []


def check(cond, msg):
    if not cond:
        failures.append(msg)


# key cleaning
check(clean_inchikey("UIKROCXWUNQSPJ-UHFFFAOYSA-N") == "UIKROCXWUNQSPJ-UHFFFAOYSA-N", "full InChIKey kept")
check(clean_inchikey(" uikrocxwunqspj-uhfffaoysa-n ") == "UIKROCXWUNQSPJ-UHFFFAOYSA-N", "InChIKey trimmed and upper-cased")
for bad in ("N/A", "NA", "", " ", None, "nan", "UIKROCXWUNQSPJ", "InChI=1S/C10H12N2O"):
    check(clean_inchikey(bad) is None, "InChIKey {!r} treated as missing".format(bad))
check(clean_smiles("CN1C(c2cccnc2)CCC1=O") == "CN1C(c2cccnc2)CCC1=O", "SMILES kept")
check(clean_smiles(" C[C@H](N)C(=O)O ") == "C[C@H](N)C(=O)O", "SMILES trimmed")
for bad in ("N/A", "n/a", "", " ", None, "null", "NaN", "C C", "1234"):
    check(clean_smiles(bad) is None, "SMILES {!r} treated as missing".format(bad))

# reading and column choice
cols, rows = read_table(FIXTURE)
check(cols == ORIGINAL, "fixture columns read in order: {}".format(cols))
check(len(rows) == 9, "9 fixture rows, got {}".format(len(rows)))
check(rows[0]["Compound_Name"].startswith('"Candidate Dihydroxylated bile acid'),
      "GNPS quoting undone once: {!r}".format(rows[0]["Compound_Name"][:40]))
info = guess_columns(cols)
check((info["name"], info["inchikey"], info["smiles"]) == ("Compound_Name", "InChIKey", "Smiles"),
      "columns guessed: {}".format(info))
none = guess_columns(cols, inchikey_column="none", smiles_column=None)
check(none["inchikey"] is None and none["smiles"] is None, "keys can be switched off")
check(guess_columns(cols, column="LibraryName")["name"] == "LibraryName", "explicit name column honoured")

# the table comes back whole, new columns on the right
header, out, info = enrich_table(FIXTURE, lookup=False, cache_path=None)
check(header == ORIGINAL + ADDED, "header = original + added: {}".format(header))
check(len(out) == len(rows), "one output row per input row")
for r_in, r_out in zip(rows, out):
    check(all(r_out[c] == r_in[c] for c in ORIGINAL), "original values untouched: {}".format(r_in["SpectrumID"]))
    want = make_modified_annotation(r_in["Compound_Name"])
    check(r_out["modified_annotation"] == ("" if want is None else want),
          "label matches the cascade: {}".format(r_in["SpectrumID"]))
check(out[0]["modified_annotation"] == "Candidate Dihydroxylated bile acid (Δm = -36.0205 Da)", "hero label")
check(out[0]["matched_spectrum_id"] == "CCMSLIB00003137867", "hero library match split out")

# the command line writes the same table; a list and a disguised table are told apart
with tempfile.TemporaryDirectory() as tmp:
    dest = os.path.join(tmp, "out.csv")
    main(["--file", FIXTURE, "--no-lookup", "--out", dest])
    with open(dest, encoding="utf-8", newline="") as fh:
        check(next(csv.reader(fh)) == ORIGINAL + ADDED, "CLI output header")
    lst = os.path.join(tmp, "names.txt")
    with open(lst, "w", encoding="utf-8") as fh:
        fh.write("Spectral Match to L-Kynurenine from NIST14\nTrp-CDCA M-H2O+H\n")
    check(read_table(lst) is None, "a .txt of names is a list, not a table")
    txt_table = os.path.join(tmp, "gnps_export.txt")
    with open(FIXTURE, encoding="utf-8") as src, open(txt_table, "w", encoding="utf-8") as dst:
        dst.write(src.read())
    tab = read_table(txt_table)
    check(tab is not None and tab[0] == ORIGINAL, "a GNPS export saved as .txt is read as a table")
    # a file with no names at all (a search against one's own spectra) stops without writing
    empty = os.path.join(tmp, "own_spectra.tsv")
    with open(empty, "w", encoding="utf-8") as fh:
        fh.write("SpectrumID\tCompound_Name\tInChIKey\nscans_ 1\t\t\nscans_ 2\tN/A\tN/A\n")
    dest = os.path.join(tmp, "own_spectra_cleaned.csv")
    rc = main(["--file", empty, "--no-lookup", "--out", dest])
    check(rc == 1 and not os.path.exists(dest), "a file with no names stops without writing")

# an empty candidate name column is passed over for one that has names
g = guess_columns(["Compound_Name", "annotation", "InChIKey"],
                  rows=[{"Compound_Name": "N/A", "annotation": "Trp-CDCA M-H2O+H", "InChIKey": ""},
                        {"Compound_Name": "", "annotation": "ferulic acid CollisionEnergy:205060",
                         "InChIKey": "N/A"}])
check(g["name"] == "annotation" and not g["name_empty"], "empty name column passed over: {}".format(g))
g = guess_columns(["SpectrumID", "Compound_Name"], rows=[{"SpectrumID": "scans_ 1", "Compound_Name": "N/A"}])
check(g["name"] == "Compound_Name" and g["name_empty"], "all-empty name column reported: {}".format(g))

# PubChem unreachable (nothing listens on local port 9): the cleaning still runs,
# no row claims "no PubChem record found", and asking stops after a few failures
import urllib.request  # noqa: E402
import pubchem_enrich  # noqa: E402
names = [r["Compound_Name"] for r in rows]
saved_pug, saved_open, calls = pubchem_enrich.PUG, urllib.request.urlopen, []


def _counting_open(*a, **k):
    calls.append(1)
    return saved_open(*a, **k)


pubchem_enrich.PUG, urllib.request.urlopen = "http://127.0.0.1:9/rest/pug", _counting_open
try:
    res = pubchem_enrich.enrich(names, cache_path=None)
finally:
    pubchem_enrich.PUG, urllib.request.urlopen = saved_pug, saved_open
looked = [r for r in res if r["query"]]
check(len(calls) == pubchem_enrich.UNREACHABLE_AFTER,
      "requests stop after {} failures, made {}".format(pubchem_enrich.UNREACHABLE_AFTER, len(calls)))
check(not any(r["note"] == "no PubChem record found" for r in res), "no row claims PubChem had no record")
check(looked and all(r["match_via"] == "pending" for r in looked), "unanswered rows are pending")
check(all(r["note"].startswith(pubchem_enrich.NOTE_NO_ANSWER) for r in looked), "unanswered rows say why")
check([r["modified_annotation"] for r in res] == [r["modified_annotation"] for r in out],
      "labels unaffected by the failed lookup")
status = pubchem_enrich._status_lines(pubchem_enrich.summarize(res))
check(status[0].startswith("PUBCHEM NOT REACHABLE"), "run ends with PUBCHEM NOT REACHABLE: {}".format(status))

if failures:
    print("FAILED - {} check(s):".format(len(failures)))
    for f in failures:
        print("  " + f)
    sys.exit(1)
print("OK - table mode: columns, keys, labels, CLI output and the unreachable case all as expected.")
