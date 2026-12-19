"""Stream the IEDB T-cell export once and keep every human IFN-gamma assay row with a linear peptide.

Reads tcell_full_v3.csv from the zip (never written to disk). Keeps the columns needed for the v2 IFN-gamma
dataset: peptide, epitope start position, source protein (from the epitope record), MHC restriction, assay
method, qualitative result and response strength.

Filters applied here (counted in the output report):
  - response measured is IFN-gamma ("IFNg release")
  - host is Homo sapiens
  - epitope object type is "Linear peptide"
  - peptide is 8-30 residues of standard amino acids

Output (git-ignored): benchmarks/vaccine/data/iedb/derived/ifng_rows_v2.tsv

Usage (repository root):
    python benchmarks/vaccine/scripts/extract_ifng_rows_v2.py
"""
import collections
import csv
import io
import os
import sys
import zipfile

ZIP = "benchmarks/vaccine/data/iedb/tcell_full_v3.zip"
OUT = "benchmarks/vaccine/data/iedb/derived/ifng_rows_v2.tsv"
STANDARD = set("ACDEFGHIKLMNPQRSTVWY")
MIN_LEN, MAX_LEN = 8, 30

# Column indices in tcell_full_v3.csv (checked against the header row).
COL = {
    "pmid": 3,
    "epitope_type": 10,
    "peptide": 11,
    "start": 15,
    "source_molecule": 19,        # Epitope | Source Molecule (the protein the epitope comes from)
    "source_iri": 20,
    "parent_protein": 21,         # Epitope | Molecule Parent (fallback only)
    "source_organism": 23,
    "host": 43,
    "method": 118,
    "response": 119,
    "qualitative": 122,
    "mhc_name": 141,
    "mhc_class": 145,
}
FIELDS = list(COL)


def main():
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    counts = collections.Counter()
    zf = zipfile.ZipFile(ZIP)
    with zf.open("tcell_full_v3.csv") as raw, open(OUT, "w", encoding="utf-8", newline="") as out:
        text = io.TextIOWrapper(raw, encoding="utf-8", errors="replace", newline="")
        reader = csv.reader(text)
        next(reader)  # category header
        next(reader)  # field header
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        for row in reader:
            counts["rows_read"] += 1
            if len(row) <= COL["mhc_class"]:
                continue
            if row[COL["response"]].strip() != "IFNg release":
                continue
            counts["ifng_rows"] += 1
            if not row[COL["host"]].startswith("Homo sapiens"):
                continue
            counts["human_rows"] += 1
            if row[COL["epitope_type"]] != "Linear peptide":
                continue
            peptide = row[COL["peptide"]].strip().upper()
            if not (MIN_LEN <= len(peptide) <= MAX_LEN) or not set(peptide) <= STANDARD:
                continue
            counts["linear_standard_8_30"] += 1
            writer.writerow([row[COL[f]].strip() if f != "peptide" else peptide for f in FIELDS])
            counts["written"] += 1

    for key, value in counts.items():
        print(f"{key}\t{value}")


if __name__ == "__main__":
    sys.exit(main())
