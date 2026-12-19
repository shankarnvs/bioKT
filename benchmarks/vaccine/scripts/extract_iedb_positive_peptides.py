"""Collect linear peptides with a positive qualitative result from the IEDB MHC ligand export.

Used to label proteins for the antigenicity model: a protein is labelled immunogenic if it contains
at least one of these peptides. The source is IEDB's MHC ligand export, so these are MHC binding/elution
positives, not T-cell or B-cell assay positives. See benchmarks/vaccine/README.md for the caveat.

Output: benchmarks/vaccine/data/iedb/derived/positive_linear_peptides.txt (git-ignored), one peptide per line.
"""
import csv
import io
import os
import sys
import zipfile

ZIP = "benchmarks/vaccine/data/iedb/mhc_ligand_full_single_file.zip"
OUT = "benchmarks/vaccine/data/iedb/derived/positive_linear_peptides.txt"
COL_EPITOPE_TYPE = 10
COL_PEPTIDE = 11
COL_QUAL = 94
AA = set("ACDEFGHIKLMNPQRSTVWY")


def main():
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    zf = zipfile.ZipFile(ZIP)
    peptides = set()
    rows = 0
    with zf.open("mhc_ligand_full.csv") as raw:
        reader = csv.reader(io.TextIOWrapper(raw, encoding="utf-8", errors="replace", newline=""))
        next(reader)
        next(reader)
        for row in reader:
            rows += 1
            if rows % 1000000 == 0:
                print(f"processed {rows:,} rows, {len(peptides):,} peptides", file=sys.stderr, flush=True)
            if len(row) <= COL_QUAL:
                continue
            if row[COL_EPITOPE_TYPE] != "Linear peptide":
                continue
            if not row[COL_QUAL].startswith("Positive"):
                continue
            pep = row[COL_PEPTIDE].strip().upper()
            if 8 <= len(pep) <= 30 and set(pep) <= AA:
                peptides.add(pep)
    with open(OUT, "w", encoding="utf-8", newline="\n") as f:
        for p in sorted(peptides):
            f.write(p + "\n")
    print(f"done: {rows:,} rows, {len(peptides):,} unique positive linear peptides -> {OUT}")


if __name__ == "__main__":
    main()
