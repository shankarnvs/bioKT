"""Stream the IEDB MHC ligand export and keep class II (HLA-DRB1) binding records.

Adapted from extract_iedb_mhc1.py. Peptides are 9-30 residues, because class II ligands are longer than class I.

Reads mhc_ligand_full.csv directly from the zip (the 10 GB CSV is never written to disk).
Writes data/iedb/derived/mhc1_binding_ABCs.tsv (ignored by git) with one row per assay:
    allele  peptide  pmid  ic50_nM  inequality  qualitative  assay_method

Usage (from repository root):
    python benchmarks/vaccine/scripts/extract_iedb_mhc1.py
"""
import csv
import io
import os
import sys
import zipfile

ZIP = "benchmarks/vaccine/data/iedb/mhc_ligand_full_single_file.zip"
OUT = "benchmarks/vaccine/data/iedb/derived/mhc2_binding_DRB1.tsv"

# HLA alleles used by the paper for CTL prediction (Section 2.2).
ALLELES = None  # all HLA-DRB1 alleles; filtered by prefix below

# Column indices in mhc_ligand_full.csv (two header rows; verified against the header).
COL_EPITOPE_TYPE = 10   # e.g. "Linear peptide"
COL_PEPTIDE = 11        # epitope sequence
COL_PMID = 3            # PubMed ID of the source reference
COL_ALLELE = 107        # MHC Restriction, Name
COL_MHC_CLASS = 111     # MHC Restriction, Class
COL_METHOD = 90         # Assay, Method
COL_QUAL = 94           # Assay, Qualitative Measurement
COL_INEQ = 95           # Assay, Measurement Inequality
COL_QUANT = 96          # Assay, Quantitative measurement
COL_UNITS = 92          # Assay, Units
COL_RESPONSE = 91       # Assay, Response measured


def main():
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    zf = zipfile.ZipFile(ZIP)
    stats = {"rows": 0, "kept": 0}
    with zf.open("mhc_ligand_full.csv") as raw, open(OUT, "w", encoding="utf-8", newline="") as out:
        text = io.TextIOWrapper(raw, encoding="utf-8", errors="replace", newline="")
        reader = csv.reader(text)
        next(reader)  # category header
        next(reader)  # field header
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["allele", "peptide", "pmid", "ic50_nM", "inequality", "qualitative", "assay_method"])
        for row in reader:
            stats["rows"] += 1
            if stats["rows"] % 500000 == 0:
                print(f"processed {stats['rows']:,} rows, kept {stats['kept']:,}", file=sys.stderr, flush=True)
            if len(row) <= COL_RESPONSE:
                continue
            if row[COL_EPITOPE_TYPE] != "Linear peptide":
                continue
            if row[COL_MHC_CLASS] != "II":
                continue
            allele = row[COL_ALLELE]
            if not allele.startswith("HLA-DRB1*"):
                continue
            peptide = row[COL_PEPTIDE].strip().upper()
            if not (9 <= len(peptide) <= 30) or not set(peptide) <= set("ACDEFGHIKLMNPQRSTVWY"):
                continue
            response = row[COL_RESPONSE].lower()
            # Quantitative affinity measurements (IEDB labels these IC50 / KD / EC50 responses).
            if not any(k in response for k in ("ic50", "kd", "ec50", "binding")):
                continue
            if row[COL_UNITS].strip().lower() != "nm":
                continue
            try:
                value = float(row[COL_QUANT].strip())
            except ValueError:
                continue
            writer.writerow([allele, peptide, row[COL_PMID], f"{value:.6g}",
                             row[COL_INEQ].strip(), row[COL_QUAL].strip(), row[COL_METHOD].strip()])
            stats["kept"] += 1
    print(f"done: {stats['rows']:,} rows scanned, {stats['kept']:,} class II binding records kept -> {OUT}")


if __name__ == "__main__":
    main()
