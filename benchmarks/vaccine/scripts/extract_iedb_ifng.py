"""Stream the IEDB T-cell export and keep linear-peptide assays that measured IFN-gamma.

Reads tcell_full_v3.csv from the zip (never written to disk). Writes, for each assay row:
    peptide  mhc_class  allele  qualitative  response  method  host  pmid

Also writes the distinct "Response measured" values that mention IFN or interferon, with counts, so the
label definition can be checked against the data.

Outputs (git-ignored, under data/iedb/derived/):
    ifng_tcell.tsv
    ifng_response_values.tsv

Usage (from repository root):
    python benchmarks/vaccine/scripts/extract_iedb_ifng.py
"""
import collections
import csv
import io
import os
import sys
import zipfile

ZIP = "benchmarks/vaccine/data/iedb/tcell_full_v3.zip"
OUT_DIR = "benchmarks/vaccine/data/iedb/derived"

COL_PMID = 3            # Reference, PMID
COL_EPITOPE_TYPE = 10   # Epitope, Object Type
COL_PEPTIDE = 11        # Epitope, Name
COL_HOST = 43           # Host, Name
COL_METHOD = 118        # Assay, Method
COL_RESPONSE = 119      # Assay, Response measured
COL_QUAL = 122          # Assay, Qualitative Measurement
COL_MHC_NAME = 141      # MHC Restriction, Name
COL_MHC_CLASS = 145     # MHC Restriction, Class

STANDARD = set("ACDEFGHIKLMNPQRSTVWY")


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    zf = zipfile.ZipFile(ZIP)
    rows = 0
    kept = 0
    response_counts = collections.Counter()
    with zf.open("tcell_full_v3.csv") as raw, \
            open(os.path.join(OUT_DIR, "ifng_tcell.tsv"), "w", encoding="utf-8", newline="") as out:
        text = io.TextIOWrapper(raw, encoding="utf-8", errors="replace", newline="")
        reader = csv.reader(text)
        next(reader)  # category header
        next(reader)  # field header
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["peptide", "mhc_class", "allele", "qualitative", "response", "method", "host", "pmid"])
        for row in reader:
            rows += 1
            if rows % 500000 == 0:
                print(f"processed {rows:,} rows, kept {kept:,}", file=sys.stderr, flush=True)
            if len(row) <= COL_MHC_CLASS:
                continue
            response = row[COL_RESPONSE]
            upper = response.upper()
            if "IFN" in upper or "INTERFERON" in upper:
                response_counts[response] += 1
            else:
                continue
            if row[COL_EPITOPE_TYPE] != "Linear peptide":
                continue
            peptide = row[COL_PEPTIDE].strip().upper()
            if not peptide or any(c not in STANDARD for c in peptide):
                continue
            writer.writerow([peptide, row[COL_MHC_CLASS], row[COL_MHC_NAME], row[COL_QUAL],
                             response, row[COL_METHOD], row[COL_HOST], row[COL_PMID]])
            kept += 1

    with open(os.path.join(OUT_DIR, "ifng_response_values.tsv"), "w", encoding="utf-8", newline="") as out:
        out.write("response\tcount\n")
        for value, count in response_counts.most_common():
            out.write(f"{value}\t{count}\n")
    print(f"rows read {rows:,}; IFN-gamma linear-peptide rows kept {kept:,}")


if __name__ == "__main__":
    main()
