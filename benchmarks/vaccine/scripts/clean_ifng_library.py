"""Step 1 of cleaning the IFN-gamma peptide library: remove duplicates and overlapping library peptides.

Reads the IEDB T-cell export (tcell_full_v3.zip) and keeps human IFN-gamma assays with linear peptides
that have a defined HLA restriction, a standard amino-acid sequence of 8 to 30 residues, and a
positive or negative qualitative result.

Cleaning, in order (each step's counts are written to the report):
  1. Exact duplicates: one row per (peptide, allele, PMID, label). The number of assays is kept.
  2. Overlapping library peptides: within one (PMID, source protein), a peptide is dropped if its
     residues overlap a peptide already kept from that study and protein. Peptides are considered in
     order of start position, so a 15-mer scan keeps a non-overlapping tiling rather than every window.
     Overlap is decided on the peptide, not the allele: the first allele of a peptide is kept.
     Rows without a source protein or start position cannot be placed, so they are kept and counted.

Conflicting labels (the same peptide positive in one study and negative in another) are NOT changed
here. They are counted in the report and handled in a later step.

Outputs:
    benchmarks/vaccine/data/iedb/derived/ifng_library_clean.tsv   (git-ignored)
    benchmarks/vaccine/results/ifng/cleaning_report.tsv            (tracked)

Usage (repository root):
    python benchmarks/vaccine/scripts/clean_ifng_library.py
"""
import collections
import csv
import io
import os
import sys
import zipfile

ZIP = "benchmarks/vaccine/data/iedb/tcell_full_v3.zip"
DERIVED = "benchmarks/vaccine/data/iedb/derived"
RESULTS = "benchmarks/vaccine/results/ifng"
STANDARD = set("ACDEFGHIKLMNPQRSTVWY")
MIN_LEN, MAX_LEN = 8, 30

# Column indices in tcell_full_v3.csv (checked against the header).
COL_PMID = 3
COL_EPITOPE_TYPE = 10
COL_PEPTIDE = 11
COL_EPI_START = 15
COL_EPI_PARENT = 21
COL_HOST = 43
COL_METHOD = 118
COL_RESPONSE = 119
COL_QUAL = 122
COL_MHC_NAME = 141
COL_MHC_CLASS = 145


def read_raw():
    """Stream the export and return a list of dicts for the rows that pass the filters."""
    zf = zipfile.ZipFile(ZIP)
    records = []
    counts = collections.Counter()
    with zf.open("tcell_full_v3.csv") as raw:
        text = io.TextIOWrapper(raw, encoding="utf-8", errors="replace", newline="")
        reader = csv.reader(text)
        next(reader)  # category header
        next(reader)  # field header
        for row in reader:
            counts["rows_read"] += 1
            if len(row) <= COL_MHC_CLASS:
                continue
            if "IFN" not in row[COL_RESPONSE].upper() and "INTERFERON" not in row[COL_RESPONSE].upper():
                continue
            counts["ifn_rows"] += 1
            if not row[COL_HOST].startswith("Homo sapiens"):
                continue
            counts["human_ifn_rows"] += 1
            if row[COL_EPITOPE_TYPE] != "Linear peptide":
                continue
            peptide = row[COL_PEPTIDE].strip().upper()
            if not (MIN_LEN <= len(peptide) <= MAX_LEN) or not set(peptide) <= STANDARD:
                continue
            counts["linear_standard_8_30"] += 1
            allele = row[COL_MHC_NAME].strip()
            if not allele or allele.lower().startswith("hla class"):
                continue
            qual = row[COL_QUAL].lower()
            if qual.startswith("pos"):
                label = 1
            elif qual.startswith("neg"):
                label = 0
            else:
                continue
            counts["labelled_restricted_rows"] += 1
            start = row[COL_EPI_START].strip()
            records.append({
                "peptide": peptide, "allele": allele, "mhc_class": row[COL_MHC_CLASS],
                "label": label, "pmid": row[COL_PMID].strip(), "method": row[COL_METHOD],
                "parent": row[COL_EPI_PARENT].strip(), "start": int(start) if start.isdigit() else None,
            })
            if len(records) % 100000 == 0:
                print(f"kept {len(records):,} rows so far", file=sys.stderr, flush=True)
    return records, counts


def remove_exact_duplicates(records, report):
    """Step 1: one row per (peptide, allele, PMID, label). Keeps the assay count."""
    unique = {}
    for r in records:
        key = (r["peptide"], r["allele"], r["pmid"], r["label"])
        if key in unique:
            unique[key]["n_assays"] += 1
        else:
            r = dict(r)
            r["n_assays"] = 1
            unique[key] = r
    report.append(("1 exact duplicates removed", len(records), len(unique)))
    return list(unique.values())


def remove_overlapping_library_peptides(rows, report):
    """Step 2: within (PMID, source protein), drop peptides that overlap a kept peptide."""
    # Collapse alleles: one representative row per (PMID, protein, peptide, label).
    by_peptide = {}
    for r in rows:
        key = (r["pmid"], r["parent"], r["peptide"], r["label"])
        if key not in by_peptide:
            by_peptide[key] = r
    placeable = [r for r in by_peptide.values() if r["parent"] and r["start"] is not None]
    unplaceable = [r for r in by_peptide.values() if not (r["parent"] and r["start"] is not None)]

    groups = collections.defaultdict(list)
    for r in placeable:
        groups[(r["pmid"], r["parent"])].append(r)

    kept = []
    for members in groups.values():
        members.sort(key=lambda r: (r["start"], -len(r["peptide"])))
        kept_intervals = []
        for r in members:
            lo, hi = r["start"], r["start"] + len(r["peptide"]) - 1
            if any(not (hi < a or lo > b) for a, b in kept_intervals):
                continue
            kept_intervals.append((lo, hi))
            kept.append(r)
    report.append(("2 overlapping library peptides removed (placed rows)", len(placeable), len(kept)))
    report.append(("2 rows kept without protein or start (cannot be placed)", len(unplaceable), len(unplaceable)))
    return kept + unplaceable


def summarize(rows):
    peptides = {r["peptide"] for r in rows}
    labels = collections.defaultdict(set)
    for r in rows:
        labels[r["peptide"]].add(r["label"])
    conflicting = sum(1 for s in labels.values() if len(s) == 2)
    studies = {r["pmid"] for r in rows if r["pmid"]}
    proteins = {r["parent"] for r in rows if r["parent"]}
    return {
        "rows": len(rows),
        "unique_peptides": len(peptides),
        "positive_rows": sum(1 for r in rows if r["label"] == 1),
        "negative_rows": sum(1 for r in rows if r["label"] == 0),
        "peptides_with_conflicting_labels": conflicting,
        "studies": len(studies),
        "source_proteins": len(proteins),
    }


def main():
    os.makedirs(DERIVED, exist_ok=True)
    os.makedirs(RESULTS, exist_ok=True)
    records, counts = read_raw()
    report = []
    for key in ("rows_read", "ifn_rows", "human_ifn_rows", "linear_standard_8_30", "labelled_restricted_rows"):
        report.append((f"raw: {key}", counts[key], counts[key]))

    rows = remove_exact_duplicates(records, report)
    rows = remove_overlapping_library_peptides(rows, report)

    before = summarize(records)
    after = summarize(rows)
    with open(os.path.join(DERIVED, "ifng_library_clean.tsv"), "w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["peptide", "label", "allele", "mhc_class", "pmid", "source_protein", "start",
                         "n_assays", "method"])
        for r in sorted(rows, key=lambda r: (r["peptide"], r["allele"], r["pmid"])):
            writer.writerow([r["peptide"], r["label"], r["allele"], r["mhc_class"], r["pmid"],
                             r["parent"], "" if r["start"] is None else r["start"], r["n_assays"], r["method"]])

    with open(os.path.join(RESULTS, "cleaning_report.tsv"), "w", encoding="utf-8", newline="") as f:
        f.write("step\tcount_before\tcount_after\n")
        for step, before_n, after_n in report:
            f.write(f"{step}\t{before_n}\t{after_n}\n")
        f.write("\nsummary\tbefore\tafter\n")
        for k in after:
            f.write(f"{k}\t{before[k]}\t{after[k]}\n")
    print(open(os.path.join(RESULTS, "cleaning_report.tsv"), encoding="utf-8").read())


if __name__ == "__main__":
    main()
