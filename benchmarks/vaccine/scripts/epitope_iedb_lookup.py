"""Exact-match lookup of the 41 construct epitopes in the IEDB-derived datasets in this repo.

This is a lookup, not a prediction. It asks whether each construct epitope already appears in
labelled experimental data, which the predictors in this repo could not show.

Sources (all in benchmarks/vaccine/data/iedb/derived/):
  - ifng_dataset_v2_class1_peptides.tsv  (IFN-gamma, MHC class I, labelled 0/1)
  - ifng_dataset_v2_class2_peptides.tsv  (IFN-gamma, MHC class II, labelled 0/1)
  - positive_linear_peptides.txt         (linear peptides with a positive B-cell assay in IEDB, unlabelled)

Output: results/epitope_iedb_lookup.tsv, one row per construct epitope.

Usage (system Python, standard library only):
  python epitope_iedb_lookup.py
"""
import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))
VACCINE = os.path.join(HERE, "..")
EPI = os.path.join(VACCINE, "results", "epitope_locations.tsv")
DERIVED = os.path.join(VACCINE, "data", "iedb", "derived")
OUT = os.path.join(VACCINE, "results", "epitope_iedb_lookup.tsv")


def load_labelled(path):
    """peptide -> (label, n_pos_publications, n_neg_publications), merging duplicates by max positives."""
    table = {}
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            p = row["peptide"].strip().upper()
            label = int(row["label"])
            pos = int(row["n_pos_publications"] or 0)
            neg = int(row["n_neg_publications"] or 0)
            prev = table.get(p)
            if prev is None or (pos, -neg) > (prev[1], -prev[2]):
                table[p] = (label, pos, neg)
    return table


def main():
    class1 = load_labelled(os.path.join(DERIVED, "ifng_dataset_v2_class1_peptides.tsv"))
    class2 = load_labelled(os.path.join(DERIVED, "ifng_dataset_v2_class2_peptides.tsv"))
    with open(os.path.join(DERIVED, "positive_linear_peptides.txt")) as fh:
        bcell = {line.strip().upper() for line in fh if line.strip()}

    rows = []
    with open(EPI) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            pep = r["peptide"].strip().upper()
            cls = r["class"]
            ifng = None
            if cls == "CTL":
                ifng = class1.get(pep)
            elif cls == "HTL":
                ifng = class2.get(pep)
            if ifng is None:
                ifng_status = "absent"
            elif ifng[0] == 1:
                ifng_status = f"IFN-g positive ({ifng[1]} pub)"
            else:
                ifng_status = f"IFN-g negative ({ifng[2]} pub)"
            partial = ""
            if ifng is None and cls in ("CTL", "HTL"):
                pool = class1 if cls == "CTL" else class2
                partial = ";".join(sorted(q for q in pool if (pep in q or q in pep) and q != pep)[:3])
            if cls == "Bcell":
                bc = "yes" if pep in bcell else "no"
            else:
                bc = "n/a"
            rows.append([cls, r["order"], pep, r["source_protein"], ifng_status, partial or "-", bc])

    # IFN-g test: CTL vs class I data, HTL vs class II data. B-cell test: B-cell epitopes only.
    with open(OUT, "w") as fh:
        fh.write("class\torder\tpeptide\tsource_protein\tifng_iedb_status\tifng_partial_overlap\tbcell_linear_positive_in_iedb\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")

    def summary(cls):
        sub = [r for r in rows if r[0] == cls]
        ifng_pos = sum(1 for r in sub if r[4].startswith("IFN-g positive"))
        ifng_neg = sum(1 for r in sub if r[4].startswith("IFN-g negative"))
        absent = sum(1 for r in sub if r[4] == "absent")
        partial = sum(1 for r in sub if r[5] != "-")
        print(f"  {cls}: {partial} with a partial (substring) overlap, not an exact match")
        bc = sum(1 for r in sub if r[6] == "yes")
        return len(sub), ifng_pos, ifng_neg, absent, bc

    print(f"{'class':<8}{'n':>4}{'IFN+':>6}{'IFN-':>6}{'absent':>8}{'Bcell_linear+':>15}")
    for cls in ["CTL", "HTL", "Bcell"]:
        n, p, ng, a, b = summary(cls)
        print(f"{cls:<8}{n:>4}{p:>6}{ng:>6}{a:>8}{b:>15}")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
