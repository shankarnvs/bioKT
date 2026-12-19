"""MHC class II (HLA-DRB1) 9-mer PSSM, trained on IEDB quantitative binding data.

Input : benchmarks/vaccine/data/iedb/derived/mhc2_binding_DRB1.tsv (from extract_iedb_mhc2.py; git-ignored)
Output: biokt/mhc/mhc2-pssm.tsv                       weights read by biokt.mhc.MhcIIPredictor
        benchmarks/vaccine/results/mhc2_eval.tsv      held-out AUCs per allele, and paper HTL check

Labels: a peptide-allele pair is a binder if its median IC50 <= 500 nM, a non-binder if >= 5000 nM.
Windows: each labelled peptide (9-30 residues) is split into its 9-mers, and each window inherits the
peptide's label. This is a simplification. Class II binding cores are not known from IEDB records, so
some windows are labelled wrongly. The effect is expected to lower the AUC.
Scoring: a peptide's score is the maximum PSSM score over its 9-mers.
Split : by PubMed ID. PMIDs with pmid % 5 == 0 are the test set (about 20%).

The PSSM training is shared with the class I script (train_mhc1_pssm.py), so the two models are built the same way.

Usage (repository root):
    python benchmarks/vaccine/scripts/train_mhc2_pssm.py
"""
import csv
import os
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median

sys.path.insert(0, os.path.dirname(__file__))
import train_mhc1_pssm as pssm  # noqa: E402  (shared PSSM training and AUC code)

DERIVED = "benchmarks/vaccine/data/iedb/derived/mhc2_binding_DRB1.tsv"
WEIGHTS = "biokt/mhc/mhc2-pssm.tsv"
RESULTS = "benchmarks/vaccine/results"
PAPER_HTL = "benchmarks/vaccine/data/paper_table2_epitopes.tsv"
AA = pssm.AA
LEN = 9
TEST_MOD = 5


def load_peptide_labels():
    """Returns [(allele, peptide, pmid, label)] with one median IC50 per allele-peptide-PMID."""
    values = defaultdict(list)
    with open(DERIVED, encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            pep = row["peptide"]
            if not (LEN <= len(pep) <= 30) or any(c not in AA for c in pep):
                continue
            try:
                pmid = int(row["pmid"])
                ic50 = float(row["ic50_nM"])
            except ValueError:
                continue
            values[(row["allele"], pep, pmid)].append(ic50)
    labelled = []
    for (allele, pep, pmid), vals in values.items():
        ic50 = median(vals)
        if ic50 <= pssm.BINDER_MAX:
            labelled.append((allele, pep, pmid, 1))
        elif ic50 >= pssm.NONBINDER_MIN:
            labelled.append((allele, pep, pmid, 0))
    return labelled


def windows(pep):
    return [pep[i:i + LEN] for i in range(len(pep) - LEN + 1)]


def window_rows(peptide_rows):
    out = []
    for allele, pep, pmid, label in peptide_rows:
        for w in windows(pep):
            out.append((allele, w, pmid, label))
    return out


def peptide_score(weights, pep):
    return max(pssm.score(weights, w) for w in windows(pep))


def read_fasta_sequences(folder):
    seqs = []
    for path in sorted(Path(folder).glob("*.fasta")):
        body = [l.strip() for l in path.read_text(encoding="utf-8").splitlines() if not l.startswith(">")]
        seqs.append("".join(body).upper())
    return seqs


def paper_htl_check(models):
    """Percentile rank of each paper HTL epitope among all 9-mers of the eight candidate proteins.
    A peptide's score is its best 9-mer over the held-out alleles, and the same best-allele rule is used
    for the background 9-mers. Mirrors the class I CTL check. The sample is small and not a validated test."""
    htl = []
    with open(PAPER_HTL, encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["class"].strip().upper() == "HTL":
                htl.append(row["peptide"].strip().upper())

    def best_score(seq):
        return max(pssm.score(models[a], seq) for a in models)

    background = []
    for seq in read_fasta_sequences("benchmarks/vaccine/data/uniprot"):
        background.extend(best_score(w) for w in windows(seq))
    background.sort()
    out = []
    for i, pep in enumerate(htl, 1):
        s = max(best_score(w) for w in windows(pep))
        pct = sum(1 for b in background if b <= s) / len(background)
        out.append((i, pep, len(pep), s, pct))
    return out


def main():
    rows = load_peptide_labels()
    train_rows = [r for r in rows if r[2] % TEST_MOD != 0]
    test_rows = [r for r in rows if r[2] % TEST_MOD == 0]
    print(f"labelled peptide-allele pairs: {len(rows):,} (train {len(train_rows):,}, test {len(test_rows):,})")

    models = pssm.train(window_rows(train_rows))
    print(f"alleles with trained models: {len(models)}")

    os.makedirs(os.path.dirname(WEIGHTS), exist_ok=True)
    with open(WEIGHTS, "w", encoding="utf-8", newline="") as f:
        f.write("# BioKt MHC class II 9-mer PSSM weights (log-odds, binder vs all windows), trained on IEDB\n")
        f.write("allele\tposition\taa\tweight\n")
        for allele in sorted(models):
            for pos in range(LEN):
                for a, aa in enumerate(AA):
                    f.write(f"{allele}\t{pos + 1}\t{aa}\t{models[allele][pos][a]:.6f}\n")

    os.makedirs(RESULTS, exist_ok=True)
    eval_rows = []
    for allele in sorted(models):
        pos_s, neg_s = [], []
        for a, pep, pmid, label in test_rows:
            if a != allele:
                continue
            (pos_s if label else neg_s).append(peptide_score(models[allele], pep))
        n_train = sum(1 for r in train_rows if r[0] == allele)
        eval_rows.append((allele, n_train, len(pos_s), len(neg_s), pssm.auc(pos_s, neg_s)))

    with open(os.path.join(RESULTS, "mhc2_eval.tsv"), "w", encoding="utf-8", newline="") as f:
        f.write("allele\ttrain_pairs\ttest_binders\ttest_nonbinders\ttest_auc\n")
        for allele, n_train, npos, nneg, a in eval_rows:
            f.write(f"{allele}\t{n_train}\t{npos}\t{nneg}\t{a:.4f}\n")
    print(open(os.path.join(RESULTS, "mhc2_eval.tsv"), encoding="utf-8").read())

    # Parity file for the Kotlin scorer: peptide scores for the first test rows of each allele.
    parity = []
    seen = defaultdict(int)
    for a, pep, pmid, label in test_rows:
        if a in models and seen[a] < 10:
            seen[a] += 1
            parity.append((a, pep, peptide_score(models[a], pep)))
    with open(os.path.join(RESULTS, "mhc2_parity.tsv"), "w", encoding="utf-8", newline="") as f:
        f.write("allele\tpeptide\tscore\n")
        for a, pep, s in parity:
            f.write(f"{a}\t{pep}\t{s:.6f}\n")

    htl = paper_htl_check(models)
    with open(os.path.join(RESULTS, "mhc2_htl_ranking.tsv"), "w", encoding="utf-8", newline="") as f:
        f.write("order\tpeptide\tlength\tbest_score\tbackground_percentile\n")
        for order, pep, length, score_, pct in htl:
            f.write(f"{order}\t{pep}\t{length}\t{score_:.4f}\t{pct:.4f}\n")
    if htl:
        pcts = sorted(p for *_, p in htl)
        print(f"paper HTL epitopes: {len(htl)}; median background percentile {pcts[len(pcts) // 2]:.3f}")


if __name__ == "__main__":
    main()
