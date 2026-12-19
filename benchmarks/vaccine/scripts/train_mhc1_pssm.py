"""Train per-allele 9-mer PSSM scorers for MHC class I binding from IEDB records.

Input : benchmarks/vaccine/data/iedb/derived/mhc1_binding_ABCs.tsv
        (written by extract_iedb_mhc1.py; git-ignored)
Output: biokt/mhc/mhc1-pssm.tsv   (weights read by biokt.mhc.MhcIPredictor)
        benchmarks/vaccine/results/mhc1_test_predictions.tsv
        benchmarks/vaccine/results/mhc1_eval.tsv

Labels: a peptide-allele pair is a binder if its median IC50 <= 500 nM and a non-binder
if its median IC50 >= 5000 nM (ambiguous values in between are excluded).
Split : by PubMed ID. PMIDs with pmid % 5 == 0 are held out for testing (about 20%).
Model : log-odds PSSM. weight[pos][aa] = log( P(aa|binder, pos) / P(aa|all, pos) ),
        pseudocount 1 per residue. Score = sum of weights over the nine positions.

Usage (repository root):
    python benchmarks/vaccine/scripts/train_mhc1_pssm.py
"""
import csv
import math
import os
from collections import defaultdict
from statistics import median

DERIVED = "benchmarks/vaccine/data/iedb/derived/mhc1_binding_ABCs.tsv"
WEIGHTS = "biokt/mhc/mhc1-pssm.tsv"
RESULTS = "benchmarks/vaccine/results"
AA = "ACDEFGHIKLMNPQRSTVWY"
LEN = 9
BINDER_MAX = 500.0
NONBINDER_MIN = 5000.0
TEST_MOD = 5


def load():
    values = defaultdict(list)  # (allele, peptide, pmid) -> [ic50, ...]
    with open(DERIVED, encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            pep = row["peptide"]
            if len(pep) != LEN or any(c not in AA for c in pep):
                continue
            try:
                pmid = int(row["pmid"])
            except ValueError:
                continue
            values[(row["allele"], pep, pmid)].append(float(row["ic50_nM"]))
    # One value per allele-peptide-PMID: median of replicate assays.
    per_pair = {}
    for (allele, pep, pmid), vals in values.items():
        per_pair[(allele, pep, pmid)] = median(vals)
    labelled = []
    for (allele, pep, pmid), ic50 in per_pair.items():
        if ic50 <= BINDER_MAX:
            label = 1
        elif ic50 >= NONBINDER_MIN:
            label = 0
        else:
            continue
        labelled.append((allele, pep, pmid, label))
    return labelled


def train(rows):
    """Return {allele: [[weight for aa in AA] for pos in 0..8]}."""
    models = {}
    by_allele = defaultdict(list)
    for allele, pep, pmid, label in rows:
        by_allele[allele].append((pep, label))
    for allele, items in by_allele.items():
        n_all = len(items)
        n_bind = sum(lbl for _, lbl in items)
        if n_bind == 0 or n_bind == n_all:
            continue
        counts_all = [[1] * 20 for _ in range(LEN)]   # pseudocount 1
        counts_bind = [[1] * 20 for _ in range(LEN)]
        for pep, lbl in items:
            for pos, c in enumerate(pep):
                a = AA.index(c)
                counts_all[pos][a] += 1
                if lbl:
                    counts_bind[pos][a] += 1
        weights = []
        for pos in range(LEN):
            tot_all = sum(counts_all[pos])
            tot_bind = sum(counts_bind[pos])
            row = []
            for a in range(20):
                p_bind = counts_bind[pos][a] / tot_bind
                p_all = counts_all[pos][a] / tot_all
                row.append(math.log(p_bind / p_all))
            weights.append(row)
        models[allele] = weights
    return models


def score(weights, pep):
    return sum(weights[pos][AA.index(c)] for pos, c in enumerate(pep))


def auc(pos_scores, neg_scores):
    """Mann-Whitney AUC with ties counted as half."""
    if not pos_scores or not neg_scores:
        return float("nan")
    combined = sorted([(s, 1) for s in pos_scores] + [(s, 0) for s in neg_scores])
    rank_sum = 0.0
    i = 0
    while i < len(combined):
        j = i
        while j + 1 < len(combined) and combined[j + 1][0] == combined[i][0]:
            j += 1
        avg_rank = (i + j) / 2.0 + 1
        for k in range(i, j + 1):
            if combined[k][1] == 1:
                rank_sum += avg_rank
        i = j + 1
    n_pos = len(pos_scores)
    n_neg = len(neg_scores)
    return (rank_sum - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg)


def main():
    rows = load()
    train_rows = [r for r in rows if r[2] % TEST_MOD != 0]
    test_rows = [r for r in rows if r[2] % TEST_MOD == 0]
    print(f"labelled pairs: {len(rows):,} (train {len(train_rows):,}, test {len(test_rows):,})")

    models = train(train_rows)
    os.makedirs(os.path.dirname(WEIGHTS), exist_ok=True)
    with open(WEIGHTS, "w", encoding="utf-8", newline="") as f:
        f.write("# BioKt MHC class I 9-mer PSSM weights (log-odds, binder vs all), trained on IEDB\n")
        f.write("allele\tposition\taa\tweight\n")
        for allele in sorted(models):
            for pos in range(LEN):
                for a, aa in enumerate(AA):
                    f.write(f"{allele}\t{pos + 1}\t{aa}\t{models[allele][pos][a]:.6f}\n")

    os.makedirs(RESULTS, exist_ok=True)
    eval_rows = []
    pred_rows = []
    for allele in sorted(models):
        pos_s, neg_s = [], []
        for a, pep, pmid, label in test_rows:
            if a != allele:
                continue
            s = score(models[allele], pep)
            pred_rows.append((allele, pep, pmid, label, s))
            (pos_s if label else neg_s).append(s)
        n_train = sum(1 for r in train_rows if r[0] == allele)
        eval_rows.append((allele, n_train, len(pos_s), len(neg_s), auc(pos_s, neg_s)))
    with open(os.path.join(RESULTS, "mhc1_test_predictions.tsv"), "w", encoding="utf-8", newline="") as f:
        f.write("allele\tpeptide\tpmid\tlabel\tscore\n")
        for allele, pep, pmid, label, s in pred_rows:
            f.write(f"{allele}\t{pep}\t{pmid}\t{label}\t{s:.6f}\n")
    with open(os.path.join(RESULTS, "mhc1_eval.tsv"), "w", encoding="utf-8", newline="") as f:
        f.write("allele\ttrain_pairs\ttest_binders\ttest_nonbinders\ttest_auc\n")
        for allele, n_train, npos, nneg, a in eval_rows:
            f.write(f"{allele}\t{n_train}\t{npos}\t{nneg}\t{a:.4f}\n")
    for allele, n_train, npos, nneg, a in eval_rows:
        print(f"{allele:12s} train={n_train:6d} test+={npos:5d} test-={nneg:5d} AUC={a:.4f}")


if __name__ == "__main__":
    main()
