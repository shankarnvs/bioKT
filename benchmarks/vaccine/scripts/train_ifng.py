"""IFNepitope-style model: predicts whether a peptide induces IFN-gamma in human T-cell assays.

Data: IEDB T-cell export, IFN-gamma assays, human hosts (derived/ifng_tcell.tsv from extract_iedb_ifng.py).
Labels, per peptide:
  positive  if any human IFN-gamma assay for it is Positive (Positive, -Low, -Intermediate, -High)
  negative  if it has only Negative assays
  peptides with both kinds of result are excluded as conflicting
Features: amino-acid composition (20), dipeptide composition (400), length (1).
Model: logistic regression (standardized features), exported as plain text for the Kotlin predictor.
Split: 80/20 by cluster, where peptides that share any 9-mer or any publication (PMID) are in one
cluster. So no test peptide shares a 9-mer with a training peptide, and no publication is split across
train and test. Study-level grouping matters because one study's assay conventions can mimic a signal. A plain peptide-level split was tried first: 54% of its test
peptides shared a 9-mer with training, which inflated scores. Nothing is tuned on the test set.

Outputs (benchmarks/vaccine/results/ifng/):
    ifng_weights.txt   standardized logistic weights
    ifng_eval.tsv      test metrics
    ifng_parity.tsv    predictions for a fixed set of peptides, for the Kotlin parity test

Usage (from repository root):
    python benchmarks/vaccine/scripts/train_ifng.py
"""
import csv
import random
import sys
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, matthews_corrcoef, roc_auc_score
from sklearn.preprocessing import StandardScaler

DATA = Path("benchmarks/vaccine/data/iedb/derived/ifng_tcell.tsv")
OUT = Path("benchmarks/vaccine/results/ifng")
AA = "ACDEFGHIKLMNPQRSTVWY"
DIPEPTIDES = [a + b for a in AA for b in AA]
POSITIVE_PREFIX = "pos"
NEGATIVE_PREFIX = "neg"


def load_labels():
    """Returns (labels, conflicting count, pmids) where pmids maps each peptide to its publications."""
    pos, neg = set(), set()
    pmids = {}
    with open(DATA, encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if not row["host"].startswith("Homo sapiens"):
                continue
            peptide = row["peptide"]
            q = row["qualitative"].lower()
            if q.startswith(POSITIVE_PREFIX):
                pos.add(peptide)
            elif q.startswith(NEGATIVE_PREFIX):
                neg.add(peptide)
            else:
                continue
            if row["pmid"]:
                pmids.setdefault(peptide, set()).add(row["pmid"])
    conflicting = pos & neg
    labels = {p: 1 for p in pos - conflicting}
    labels.update({p: 0 for p in neg - pos})
    return labels, len(conflicting), pmids


def features(peptide):
    n = len(peptide)
    aa = np.array([peptide.count(a) / n for a in AA])
    di = np.zeros(len(DIPEPTIDES))
    for i in range(n - 1):
        di[DIPEPTIDES.index(peptide[i:i + 2])] += 1
    di = di / max(n - 1, 1)
    return np.concatenate([aa, di, [n / 25.0]])


def cluster_peptides(peptides, pmids, k=9):
    """Group peptides that share a k-mer or a publication (transitively). Overlapping peptides from one
    protein, and peptides from one study, then never straddle the train/test split.
    Returns a dict peptide -> cluster id."""
    parent = {p: p for p in peptides}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    first_owner = {}
    first_study = {}
    for p in peptides:
        for i in range(len(p) - k + 1):
            kmer = p[i:i + k]
            if kmer in first_owner:
                union(first_owner[kmer], p)
            else:
                first_owner[kmer] = p
        for study in pmids.get(p, ()):
            if study in first_study:
                union(first_study[study], p)
            else:
                first_study[study] = p
    return {p: find(p) for p in peptides}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    labels, conflicting, pmids = load_labels()
    clusters = cluster_peptides(sorted(labels), pmids)
    cluster_ids = sorted(set(clusters.values()))
    rng = random.Random(1)
    rng.shuffle(cluster_ids)
    test_clusters = set(cluster_ids[:int(0.2 * len(cluster_ids))])
    peptides = sorted(labels)
    train_p = [p for p in peptides if clusters[p] not in test_clusters]
    test_p = [p for p in peptides if clusters[p] in test_clusters]
    rng.shuffle(train_p)
    rng.shuffle(test_p)

    train_kmers = {p[i:i + 9] for p in train_p for i in range(len(p) - 8)}
    leaked = sum(1 for p in test_p if any(p[i:i + 9] in train_kmers for i in range(len(p) - 8)))

    x_train = np.array([features(p) for p in train_p])
    y_train = np.array([labels[p] for p in train_p])
    x_test = np.array([features(p) for p in test_p])
    y_test = np.array([labels[p] for p in test_p])

    scaler = StandardScaler().fit(x_train)
    model = LogisticRegression(C=1.0, max_iter=2000, class_weight="balanced")
    model.fit(scaler.transform(x_train), y_train)

    prob = model.predict_proba(scaler.transform(x_test))[:, 1]
    pred = (prob >= 0.5).astype(int)
    auc = roc_auc_score(y_test, prob)
    acc = accuracy_score(y_test, pred)
    mcc = matthews_corrcoef(y_test, pred)
    majority_acc = max(np.mean(y_test), 1 - np.mean(y_test))

    # Length-only baseline: the same logistic model on length alone.
    base_scaler = StandardScaler().fit(x_train[:, -1:])
    base = LogisticRegression(class_weight="balanced", max_iter=2000).fit(base_scaler.transform(x_train[:, -1:]), y_train)
    base_auc = roc_auc_score(y_test, base.predict_proba(base_scaler.transform(x_test[:, -1:]))[:, 1])

    # Comparison only (not shipped): gradient boosting on the same split.
    import lightgbm as lgb
    gbm = lgb.LGBMClassifier(n_estimators=400, learning_rate=0.05, num_leaves=31,
                             class_weight="balanced", random_state=0, verbose=-1)
    gbm.fit(x_train, y_train)
    gbm_auc = roc_auc_score(y_test, gbm.predict_proba(x_test)[:, 1])

    # Export: effective linear weights on raw features, so Kotlin needs no scaler.
    w = model.coef_[0] / scaler.scale_
    b = model.intercept_[0] - np.sum(model.coef_[0] * scaler.mean_ / scaler.scale_)
    with open(OUT / "ifng_weights.txt", "w", encoding="utf-8") as f:
        f.write(f"{len(w)}\n")
        f.write("\n".join(f"{v:.10g}" for v in w) + "\n")
        f.write(f"{b:.10g}\n")

    with open(OUT / "ifng_eval.tsv", "w", encoding="utf-8") as f:
        f.write("metric\tvalue\n")
        f.write(f"peptides_positive\t{int(sum(labels.values()))}\n")
        f.write(f"peptides_negative\t{len(labels) - int(sum(labels.values()))}\n")
        f.write(f"conflicting_excluded\t{conflicting}\n")
        f.write(f"train_peptides\t{len(train_p)}\ntest_peptides\t{len(test_p)}\n")
        f.write(f"clusters\t{len(cluster_ids)}\n")
        f.write(f"test_peptides_sharing_9mer_with_train\t{leaked}\n")
        f.write(f"test_auc\t{auc:.4f}\n")
        f.write(f"test_accuracy\t{acc:.4f}\n")
        f.write(f"test_mcc\t{mcc:.4f}\n")
        f.write(f"majority_accuracy\t{majority_acc:.4f}\n")
        f.write(f"baseline_length_auc\t{base_auc:.4f}\n")
        f.write(f"lightgbm_test_auc_not_shipped\t{gbm_auc:.4f}\n")

    # Parity: the first 20 test peptides with their probabilities.
    with open(OUT / "ifng_parity.tsv", "w", encoding="utf-8") as f:
        f.write("peptide\tprobability\n")
        for p, q in zip(test_p[:20], prob[:20]):
            f.write(f"{p}\t{q:.8g}\n")

    print(open(OUT / "ifng_eval.tsv", encoding="utf-8").read())


if __name__ == "__main__":
    main()
