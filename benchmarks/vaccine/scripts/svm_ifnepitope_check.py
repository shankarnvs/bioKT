"""Check the SVM used by IFNepitope (Dhanda et al. 2013) against our data.

IFNepitope's SVM (SVM_light) uses amino-acid and dipeptide composition. Part A trains the same kind of
model on the IFNepitope sets (external/ifnepitope) with 5-fold cross-validation, and reports the same
metrics as the paper. Part B trains it on the v2 IEDB dataset with the publication holdout and per-split
length matching used by train_ifng_v2.py.

Kernels: linear (SVM_light default) and RBF. Feature scaling is fitted on the training folds only.
Output: results/ifng/svm_check.tsv

Usage (repository root):
    python benchmarks/vaccine/scripts/svm_ifnepitope_check.py
"""
import random
import sys
from pathlib import Path

import numpy as np
from sklearn.metrics import accuracy_score, matthews_corrcoef, roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

sys.path.insert(0, str(Path(__file__).parent))
import train_ifng_v2 as t  # noqa: E402
from external_test_ifnepitope import read_fasta_peptides  # noqa: E402

EXT = Path("benchmarks/vaccine/data/external/ifnepitope")
OUT = Path("benchmarks/vaccine/results/ifng/svm_check.tsv")
PAPER = "Dhanda 2013 hybrid (motif+SVM) on main dataset: accuracy 82.10%, MCC 0.62"


def make_model(kernel):
    return make_pipeline(StandardScaler(), SVC(kernel=kernel, C=1.0, random_state=0))


def metrics(y, score):
    """score is the SVM decision value; the decision boundary is 0."""
    pred = (score > 0).astype(int)
    return roc_auc_score(y, score), accuracy_score(y, pred), matthews_corrcoef(y, pred)


def part_a(rows_out):
    pos = read_fasta_peptides(EXT / "positive.fasta")
    neg = read_fasta_peptides(EXT / "negative.fasta")
    both = pos & neg
    peps = sorted((pos - both) | (neg - both))
    y = np.array([1 if p in pos else 0 for p in peps])
    x = np.array([t.features(p) for p in peps])
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=1)
    for kernel in ("linear", "rbf"):
        probs = np.zeros(len(y))  # decision values
        for tr, te in skf.split(x, y):
            m = make_model(kernel).fit(x[tr], y[tr])
            probs[te] = m.decision_function(x[te])
        auc, acc, mcc = metrics(y, probs)
        rows_out.append(("A IFNepitope 5-fold CV", kernel, len(y), y.sum(), auc, acc, mcc))


def part_b(rows_out):
    rows = list({r["peptide"]: r for r in t.load()}.values())
    rng = random.Random(1)
    all_pmids = sorted({pm for r in rows for pm in r["pmids"]})
    rng.shuffle(all_pmids)
    test_pmids, count, target = set(), 0, 0.2 * len(rows)
    for pm in all_pmids:
        if count >= target:
            break
        test_pmids.add(pm)
        count = sum(1 for r in rows if r["pmids"] & test_pmids)
    is_test = [bool(r["pmids"] & test_pmids) for r in rows]
    test_kmers = {r["peptide"][i:i + 9] for r, f in zip(rows, is_test) if f
                  for i in range(len(r["peptide"]) - 8)}
    train = [r for r, f in zip(rows, is_test) if not f
             and not any(r["peptide"][i:i + 9] in test_kmers for i in range(len(r["peptide"]) - 8))]
    test = [r for r, f in zip(rows, is_test) if f]
    train = t.match_lengths(train, rng)
    test = t.match_lengths(test, rng)
    x_tr = np.array([t.features(r["peptide"]) for r in train])
    y_tr = np.array([r["label"] for r in train])
    x_te = np.array([t.features(r["peptide"]) for r in test])
    y_te = np.array([r["label"] for r in test])
    for kernel in ("linear", "rbf"):
        m = make_model(kernel).fit(x_tr, y_tr)
        auc, acc, mcc = metrics(y_te, m.decision_function(x_te))
        rows_out.append(("B v2 publication holdout", kernel, len(train) + len(test), int(y_te.sum()) + int(y_tr.sum()),
                         auc, acc, mcc))


def main():
    OUT.parent.mkdir(parents=True, exist_ok=True)
    out = []
    part_a(out)
    part_b(out)
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("part\tkernel\tpeptides\tpositive\ttest_auc\ttest_accuracy\ttest_mcc\n")
        for part, kernel, n, npos, auc, acc, mcc in out:
            f.write(f"{part}\t{kernel}\t{n}\t{npos}\t{auc:.4f}\t{acc:.4f}\t{mcc:.4f}\n")
    print(open(OUT, encoding="utf-8").read())
    print("Paper reference:", PAPER)


if __name__ == "__main__":
    main()
