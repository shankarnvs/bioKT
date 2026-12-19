"""Train and evaluate the v2 IFN-gamma model on the length-matched dataset.

Input: derived/ifng_dataset_v2_peptides.tsv (from build_ifng_dataset_v2.py). Length matching is applied inside the train and test splits.
Labels: resolved binary label (classification) and response_strength in [0, 1] (regression on positives).
Features: amino-acid composition (20), dipeptide composition (400), length (1). Same layout as v1, so the
exported weights keep the format the Kotlin predictor reads.

Split: publication holdout inside IEDB. Whole publications are assigned to test until about 20% of peptides
are in test. Training peptides that share a 9-mer with a test peptide are removed. No second IEDB export or
external publication was available, so this is not an external test.

Outputs (benchmarks/vaccine/results/ifng/v2/):
    ifng_weights.txt   standardized logistic weights on raw features (for the Kotlin predictor)
    ifng_eval.tsv      test metrics, length-only baseline, strength regression
    ifng_parity.tsv    predictions for 20 test peptides

Usage (repository root):
    python benchmarks/vaccine/scripts/train_ifng_v2.py
"""
import csv
import random
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.metrics import accuracy_score, matthews_corrcoef, roc_auc_score
from sklearn.preprocessing import StandardScaler

DATA = Path("benchmarks/vaccine/data/iedb/derived/ifng_dataset_v2_peptides.tsv")
OUT = Path("benchmarks/vaccine/results/ifng/v2")
AA = "ACDEFGHIKLMNPQRSTVWY"
DIPEPTIDES = [a + b for a in AA for b in AA]
DI_INDEX = {d: i for i, d in enumerate(DIPEPTIDES)}


def load():
    rows = []
    with open(DATA, encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rows.append({"peptide": r["peptide"], "label": int(r["label"]), "length": int(r["length"]),
                         "strength": float(r["response_strength"]),
                         "pmids": set(r["publications"].split(";"))})
    return rows


def match_lengths(rows, rng):
    """Within one split: subsample the larger class per length so both classes share a length profile."""
    by_len = {}
    for r in rows:
        by_len.setdefault(r["length"], {0: [], 1: []})[r["label"]].append(r)
    out = []
    for length in sorted(by_len):
        pos, neg = by_len[length][1], by_len[length][0]
        n = min(len(pos), len(neg))
        rng.shuffle(pos)
        rng.shuffle(neg)
        out.extend(pos[:n])
        out.extend(neg[:n])
    return out


def features(peptide):
    n = len(peptide)
    aa = np.array([peptide.count(a) / n for a in AA])
    di = np.zeros(len(DIPEPTIDES))
    for i in range(n - 1):
        di[DI_INDEX[peptide[i:i + 2]]] += 1
    di = di / max(n - 1, 1)
    return np.concatenate([aa, di, [n / 25.0]])


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = load()
    rows = list({r["peptide"]: r for r in rows}.values())  # one row per peptide

    # Publication holdout. Whole publications go to test until about 20% of peptides are in test.
    # A peptide from any test publication is a test peptide. Training peptides that share a 9-mer with a
    # test peptide are then removed, so no test peptide has a 9-mer seen in training.
    rng = random.Random(1)
    all_pmids = sorted({pm for r in rows for pm in r["pmids"]})
    rng.shuffle(all_pmids)
    test_pmids, test_count = set(), 0
    target = 0.2 * len(rows)
    for pm in all_pmids:
        if test_count >= target:
            break
        test_pmids.add(pm)
        test_count = sum(1 for r in rows if r["pmids"] & test_pmids)
    is_test = [bool(r["pmids"] & test_pmids) for r in rows]
    test_all = [r for r, t in zip(rows, is_test) if t]
    train_candidates = [r for r, t in zip(rows, is_test) if not t]
    test_kmers = {r["peptide"][i:i + 9] for r in test_all for i in range(len(r["peptide"]) - 8)}
    train = [r for r in train_candidates
             if not any(r["peptide"][i:i + 9] in test_kmers for i in range(len(r["peptide"]) - 8))]
    purged = len(train_candidates) - len(train)
    # Length matching is done inside each split. Matching the whole set does not balance the test split.
    train_unmatched = len(train)
    test_unmatched = len(test_all)
    train = match_lengths(train, rng)
    test = match_lengths(test_all, rng)
    rng.shuffle(train)
    rng.shuffle(test)
    train_kmers = {r["peptide"][i:i + 9] for r in train for i in range(len(r["peptide"]) - 8)}
    leaked = sum(1 for r in test if any(r["peptide"][i:i + 9] in train_kmers
                                        for i in range(len(r["peptide"]) - 8)))

    x_train = np.array([features(r["peptide"]) for r in train])
    y_train = np.array([r["label"] for r in train])
    x_test = np.array([features(r["peptide"]) for r in test])
    y_test = np.array([r["label"] for r in test])

    scaler = StandardScaler().fit(x_train)
    model = LogisticRegression(C=1.0, max_iter=5000, class_weight="balanced")
    model.fit(scaler.transform(x_train), y_train)
    prob = model.predict_proba(scaler.transform(x_test))[:, 1]
    pred = (prob >= 0.5).astype(int)
    auc = roc_auc_score(y_test, prob)
    acc = accuracy_score(y_test, pred)
    mcc = matthews_corrcoef(y_test, pred)
    majority = max(np.mean(y_test), 1 - np.mean(y_test))

    # Length-only baseline. After length matching this should sit near 0.5.
    len_train = x_train[:, -1:]
    len_test = x_test[:, -1:]
    base_scaler = StandardScaler().fit(len_train)
    base = LogisticRegression(class_weight="balanced", max_iter=5000).fit(base_scaler.transform(len_train), y_train)
    base_auc = roc_auc_score(y_test, base.predict_proba(base_scaler.transform(len_test))[:, 1])

    # Response strength: regress strength on features using positive peptides only.
    pos_train = y_train == 1
    s_train = np.array([r["strength"] for r in train])[pos_train]
    s_scaler = StandardScaler().fit(x_train[pos_train])
    ridge = Ridge(alpha=10.0).fit(s_scaler.transform(x_train[pos_train]), s_train)
    pos_test = y_test == 1
    s_test = np.array([r["strength"] for r in test])[pos_test]
    rho, _ = spearmanr(ridge.predict(s_scaler.transform(x_test[pos_test])), s_test)

    w = model.coef_[0] / scaler.scale_
    b = model.intercept_[0] - np.sum(model.coef_[0] * scaler.mean_ / scaler.scale_)
    with open(OUT / "ifng_weights.txt", "w", encoding="utf-8") as f:
        f.write(f"{len(w)}\n")
        f.write("\n".join(f"{v:.10g}" for v in w) + "\n")
        f.write(f"{b:.10g}\n")

    with open(OUT / "ifng_eval.tsv", "w", encoding="utf-8") as f:
        f.write("metric\tvalue\n")
        f.write(f"peptides\t{len(rows)}\n")
        f.write(f"positive\t{int(y_train.sum() + y_test.sum())}\n")
        f.write(f"negative\t{int(len(y_train) + len(y_test) - y_train.sum() - y_test.sum())}\n")
        f.write(f"test_publications\t{len(test_pmids)}\n")
        f.write(f"train_candidates_before_purge\t{len(train_candidates)}\n")
        f.write(f"train_purged_for_9mer_overlap_with_test\t{purged}\n")
        f.write(f"train_before_length_matching\t{train_unmatched}\ntest_before_length_matching\t{test_unmatched}\n")
        f.write(f"train_peptides\t{len(train)}\ntest_peptides\t{len(test)}\n")
        f.write(f"test_peptides_sharing_9mer_with_train\t{leaked}\n")
        f.write(f"test_auc\t{auc:.4f}\n")
        f.write(f"test_accuracy\t{acc:.4f}\n")
        f.write(f"test_mcc\t{mcc:.4f}\n")
        f.write(f"majority_accuracy\t{majority:.4f}\n")
        f.write(f"baseline_length_auc\t{base_auc:.4f}\n")
        f.write(f"test_positive_strength_spearman\t{rho:.4f}\n")
        f.write(f"test_positive_count\t{int(pos_test.sum())}\n")

    with open(OUT / "ifng_parity.tsv", "w", encoding="utf-8") as f:
        f.write("peptide\tprobability\n")
        for r, q in zip(test[:20], prob[:20]):
            f.write(f"{r['peptide']}\t{q:.8g}\n")

    print(open(OUT / "ifng_eval.tsv", encoding="utf-8").read())


if __name__ == "__main__":
    main()
