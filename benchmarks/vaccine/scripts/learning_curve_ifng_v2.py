"""Learning curve for the v2 IFN-gamma model: does more training data raise test AUC?

Uses the same publication holdout and per-split length matching as train_ifng_v2.py.
Training subsets are drawn at fractions of the training peptides (5 seeds each); the test set is fixed.

Output: results/ifng/v2/learning_curve.tsv

Usage (repository root):
    python benchmarks/vaccine/scripts/learning_curve_ifng_v2.py
"""
import random
import sys
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(Path(__file__).parent))
import train_ifng_v2 as t  # noqa: E402

OUT = Path("benchmarks/vaccine/results/ifng/v2/learning_curve.tsv")


def main():
    rows = list({r["peptide"]: r for r in t.load()}.values())
    rng = random.Random(1)
    all_pmids = sorted({pm for r in rows for pm in r["pmids"]})
    rng.shuffle(all_pmids)
    test_pmids, test_count, target = set(), 0, 0.2 * len(rows)
    for pm in all_pmids:
        if test_count >= target:
            break
        test_pmids.add(pm)
        test_count = sum(1 for r in rows if r["pmids"] & test_pmids)
    is_test = [bool(r["pmids"] & test_pmids) for r in rows]
    test_kmers = {r["peptide"][i:i + 9] for r, t_ in zip(rows, is_test) if t_
                  for i in range(len(r["peptide"]) - 8)}
    train_pool = [r for r, t_ in zip(rows, is_test) if not t_
                  and not any(r["peptide"][i:i + 9] in test_kmers for i in range(len(r["peptide"]) - 8))]
    test = t.match_lengths([r for r, t_ in zip(rows, is_test) if t_], rng)

    x_test = np.array([t.features(r["peptide"]) for r in test])
    y_test = np.array([r["label"] for r in test])

    with open(OUT, "w", encoding="utf-8") as f:
        f.write("train_fraction\ttrain_peptides_mean\tseed\ttest_auc\n")
        for frac in (0.25, 0.5, 0.75, 1.0):
            for seed in range(5):
                sub_rng = random.Random(100 + seed)
                pool = train_pool[:]
                sub_rng.shuffle(pool)
                sub = t.match_lengths(pool[: int(frac * len(pool))], sub_rng)
                x = np.array([t.features(r["peptide"]) for r in sub])
                y = np.array([r["label"] for r in sub])
                sc = StandardScaler().fit(x)
                m = LogisticRegression(C=1.0, max_iter=5000, class_weight="balanced").fit(sc.transform(x), y)
                auc = roc_auc_score(y_test, m.predict_proba(sc.transform(x_test))[:, 1])
                f.write(f"{frac}\t{len(sub)}\t{seed}\t{auc:.4f}\n")
    print(open(OUT, encoding="utf-8").read())


if __name__ == "__main__":
    main()
