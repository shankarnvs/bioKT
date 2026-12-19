"""External test of the v2 IFN-gamma model on the IFNepitope peptide sets (Dhanda et al., ~2013 IEDB snapshot).

Source: data/external/ifnepitope/{positive,negative}.fasta, from https://webs.iiitd.edu.in/raghava/ifnepitope/dataset.php
Training: v2 dataset peptides, minus any peptide that appears in the IFNepitope sets (no shared peptides).
Test: IFNepitope peptides of 8-30 residues. Peptides labelled both ways are dropped.
Scored twice: on the raw test set, and on a length-matched test set (larger class subsampled per length).

Output: results/ifng/v2/external_ifnepitope_eval.tsv

Usage (repository root):
    python benchmarks/vaccine/scripts/external_test_ifnepitope.py
"""
import random
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, matthews_corrcoef, roc_auc_score
from sklearn.preprocessing import StandardScaler

import sys
sys.path.insert(0, str(Path(__file__).parent))
import train_ifng_v2 as t  # noqa: E402

EXT = Path("benchmarks/vaccine/data/external/ifnepitope")
OUT = Path("benchmarks/vaccine/results/ifng/v2/external_ifnepitope_eval.tsv")


def read_fasta_peptides(path):
    seqs, cur = [], None
    for line in open(path, encoding="utf-8"):
        line = line.strip()
        if line.startswith(">"):
            cur = []
            seqs.append(cur)
        elif line and cur is not None:
            cur.append(line.upper())
    return {s for s in ("".join(x) for x in seqs) if 8 <= len(s) <= 30}


def main():
    OUT.parent.mkdir(parents=True, exist_ok=True)
    pos = read_fasta_peptides(EXT / "positive.fasta")
    neg = read_fasta_peptides(EXT / "negative.fasta")
    both = pos & neg
    ext = {p: 1 for p in pos - both}
    ext.update({p: 0 for p in neg - both})
    ext_peps = set(ext)

    rows = list({r["peptide"]: r for r in t.load()}.values())
    train = [r for r in rows if r["peptide"] not in ext_peps]
    shared = len(rows) - len(train)
    x_train = np.array([t.features(r["peptide"]) for r in train])
    y_train = np.array([r["label"] for r in train])
    sc = StandardScaler().fit(x_train)
    model = LogisticRegression(C=1.0, max_iter=5000, class_weight="balanced").fit(sc.transform(x_train), y_train)

    test_rows = [{"peptide": p, "label": l, "length": len(p)} for p, l in ext.items()]
    lengths_test = [r["length"] for r in test_rows]
    rng = random.Random(1)
    matched = t.match_lengths(test_rows, rng)

    def score(rs):
        x = np.array([t.features(r["peptide"]) for r in rs])
        y = np.array([r["label"] for r in rs])
        p = model.predict_proba(sc.transform(x))[:, 1]
        auc = roc_auc_score(y, p)
        acc = accuracy_score(y, (p >= 0.5).astype(int))
        mcc = matthews_corrcoef(y, (p >= 0.5).astype(int))
        return len(rs), int(y.sum()), auc, acc, mcc

    n_raw, p_raw, auc_raw, acc_raw, mcc_raw = score(test_rows)
    n_m, p_m, auc_m, acc_m, mcc_m = score(matched)

    # Length-only baseline on the same raw test set: how much length alone separates the external classes.
    ls = StandardScaler().fit(np.array([[r["length"]] for r in train]))
    base = LogisticRegression(class_weight="balanced", max_iter=5000).fit(
        ls.transform(np.array([[r["length"]] for r in train])), y_train)
    base_auc = roc_auc_score([r["label"] for r in test_rows],
                             base.predict_proba(ls.transform(np.array(lengths_test).reshape(-1, 1)))[:, 1])

    with open(OUT, "w", encoding="utf-8") as f:
        f.write("metric\tvalue\n")
        f.write(f"ifnepitope_peptides_8_30_both_labels_dropped\t{len(ext)}\n")
        f.write(f"ifnepitope_both_labels_dropped\t{len(both)}\n")
        f.write(f"v2_peptides_shared_with_ifnepitope_removed_from_training\t{shared}\n")
        f.write(f"train_peptides\t{len(train)}\n")
        f.write(f"raw_test_n\t{n_raw}\nraw_test_positive\t{p_raw}\n")
        f.write(f"raw_test_auc\t{auc_raw:.4f}\nraw_test_accuracy\t{acc_raw:.4f}\nraw_test_mcc\t{mcc_raw:.4f}\n")
        f.write(f"raw_length_only_auc\t{base_auc:.4f}\n")
        f.write(f"matched_test_n\t{n_m}\nmatched_test_positive\t{p_m}\n")
        f.write(f"matched_test_auc\t{auc_m:.4f}\nmatched_test_accuracy\t{acc_m:.4f}\nmatched_test_mcc\t{mcc_m:.4f}\n")
    print(open(OUT, encoding="utf-8").read())


if __name__ == "__main__":
    main()
