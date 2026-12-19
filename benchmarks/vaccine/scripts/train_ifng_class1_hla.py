"""HLA-aware representation for the class I IFN-gamma model.

Input : derived/ifng_dataset_v2_class1_peptides.tsv   (build_ifng_dataset_v2.py --mhc-class I)
        derived/ifng_dataset_v2_class1_assays.tsv     (same build; carries the restricting alleles)
        biokt/mhc/mhc1-pssm.tsv                      (MHC class I 9-mer log-odds PSSM, already in the repo)

Feature sets, all with the same peptide features as train_ifng_v2.py (amino-acid and dipeptide composition,
length):
    A  peptide only                                  (baseline)
    B  A + restricting allele group one-hot. The group is locus and 2-digit family (e.g. A*02, B*35). A
       peptide restricted by several alleles gets the mean of their one-hots. Groups unseen in training
       contribute nothing.
    C  A + PSSM binding score. For each restricting allele with a PSSM, the 9-mer log-odds score is
       computed; the peptide gets the best score over its alleles, plus an indicator that a score exists.
       Non-9-mers have no score (indicator 0).

Split and length matching are the same as train_ifng_v2.py (publication holdout, about 20% of peptides
in test, training 9-mers shared with test removed, length matching inside each split). The experiment is
repeated for several split seeds, because the test set has only a few hundred peptides.

Caveat: the PSSM was fitted on IEDB MHC binding data, not on IFN-gamma labels. Its training data may share
peptides with the test publications, so the C result can be optimistic. The PSSM is not refitted here.

Outputs (benchmarks/vaccine/results/ifng/class1_hla/):
    hla_eval.tsv   per-seed metrics and mean / sd across seeds

Usage (repository root):
    python benchmarks/vaccine/scripts/train_ifng_class1_hla.py
"""
import csv
import random
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, matthews_corrcoef, roc_auc_score
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(Path(__file__).parent))
import train_ifng_v2 as t  # noqa: E402  (features and length matching, shared with the v2 model)

DERIVED = Path("benchmarks/vaccine/data/iedb/derived")
PEPTIDES = DERIVED / "ifng_dataset_v2_class1_peptides.tsv"
ASSAYS = DERIVED / "ifng_dataset_v2_class1_assays.tsv"
PSSM = Path("biokt/mhc/mhc1-pssm.tsv")
OUT = Path("benchmarks/vaccine/results/ifng/class1_hla")
ALLELE = re.compile(r"^HLA-([ABC])\*(\d{2}):\d{2,3}")
SEEDS = [1, 2, 3, 4, 5]


def allele_group(allele):
    m = ALLELE.match(allele)
    return m.group(1) + "*" + m.group(2)  # e.g. HLA-A*02:01 -> A*02


def load_alleles():
    """peptide -> set of restricting class I alleles, from every assay of that peptide."""
    alleles = defaultdict(set)
    with open(ASSAYS, encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            for a in r["alleles"].split(";"):
                if ALLELE.match(a):
                    alleles[r["peptide"]].add(a)
    return alleles


def load_pssm():
    """allele -> {position: {aa: weight}} for 9-mers."""
    pssm = defaultdict(lambda: defaultdict(dict))
    with open(PSSM, encoding="utf-8") as f:
        for line in f:
            if line.startswith("#") or line.startswith("allele"):
                continue
            allele, pos, aa, w = line.rstrip("\n").split("\t")
            pssm[allele][int(pos)][aa] = float(w)
    return pssm


def pssm_score(pssm, allele, peptide):
    table = pssm.get(allele)
    if table is None or len(peptide) != 9:
        return None
    return sum(table[i + 1].get(peptide[i], 0.0) for i in range(9))


def group_onehot(alleles, groups):
    """Mean one-hot over a peptide's restricting allele groups. Unseen groups add nothing."""
    vec = np.zeros(len(groups))
    for a in alleles:
        g = allele_group(a)
        if g in groups:
            vec[groups[g]] += 1
    return vec / max(len(alleles), 1)


def build_features(peptides, alleles, pssm, groups):
    xa = np.array([t.features(p) for p in peptides])
    xb = np.array([group_onehot(alleles[p], groups) for p in peptides])
    scores, has = [], []
    for p in peptides:
        s = [pssm_score(pssm, a, p) for a in alleles[p]]
        s = [v for v in s if v is not None]
        scores.append(max(s) if s else 0.0)
        has.append(1.0 if s else 0.0)
    xc = np.column_stack([scores, has])
    return {"A": xa, "B": np.hstack([xa, xb]), "C": np.hstack([xa, xc])}


def split(rows, rng):
    """Same publication holdout and purge as train_ifng_v2.py."""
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
    test_all = [r for r, x in zip(rows, is_test) if x]
    train_candidates = [r for r, x in zip(rows, is_test) if not x]
    test_kmers = {r["peptide"][i:i + 9] for r in test_all for i in range(len(r["peptide"]) - 8)}
    train = [r for r in train_candidates
             if not any(r["peptide"][i:i + 9] in test_kmers for i in range(len(r["peptide"]) - 8))]
    return train, test_all, len(train_candidates) - len(train)


def run(seed, rows, alleles, pssm, groups):
    rng = random.Random(seed)
    train, test_all, purged = split(rows, rng)
    train = t.match_lengths(train, rng)
    test = t.match_lengths(test_all, rng)
    rng.shuffle(train)
    rng.shuffle(test)

    tr_pep = [r["peptide"] for r in train]
    te_pep = [r["peptide"] for r in test]
    y_train = np.array([r["label"] for r in train])
    y_test = np.array([r["label"] for r in test])
    x_tr = build_features(tr_pep, alleles, pssm, groups)
    x_te = build_features(te_pep, alleles, pssm, groups)

    out = {"seed": seed, "train": len(train), "test": len(test), "purged": purged,
           "test_pos": int(y_test.sum()),
           "test_with_pssm": sum(1 for p in te_pep
                                 if any(pssm_score(pssm, a, p) is not None for a in alleles[p]))}
    for name in ("A", "B", "C"):
        scaler = StandardScaler().fit(x_tr[name])
        model = LogisticRegression(C=1.0, max_iter=5000, class_weight="balanced")
        model.fit(scaler.transform(x_tr[name]), y_train)
        prob = model.predict_proba(scaler.transform(x_te[name]))[:, 1]
        pred = (prob >= 0.5).astype(int)
        out[name] = {"auc": roc_auc_score(y_test, prob), "acc": accuracy_score(y_test, pred),
                     "mcc": matthews_corrcoef(y_test, pred)}

    len_tr, len_te = x_tr["A"][:, -1:], x_te["A"][:, -1:]
    sc = StandardScaler().fit(len_tr)
    base = LogisticRegression(class_weight="balanced", max_iter=5000).fit(sc.transform(len_tr), y_train)
    out["length_auc"] = roc_auc_score(y_test, base.predict_proba(sc.transform(len_te))[:, 1])
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    with open(PEPTIDES, encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rows.append({"peptide": r["peptide"], "label": int(r["label"]), "length": int(r["length"]),
                         "pmids": set(r["publications"].split(";"))})
    rows = list({r["peptide"]: r for r in rows}.values())

    alleles = load_alleles()
    pssm = load_pssm()
    all_alleles = sorted({a for s in alleles.values() for a in s})
    groups = {}
    for a in all_alleles:
        groups.setdefault(allele_group(a), len(groups))

    runs = [run(seed, rows, alleles, pssm, groups) for seed in SEEDS]

    lines = ["seed\ttrain\ttest\ttest_positive\tpurged_9mer_overlap\ttest_with_pssm_score\t"
             "length_only_auc\tauc_A_peptide\tauc_B_allele_group\tauc_C_pssm\tmcc_A\tmcc_B\tmcc_C"]
    for r in runs:
        lines.append("\t".join(
            [str(r["seed"]), str(r["train"]), str(r["test"]), str(r["test_pos"]), str(r["purged"]),
             str(r["test_with_pssm"]), f"{r['length_auc']:.4f}"]
            + [f"{r[k]['auc']:.4f}" for k in "ABC"]
            + [f"{r[k]['mcc']:.4f}" for k in "ABC"]))
    lines.append("")
    lines.append("summary\tmean\tsd_across_seeds")
    for k, label in (("A", "peptide_only"), ("B", "allele_group"), ("C", "pssm_score")):
        aucs = np.array([r[k]["auc"] for r in runs])
        lines.append(f"auc_{label}\t{aucs.mean():.4f}\t{aucs.std(ddof=1):.4f}")
    lines.append(f"distinct_alleles\t{len(all_alleles)}")
    lines.append(f"allele_groups\t{len(groups)}")
    text = "\n".join(lines) + "\n"
    (OUT / "hla_eval.tsv").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
