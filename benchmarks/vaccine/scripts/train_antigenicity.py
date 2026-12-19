"""Train a proxy antigenicity model for BioKt (biokt.antigenicity.AntigenicityPredictor).

Labels (proxy, not validated antigen annotations):
  positive = M. tuberculosis H37Rv reviewed protein containing >= 1 IEDB linear peptide with a positive
             qualitative result (MHC ligand export; see extract_iedb_positive_peptides.py)
  negative = no such peptide
Caveat: IEDB positives concentrate on well-studied proteins, so the model partly learns "is studied".
The eight candidate proteins of the paper are excluded from training and testing and scored separately.

Features (must match biokt/antigenicity/AntigenicityPredictor.kt exactly):
  amino-acid composition (20), log10(length), Kyte-Doolittle autocorrelation at lags 1..5 (5).
  Autocorrelation at lag L: sum_i x_i * x_{i+L} / (n - L), where x_i is the hydropathy of residue i.

Model: standardized logistic regression, class_weight balanced, C = 1, 80/20 protein-level split (seed 42).

Inputs : benchmarks/vaccine/data/antigen/mtb_h37rv_proteome.fasta  (UniProt UP000001584, git-ignored)
         benchmarks/vaccine/data/iedb/derived/positive_linear_peptides.txt
Outputs: biokt/antigenicity/antigenicity-model.tsv
         benchmarks/vaccine/results/antigenicity_eval.tsv
         benchmarks/vaccine/results/antigenicity_candidates.tsv
         biokt/src/test/resources/antigenicity_parity.tsv (Kotlin parity fixture)

Usage (repository root):
    python benchmarks/vaccine/scripts/train_antigenicity.py
"""
import math
import os
import random
from collections import defaultdict

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler

PROTEOME = "benchmarks/vaccine/data/antigen/mtb_h37rv_proteome.fasta"
POSITIVES = "benchmarks/vaccine/data/iedb/derived/positive_linear_peptides.txt"
SCALES = "biokt/antigenicity/aa-kyte-doolittle.tsv"
MODEL = "biokt/antigenicity/antigenicity-model.tsv"
RESULTS = "benchmarks/vaccine/results"
PARITY = "biokt/src/test/resources/antigenicity_parity.tsv"
CANDIDATE_FASTA_DIR = "benchmarks/vaccine/data/uniprot"
CANDIDATES = ["EspA", "Mpt63", "LprA", "PPE18", "EsxA", "EsxB", "LppX", "EspC"]
AA = "ACDEFGHIKLMNPQRSTVWY"
LAGS = 5
KMER = 8


def read_fasta(path):
    out = {}
    name = None
    buf = []
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    out[name] = "".join(buf)
                name = line
                buf = []
            elif line:
                buf.append(line)
    if name is not None:
        out[name] = "".join(buf)
    return out


def read_scales():
    kd = {}
    with open(SCALES, encoding="utf-8") as f:
        for line in f:
            if line.startswith("#") or line.startswith("aa\t") or not line.strip():
                continue
            aa, val = line.rstrip("\r\n").split("\t")
            kd[aa] = float(val)
    assert set(kd) == set(AA), "scale file must cover the 20 standard residues"
    return kd


def features(seq, kd):
    n = len(seq)
    comp = [seq.count(a) / n for a in AA]
    x = [kd[c] for c in seq]
    acc = []
    for lag in range(1, LAGS + 1):
        if n - lag <= 0:
            acc.append(0.0)
        else:
            acc.append(sum(x[i] * x[i + lag] for i in range(n - lag)) / (n - lag))
    return comp + [math.log10(n)] + acc


def label_proteins(proteins, positives):
    index = defaultdict(list)
    for p in positives:
        if len(p) >= KMER:
            index[p[:KMER]].append(p)
    labels = {}
    for name, seq in proteins.items():
        hit = False
        for i in range(len(seq) - KMER + 1):
            for p in index.get(seq[i:i + KMER], ()):
                if seq.startswith(p, i):
                    hit = True
                    break
            if hit:
                break
        labels[name] = 1 if hit else 0
    return labels


def main():
    kd = read_scales()
    proteome = read_fasta(PROTEOME)
    with open(POSITIVES, encoding="utf-8") as f:
        positives = [l.strip() for l in f if l.strip()]
    print(f"proteome proteins: {len(proteome)}, positive peptides: {len(positives)}")

    # Identify the paper's candidates in the proteome by exact sequence, to hold them out.
    candidate_seqs = {}
    for c in CANDIDATES:
        candidate_seqs[c] = "".join(read_fasta(os.path.join(CANDIDATE_FASTA_DIR, c + ".fasta")).values())
    candidate_ids = set()
    for name, seq in proteome.items():
        for cseq in candidate_seqs.values():
            if seq == cseq:
                candidate_ids.add(name)
    print(f"candidate proteins held out: {len(candidate_ids)}")

    labels = label_proteins(proteome, positives)
    ids = [k for k in proteome if k not in candidate_ids and len(proteome[k]) >= 30]
    rng = random.Random(42)
    rng.shuffle(ids)
    cut = int(0.8 * len(ids))
    train_ids, test_ids = ids[:cut], ids[cut:]
    X_train = np.array([features(proteome[k], kd) for k in train_ids])
    y_train = np.array([labels[k] for k in train_ids])
    X_test = np.array([features(proteome[k], kd) for k in test_ids])
    y_test = np.array([labels[k] for k in test_ids])
    print(f"train {len(train_ids)} (positive {y_train.sum()}), test {len(test_ids)} (positive {y_test.sum()})")

    scaler = StandardScaler().fit(X_train)
    clf = LogisticRegression(C=1.0, class_weight="balanced", max_iter=5000)
    clf.fit(scaler.transform(X_train), y_train)
    p_test = clf.predict_proba(scaler.transform(X_test))[:, 1]
    auc = roc_auc_score(y_test, p_test)
    acc = float(((p_test >= 0.5) == y_test).mean())

    # Baseline: sequence length alone (the proxy label may correlate with protein length).
    length_auc = roc_auc_score(y_test, X_test[:, len(AA)])

    os.makedirs(os.path.dirname(MODEL), exist_ok=True)
    feature_names = [f"comp_{a}" for a in AA] + ["log10_length"] + [f"acc_kd_lag{l}" for l in range(1, LAGS + 1)]
    with open(MODEL, "w", encoding="utf-8", newline="\n") as f:
        f.write("# BioKt antigenicity logistic model (proxy labels; see train_antigenicity.py)\n")
        f.write("kind\tname\tvalue\n")
        for name, mu, sd in zip(feature_names, scaler.mean_, scaler.scale_):
            f.write(f"mean\t{name}\t{mu:.10g}\n")
            f.write(f"scale\t{name}\t{sd:.10g}\n")
        for name, w in zip(feature_names, clf.coef_[0]):
            f.write(f"coef\t{name}\t{w:.10g}\n")
        f.write(f"intercept\t\t{clf.intercept_[0]:.10g}\n")

    os.makedirs(RESULTS, exist_ok=True)
    with open(os.path.join(RESULTS, "antigenicity_eval.tsv"), "w", encoding="utf-8", newline="\n") as f:
        f.write("metric\tvalue\n")
        f.write(f"train_proteins\t{len(train_ids)}\n")
        f.write(f"train_positive\t{int(y_train.sum())}\n")
        f.write(f"test_proteins\t{len(test_ids)}\n")
        f.write(f"test_positive\t{int(y_test.sum())}\n")
        f.write(f"test_auc\t{auc:.4f}\n")
        f.write(f"test_accuracy_at_0.5\t{acc:.4f}\n")
        f.write(f"baseline_length_only_auc\t{length_auc:.4f}\n")

    # Score the paper's candidates (held out) and the reconstructed MTBV8 construct.
    cand_rows = ["protein\tlength\tprobability\tpredicted_antigen"]
    for c in CANDIDATES:
        seq = candidate_seqs[c]
        prob = clf.predict_proba(scaler.transform([features(seq, kd)]))[0, 1]
        cand_rows.append(f"{c}\t{len(seq)}\t{prob:.4f}\t{int(prob >= 0.5)}")
    construct_path = os.path.join(RESULTS, "MTBV8_construct.fasta")
    if os.path.exists(construct_path):
        with open(construct_path, encoding="utf-8") as cf:
            construct = "".join(l.strip() for l in cf if not l.startswith(">"))
        prob = clf.predict_proba(scaler.transform([features(construct, kd)]))[0, 1]
        cand_rows.append(f"MTBV8_construct\t{len(construct)}\t{prob:.4f}\t{int(prob >= 0.5)}")
    with open(os.path.join(RESULTS, "antigenicity_candidates.tsv"), "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(cand_rows) + "\n")

    # Parity fixture for the Kotlin test: 40 held-out proteins with their Python probabilities.
    os.makedirs(os.path.dirname(PARITY), exist_ok=True)
    with open(PARITY, "w", encoding="utf-8", newline="\n") as f:
        f.write("protein\tsequence\tpython_probability\n")
        for k in test_ids[:40]:
            prob = clf.predict_proba(scaler.transform([features(proteome[k], kd)]))[0, 1]
            f.write(f"{k}\t{proteome[k]}\t{prob:.10f}\n")

    print(f"test AUC {auc:.4f}, accuracy@0.5 {acc:.4f}, length-only baseline AUC {length_auc:.4f}")
    print("\n".join(cand_rows))


if __name__ == "__main__":
    main()
