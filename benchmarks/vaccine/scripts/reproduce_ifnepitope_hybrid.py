"""Reproduce the IFNepitope hybrid model (motif + SVM; Dhanda, Vir & Raghava 2013) on the IFNepitope main set.

Two variants, same 5-fold CV split (StratifiedKFold, seed 1) and same SVM (RBF, dipeptide composition + length):
  A  leak-free:  motifs are mined from the training folds only.
  B  paper-style: motifs are mined from the full dataset before CV (the paper adds motif results directly
                  into the CV, so test-fold peptides can contribute to the motifs they are scored by).

Motif search is a MERCI-style approximation, not MERCI itself:
  - three residue-class schemes, as in the paper: None (exact residues), Koolman-Rohm, Betts-Russell.
    The class definitions below are approximations of those schemes, not the exact published tables.
  - degenerate motifs of length 4 and 5 (contiguous), with at most one position generalised to a class.
  - a motif is exclusive to a class if it occurs in at least MIN_SUPPORT peptides of that class and in none
    of the other class. The top TOP_MOTIFS per scheme and class are kept (the paper used 100 per scheme).
Prediction: a peptide matched by a positive-class motif is positive, one matched by a negative-class motif
is negative (the higher-support motif wins on conflict); otherwise the SVM decides.

Output: results/ifng/hybrid_reproduction.tsv
Usage (repository root):
    python benchmarks/vaccine/scripts/reproduce_ifnepitope_hybrid.py
"""
import collections
import sys
from pathlib import Path

import numpy as np
from sklearn.metrics import accuracy_score, matthews_corrcoef
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

sys.path.insert(0, str(Path(__file__).parent))
import train_ifng_v2 as t  # noqa: E402
from external_test_ifnepitope import read_fasta_peptides  # noqa: E402

EXT = Path("benchmarks/vaccine/data/external/ifnepitope")
OUT = Path("benchmarks/vaccine/results/ifng/hybrid_reproduction.tsv")
MIN_SUPPORT = 5
TOP_MOTIFS = 100
LENGTHS = (4, 5)
AA = "ACDEFGHIKLMNPQRSTVWY"

SCHEMES = {
    "none": {},
    "koolman_rohm": {
        "aliphatic": "AVLIM", "aromatic": "FWY", "positive": "KRH", "negative": "DE",
        "amide": "NQ", "hydroxyl": "ST", "special": "CPG",
    },
    "betts_russell": {
        "polar": "DEKRHNQSTY", "hydrophobic": "AVLIMFWC", "small": "GASTCP",
    },
}


def residue_states(scheme):
    """For each residue: the list of states it can appear as (itself, plus each class containing it)."""
    classes = SCHEMES[scheme]
    states = {}
    for a in AA:
        s = [a]
        for name, members in classes.items():
            if a in members:
                s.append(name)
        states[a] = s
    return states


def window_keys(peptide, scheme, states):
    """Keys for all windows: exact residues, and windows with one position generalised to a class."""
    keys = set()
    n = len(peptide)
    for L in LENGTHS:
        for i in range(n - L + 1):
            w = peptide[i:i + L]
            keys.add((scheme, tuple(w)))
            for j in range(L):
                for s in states[w[j]][1:]:
                    k = list(w)
                    k[j] = s
                    keys.add((scheme, tuple(k)))
    return keys


def mine(peptides, labels, keysets):
    """Exclusive motifs per class: {key: (class, support)} for the top motifs of each scheme and class."""
    counts = {1: collections.Counter(), 0: collections.Counter()}
    for idx in peptides:
        for k in keysets[idx]:
            counts[labels[idx]][k] += 1
    motifs = {}
    for scheme in SCHEMES:
        for cls in (0, 1):
            other = 1 - cls
            cand = [(c, k) for k, c in counts[cls].items()
                    if k[0] == scheme and c >= MIN_SUPPORT and counts[other].get(k, 0) == 0]
            cand.sort(reverse=True)
            for c, k in cand[:TOP_MOTIFS]:
                motifs[k] = (cls, c)
    return motifs


def motif_predict(keys, motifs):
    """Return 1 or 0 from matched motifs, or None if no motif matches (or matches both classes equally)."""
    hits = [motifs[k] for k in keys if k in motifs]
    if not hits:
        return None
    best = max(hits, key=lambda h: h[1])
    return best[0]


def features(p):
    return t.features(p)


def metrics(y, pred):
    tp = int(((y == 1) & (pred == 1)).sum())
    tn = int(((y == 0) & (pred == 0)).sum())
    fp = int(((y == 0) & (pred == 1)).sum())
    fn = int(((y == 1) & (pred == 0)).sum())
    return {
        "accuracy": accuracy_score(y, pred),
        "mcc": matthews_corrcoef(y, pred),
        "sensitivity": tp / max(tp + fn, 1),
        "specificity": tn / max(tn + fp, 1),
    }


def main():
    OUT.parent.mkdir(parents=True, exist_ok=True)
    pos = read_fasta_peptides(EXT / "positive.fasta")
    neg = read_fasta_peptides(EXT / "negative.fasta")
    both = pos & neg
    peps = sorted((pos - both) | (neg - both))
    labels = np.array([1 if p in pos else 0 for p in peps])
    print(f"IFNepitope main set: {len(peps)} peptides, {labels.sum()} positive", flush=True)

    keysets = []
    for p in peps:
        keysets.append(set().union(*[window_keys(p, s, residue_states(s)) for s in SCHEMES]))

    x = np.array([features(p) for p in peps])
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=1)
    folds = list(skf.split(x, labels))

    # SVM on each training fold (motif-independent), decision values on the test fold.
    svm_scores = np.zeros(len(peps))
    for tr, te in folds:
        m = make_pipeline(StandardScaler(), SVC(kernel="rbf", C=1.0, random_state=0))
        m.fit(x[tr], labels[tr])
        svm_scores[te] = m.decision_function(x[te])
    print("SVM folds done", flush=True)

    results = {}
    for variant in ("svm_only", "A_leak_free", "B_paper_style"):
        pred = np.zeros(len(peps), dtype=int)
        covered = 0
        if variant == "B_paper_style":
            global_motifs = mine(range(len(peps)), labels, keysets)
        for tr, te in folds:
            if variant == "A_leak_free":
                motifs = mine(tr, labels, keysets)
            for i in te:
                if variant == "svm_only":
                    pred[i] = int(svm_scores[i] > 0)
                    continue
                m_motifs = motifs if variant == "A_leak_free" else global_motifs
                mp = motif_predict(keysets[i], m_motifs)
                if mp is None:
                    pred[i] = int(svm_scores[i] > 0)
                else:
                    pred[i] = mp
                    covered += 1
        results[variant] = (metrics(labels, pred), covered)
        print(variant, results[variant], flush=True)

    with open(OUT, "w", encoding="utf-8") as f:
        f.write("variant\tpeptides\tmotif_covered\taccuracy\tmcc\tsensitivity\tspecificity\n")
        for variant, (m, covered) in results.items():
            f.write(f"{variant}\t{len(peps)}\t{covered}\t{m['accuracy']:.4f}\t{m['mcc']:.4f}\t"
                    f"{m['sensitivity']:.4f}\t{m['specificity']:.4f}\n")
        f.write("paper_hybrid_dipeptide_length_motif\t-\t-\t0.8210\t0.6200\t-\t-\n")
    print(open(OUT, encoding="utf-8").read())


if __name__ == "__main__":
    main()
