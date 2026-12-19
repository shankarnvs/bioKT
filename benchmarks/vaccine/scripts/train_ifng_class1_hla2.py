"""Full allele one-hot, HLA pseudo-sequence and interaction models for the class I IFN-gamma model.

Builds on train_ifng_class1_hla.py (same data, publication holdout, length matching and five split seeds).

HLA protein sequences: IPD-IMGT/HLA hla_prot.fasta (ANHIG/IMGTHLA, release "Latest"). Passed with --hla-fasta.
Alleles are matched at the 4-digit level (HLA-A*02:01 matches A*02:01:01:01).

Alignment: each allele is aligned to HLA-A*02:01 by semi-global alignment (end gaps free, linear gap
penalty). Columns are reference positions 25-205 (the alpha-1 and alpha-2 groove, after the signal peptide).
Pseudo-sequence: residues at the columns that vary across the dataset's alleles. Chosen from allele
sequences only, not from labels, so it does not use test information.

Feature sets (peptide features are those of train_ifng_v2.py):
    A      peptide only
    B1     A + full allele one-hot (one dimension per allele, unseen alleles zero)
    B2     A + pseudo-sequence one-hot (21 symbols per variable column)
    I-LR   A + interaction terms: peptide amino-acid composition (20) x first K principal components of the
           pseudo-sequence, with the principal components also as main effects. Logistic regression.
    I-GB   A + first K principal components of the pseudo-sequence, gradient-boosted trees (interactions
           are learned by the trees).

A peptide restricted by several alleles gets the mean of their allele vectors.

Outputs (benchmarks/vaccine/results/ifng/class1_hla2/):
    hla2_eval.tsv   per-seed AUC, MCC and accuracy; mean and SD across seeds; paired differences to A
    hla2_alignment_summary.tsv   pseudo-sequence construction counts
    derived/hla_class1_pseudoseq.tsv  pseudo-sequence per allele (git-ignored)

Usage (repository root):
    python benchmarks/vaccine/scripts/train_ifng_class1_hla2.py --hla-fasta <path to hla_prot.fasta>
"""
import argparse
import csv
import random
import re
import sys
from pathlib import Path

import numpy as np
from sklearn.decomposition import PCA
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, matthews_corrcoef, roc_auc_score
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(Path(__file__).parent))
import train_ifng_v2 as t  # noqa: E402
import train_ifng_class1_hla as h  # noqa: E402  (data loading, publication split, allele parsing)

OUT = Path("benchmarks/vaccine/results/ifng/class1_hla2")
DERIVED = Path("benchmarks/vaccine/data/iedb/derived")
PSEUDO_OUT = DERIVED / "hla_class1_pseudoseq.tsv"
REF = "HLA-A*02:01"
GROOVE = range(25, 206)  # 1-based reference positions, alpha-1 and alpha-2 domains
SYMBOLS = "ACDEFGHIKLMNPQRSTVWY-"
MATCH, MISMATCH, GAP = 2, -1, -2
K_PCS = 8
SEEDS = [1, 2, 3, 4, 5]
AA = t.AA


def read_ipd(path):
    """4-digit HLA class I allele -> full protein sequence (first IPD entry for that 4-digit allele)."""
    seqs, name, buf = {}, None, []

    def flush():
        if name:
            m = re.match(r"([ABC])\*(\d{2}):(\d{2})", name)
            if m:
                seqs.setdefault(f"HLA-{m.group(1)}*{m.group(2)}:{m.group(3)}", "".join(buf))

    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                flush()
                name = line.split()[1]
                buf = []
            else:
                buf.append(line)
    flush()
    return seqs


def align_to_reference(ref, seq):
    """Semi-global alignment. Returns a list: for each reference position (0-based) the residue or '-'."""
    n, m = len(ref), len(seq)
    score = np.zeros((n + 1, m + 1))
    trace = np.zeros((n + 1, m + 1), dtype=np.int8)  # 0 diagonal, 1 up (ref gap), 2 left (seq gap)
    for i in range(1, n + 1):
        trace[i, 0] = 1
    for j in range(1, m + 1):
        trace[0, j] = 2
    for i in range(1, n + 1):
        ri = ref[i - 1]
        for j in range(1, m + 1):
            diag = score[i - 1, j - 1] + (MATCH if ri == seq[j - 1] else MISMATCH)
            up = score[i - 1, j] + GAP
            left = score[i, j - 1] + GAP
            best = max(diag, up, left)
            score[i, j] = best
            trace[i, j] = 0 if best == diag else (1 if best == up else 2)
    # Free end gaps: start from the best cell on the last row or column.
    i, j = n, m
    best_val = score[n, m]
    for jj in range(m + 1):
        if score[n, jj] > best_val:
            best_val, i, j = score[n, jj], n, jj
    for ii in range(n + 1):
        if score[ii, m] > best_val:
            best_val, i, j = score[ii, m], ii, m
    mapping = ["-"] * n
    while i > 0 and j > 0:
        move = trace[i, j]
        if move == 0:
            mapping[i - 1] = seq[j - 1]
            i, j = i - 1, j - 1
        elif move == 1:
            i -= 1
        else:
            j -= 1
    return mapping


def pseudo_sequences(alleles_with_seq, seqs):
    ref_seq = seqs[REF]
    aligned = {a: align_to_reference(ref_seq, seqs[a]) for a in alleles_with_seq}
    columns = [p for p in GROOVE]
    variable = []
    for p in columns:
        residues = {aligned[a][p - 1] for a in alleles_with_seq}
        if len(residues) >= 2:
            variable.append(p)
    pseudo = {}
    for a in alleles_with_seq:
        pseudo[a] = "".join(aligned[a][p - 1] for p in variable)
    return variable, pseudo


def onehot_pseudo(pseudo_str):
    vec = np.zeros(len(pseudo_str) * len(SYMBOLS))
    for k, c in enumerate(pseudo_str):
        vec[k * len(SYMBOLS) + SYMBOLS.index(c if c in SYMBOLS else "-")] = 1.0
    return vec


def mean_over_alleles(alleles, table, dim):
    """Mean of the per-allele vectors of a peptide. Alleles without a vector contribute nothing."""
    vecs = [table[a] for a in alleles if a in table]
    if not vecs:
        return np.zeros(dim)
    return np.mean(vecs, axis=0)


def split_peptides(rows, seed):
    rng = random.Random(seed)
    train, test_all, purged = h.split(rows, rng)
    train = t.match_lengths(train, rng)
    test = t.match_lengths(test_all, rng)
    rng.shuffle(train)
    rng.shuffle(test)
    return train, test, purged


def evaluate(scores, y):
    pred = (scores >= 0.5).astype(int)
    return roc_auc_score(y, scores), accuracy_score(y, pred), matthews_corrcoef(y, pred)


def fit_logistic(xtr, ytr, xte):
    sc = StandardScaler().fit(xtr)
    m = LogisticRegression(C=1.0, max_iter=5000, class_weight="balanced").fit(sc.transform(xtr), ytr)
    return m.predict_proba(sc.transform(xte))[:, 1]


def run_seed(seed, rows, alleles, onehot_full, onehot_pseudo_tab, pc_tab, pseudo_dim, full_dim, pc_dim):
    train, test, purged = split_peptides(rows, seed)
    tr = [r["peptide"] for r in train]
    te = [r["peptide"] for r in test]
    ytr = np.array([r["label"] for r in train])
    yte = np.array([r["label"] for r in test])

    xa_tr = np.array([t.features(p) for p in tr])
    xa_te = np.array([t.features(p) for p in te])
    full_tr = np.array([mean_over_alleles(alleles[p], onehot_full, full_dim) for p in tr])
    full_te = np.array([mean_over_alleles(alleles[p], onehot_full, full_dim) for p in te])
    pse_tr = np.array([mean_over_alleles(alleles[p], onehot_pseudo_tab, pseudo_dim) for p in tr])
    pse_te = np.array([mean_over_alleles(alleles[p], onehot_pseudo_tab, pseudo_dim) for p in te])
    pc_tr = np.array([mean_over_alleles(alleles[p], pc_tab, pc_dim) for p in tr])
    pc_te = np.array([mean_over_alleles(alleles[p], pc_tab, pc_dim) for p in te])

    comp_tr, comp_te = xa_tr[:, :20], xa_te[:, :20]
    inter_tr = np.einsum("ni,nk->nik", comp_tr, pc_tr).reshape(len(tr), -1)
    inter_te = np.einsum("ni,nk->nik", comp_te, pc_te).reshape(len(te), -1)

    sets = {
        "A": (np.hstack([xa_tr]), np.hstack([xa_te])),
        "B1": (np.hstack([xa_tr, full_tr]), np.hstack([xa_te, full_te])),
        "B2": (np.hstack([xa_tr, pse_tr]), np.hstack([xa_te, pse_te])),
    }
    results = {}
    for name, (x1, x2) in sets.items():
        results[name] = evaluate(fit_logistic(x1, ytr, x2), yte)
    results["I-LR"] = evaluate(
        fit_logistic(np.hstack([xa_tr, pc_tr, inter_tr]), ytr, np.hstack([xa_te, pc_te, inter_te])),
        yte)
    gb = HistGradientBoostingClassifier(max_iter=200, learning_rate=0.05, max_leaf_nodes=15,
                                        random_state=0)
    gb.fit(np.hstack([xa_tr, pc_tr]), ytr)
    results["I-GB"] = evaluate(gb.predict_proba(np.hstack([xa_te, pc_te]))[:, 1], yte)
    return {"seed": seed, "train": len(tr), "test": len(te), "test_pos": int(yte.sum()),
            "purged": purged, "results": results}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--hla-fasta", required=True)
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    DERIVED.mkdir(parents=True, exist_ok=True)

    rows = []
    with open(h.PEPTIDES, encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rows.append({"peptide": r["peptide"], "label": int(r["label"]), "length": int(r["length"]),
                         "pmids": set(r["publications"].split(";"))})
    rows = list({r["peptide"]: r for r in rows}.values())

    alleles = h.load_alleles()
    all_alleles = sorted({a for s in alleles.values() for a in s})
    ipd = read_ipd(args.hla_fasta)
    with_seq = [a for a in all_alleles if a in ipd]
    missing = [a for a in all_alleles if a not in ipd]

    variable, pseudo = pseudo_sequences(with_seq + [REF] if REF not in with_seq else with_seq, ipd)
    with open(PSEUDO_OUT, "w", encoding="utf-8", newline="") as f:
        f.write("allele\tpseudoseq\n")
        for a in sorted(pseudo):
            f.write(f"{a}\t{pseudo[a]}\n")

    full_index = {a: i for i, a in enumerate(all_alleles)}
    onehot_full = {}
    for a in all_alleles:
        v = np.zeros(len(all_alleles))
        v[full_index[a]] = 1.0
        onehot_full[a] = v
    onehot_pseudo_tab = {a: onehot_pseudo(pseudo[a]) for a in pseudo}
    pseudo_dim = len(variable) * len(SYMBOLS)

    # Principal components of the pseudo-sequence one-hot, fitted on all alleles that have a sequence.
    # This uses allele sequences only, so it does not use test labels.
    keys = sorted(onehot_pseudo_tab)
    k = min(K_PCS, len(keys) - 1)
    pca = PCA(n_components=k, random_state=0).fit(np.array([onehot_pseudo_tab[a] for a in keys]))
    pc_tab = {a: pca.transform(onehot_pseudo_tab[a][None, :])[0] for a in keys}
    full_dim = len(all_alleles)

    runs = [run_seed(s, rows, alleles, onehot_full, onehot_pseudo_tab, pc_tab, pseudo_dim, full_dim, k)
            for s in SEEDS]

    names = ["A", "B1", "B2", "I-LR", "I-GB"]
    lines = ["seed\ttrain\ttest\ttest_positive\tpurged_9mer_overlap\t" +
             "\t".join(f"auc_{n}" for n in names) + "\t" + "\t".join(f"mcc_{n}" for n in names)]
    for r in runs:
        lines.append("\t".join(
            [str(r["seed"]), str(r["train"]), str(r["test"]), str(r["test_pos"]), str(r["purged"])]
            + [f"{r['results'][n][0]:.4f}" for n in names]
            + [f"{r['results'][n][2]:.4f}" for n in names]))
    lines.append("")
    lines.append("set\tmean_auc\tsd_auc\tmean_mcc\tmean_diff_auc_vs_A\tsd_diff_auc_vs_A\tseeds_better_than_A")
    base = np.array([r["results"]["A"][0] for r in runs])
    for n in names:
        auc = np.array([r["results"][n][0] for r in runs])
        mcc = np.array([r["results"][n][2] for r in runs])
        diff = auc - base
        lines.append(f"{n}\t{auc.mean():.4f}\t{auc.std(ddof=1):.4f}\t{mcc.mean():.4f}\t"
                     f"{diff.mean():+.4f}\t{diff.std(ddof=1):.4f}\t{int((diff > 0).sum())}/{len(SEEDS)}")
    text = "\n".join(lines) + "\n"
    (OUT / "hla2_eval.tsv").write_text(text, encoding="utf-8")

    summary = [
        f"alleles_in_dataset\t{len(all_alleles)}",
        f"alleles_with_sequence\t{len(with_seq)}",
        f"alleles_without_sequence\t{len(missing)}\t{' '.join(missing)}",
        f"reference\t{REF}",
        f"groove_columns\t{len(GROOVE)}",
        f"variable_columns\t{len(variable)}",
        f"pseudoseq_features_per_allele\t{pseudo_dim}",
        f"pca_components\t{k}",
    ]
    (OUT / "hla2_alignment_summary.tsv").write_text("metric\tvalue\n" + "\n".join(summary) + "\n",
                                                    encoding="utf-8")
    print(text)
    print("\n".join(summary))


if __name__ == "__main__":
    main()
