"""PSIPRED-style secondary-structure model (3 states: H, E, C) trained on AlphaFold models.

Labels: phi/psi regions computed from backbone N, CA, C of each residue (pLDDT >= 70 residues only).
  H: phi in [-160, -30] and psi in [-80, -10]
  E: phi in [-180, -45] and (psi in [90, 180] or psi in [-180, -150])
  C: everything else with a valid phi and psi
These are NOT DSSP labels. Accuracy is measured against these labels, not against DSSP or PSIPRED.

Input: one-hot residues in a window of +/-7 (15 positions, 22 symbols each: 20 standard, X, pad).
Model: sklearn MLPClassifier with one hidden layer, exported as plain text for the Kotlin predictor.
Split: 80/20 by protein, fixed seed.

Outputs (under benchmarks/vaccine/results/ss/):
    ss_weights.txt     weights for biokt/structure/SecondaryStructurePredictor.kt
    ss_eval.tsv        test metrics and baselines
    ss_parity.tsv      predictions on one fixed sequence, for the Kotlin parity test

Usage (from repository root):
    python benchmarks/vaccine/scripts/train_ss.py <pdb folder>
"""
import math
import os
import random
import sys
from pathlib import Path

import numpy as np
from sklearn.neural_network import MLPClassifier

WINDOW = 7
HIDDEN = 64
PLDDT_MIN = 70.0
AA = "ACDEFGHIKLMNPQRSTVWY"
AA_INDEX = {a: i for i, a in enumerate(AA)}
X_INDEX = 20
PAD_INDEX = 21
N_SYMBOLS = 22
STATES = ["C", "E", "H"]  # sklearn sorts class labels alphabetically
THREE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
         "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
         "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "MSE": "M"}


def read_chain_a(path):
    """Residues of chain A as (letter, N, CA, C, plddt). Residues missing a backbone atom are kept as None."""
    residues = {}
    order = []
    for line in path.read_text().splitlines():
        if not line.startswith("ATOM") or line[21] != "A":
            continue
        if line[16] not in " A":
            continue
        key = line[22:27]
        if key not in residues:
            residues[key] = {"name": line[17:20].strip(), "plddt": float(line[60:66])}
            order.append(key)
        atom = line[12:16].strip()
        if atom in ("N", "CA", "C"):
            residues[key][atom] = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    letters = [THREE.get(residues[k]["name"], "X") for k in order]
    return letters, [residues[k] for k in order]


def dihedral(p0, p1, p2, p3):
    b0 = p0 - p1
    b1 = p2 - p1
    b2 = p3 - p2
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    x = np.dot(v, w)
    y = np.dot(np.cross(b1n, v), w)
    return math.degrees(math.atan2(y, x))


def phi_psi(residues):
    """phi and psi per residue (None where undefined)."""
    n = len(residues)
    phi = [None] * n
    psi = [None] * n
    for i in range(n):
        r = residues[i]
        if i > 0 and all(k in r for k in ("N", "CA", "C")) and "C" in residues[i - 1] and "N" in residues[i - 1]:
            phi[i] = dihedral(residues[i - 1]["C"], r["N"], r["CA"], r["C"])
        if i + 1 < n and all(k in r for k in ("N", "CA", "C")) and "N" in residues[i + 1]:
            psi[i] = dihedral(r["N"], r["CA"], r["C"], residues[i + 1]["N"])
    return phi, psi


def label(phi, psi):
    if phi is None or psi is None:
        return None
    if -160 <= phi <= -30 and -80 <= psi <= -10:
        return "H"
    if -180 <= phi <= -45 and (90 <= psi <= 180 or -180 <= psi <= -150):
        return "E"
    return "C"


def encode_window(letters, i):
    out = np.empty(2 * WINDOW + 1, dtype=np.int64)
    for k, offset in enumerate(range(-WINDOW, WINDOW + 1)):
        j = i + offset
        if j < 0 or j >= len(letters):
            out[k] = PAD_INDEX
        else:
            out[k] = AA_INDEX.get(letters[j], X_INDEX)
    return out


def one_hot(indices):
    x = np.zeros((indices.shape[0], (2 * WINDOW + 1) * N_SYMBOLS), dtype=np.float32)
    for k in range(2 * WINDOW + 1):
        x[np.arange(indices.shape[0]), k * N_SYMBOLS + indices[:, k]] = 1.0
    return x


def protein_examples(path):
    letters, residues = read_chain_a(path)
    if len(letters) < 2 * WINDOW + 1:
        return None
    phi, psi = phi_psi(residues)
    windows = []
    labels = []
    for i, r in enumerate(residues):
        if r.get("plddt", 0.0) < PLDDT_MIN:
            continue
        lab = label(phi[i], psi[i])
        if lab is None:
            continue
        windows.append(encode_window(letters, i))
        labels.append(lab)
    if not windows:
        return None
    return np.array(windows), np.array(labels)


def write_weights(model, path):
    w1, w2 = model.coefs_
    b1, b2 = model.intercepts_
    assert list(model.classes_) == STATES
    with open(path, "w", encoding="utf-8") as f:
        f.write(f"{w1.shape[0]} {w1.shape[1]} {w2.shape[1]}\n")
        for row in w1:
            f.write("\t".join(f"{v:.8g}" for v in row) + "\n")
        f.write("\t".join(f"{v:.8g}" for v in b1) + "\n")
        for row in w2:
            f.write("\t".join(f"{v:.8g}" for v in row) + "\n")
        f.write("\t".join(f"{v:.8g}" for v in b2) + "\n")


def q3(y_true, y_pred):
    return float(np.mean(y_true == y_pred))


def main(folder):
    out_dir = Path("benchmarks/vaccine/results/ss")
    out_dir.mkdir(parents=True, exist_ok=True)
    files = sorted(Path(folder).rglob("*.pdb"))
    print(f"{len(files)} PDB files", file=sys.stderr)

    proteins = []
    for n, path in enumerate(files):
        ex = protein_examples(path)
        if ex is not None:
            proteins.append((path.stem, ex[0], ex[1], path))
        if (n + 1) % 500 == 0:
            print(f"parsed {n + 1}", file=sys.stderr, flush=True)

    rng = random.Random(1)
    rng.shuffle(proteins)
    cut = int(0.8 * len(proteins))
    train, test = proteins[:cut], proteins[cut:]
    x_train = one_hot(np.vstack([p[1] for p in train]))
    y_train = np.concatenate([p[2] for p in train])
    x_test = one_hot(np.vstack([p[1] for p in test]))
    y_test = np.concatenate([p[2] for p in test])
    print(f"proteins: {len(train)} train, {len(test)} test; residues: {len(y_train)} train, {len(y_test)} test",
          file=sys.stderr)

    model = MLPClassifier(hidden_layer_sizes=(HIDDEN,), activation="relu", max_iter=30,
                          early_stopping=True, validation_fraction=0.1, n_iter_no_change=3,
                          random_state=0)
    model.fit(x_train, y_train)
    pred = model.predict(x_test)

    majority = max(set(y_train.tolist()), key=y_train.tolist().count)
    baseline_majority = q3(y_test, np.full_like(y_test, majority))
    per_class = {s: float(np.mean(pred[y_test == s] == s)) for s in STATES}
    counts = {s: int(np.sum(y_test == s)) for s in STATES}

    write_weights(model, out_dir / "ss_weights.txt")
    with open(out_dir / "ss_eval.tsv", "w", encoding="utf-8") as f:
        f.write("metric\tvalue\n")
        f.write(f"proteins_train\t{len(train)}\nproteins_test\t{len(test)}\n")
        f.write(f"residues_test\t{len(y_test)}\n")
        f.write(f"q3_mlp\t{q3(y_test, pred):.4f}\n")
        f.write(f"q3_majority_baseline\t{baseline_majority:.4f}\n")
        f.write(f"majority_class\t{majority}\n")
        for s in STATES:
            f.write(f"recall_{s}\t{per_class[s]:.4f}\n")
            f.write(f"count_test_{s}\t{counts[s]}\n")

    # Parity check: predictions for the first 60 residues of one test protein, from its full sequence.
    name, path = test[0][0], test[0][3]
    letters, _ = read_chain_a(path)
    windows = np.array([encode_window(letters, i) for i in range(60)])
    probs = model.predict_proba(one_hot(windows))
    (out_dir / "ss_parity_sequence.txt").write_text("".join(letters) + "\n", encoding="utf-8")
    with open(out_dir / "ss_parity.tsv", "w", encoding="utf-8") as f:
        f.write(f"# protein {name}, first 60 residues of the full sequence\n")
        f.write("index\tC\tE\tH\tpredicted\n")
        for i, p in enumerate(probs):
            f.write(f"{i}\t{p[0]:.8g}\t{p[1]:.8g}\t{p[2]:.8g}\t{STATES[int(np.argmax(p))]}\n")
    print(open(out_dir / "ss_eval.tsv").read())


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "benchmarks/vaccine/data/structures/UP000001584_83332_MYCTU_v6")
