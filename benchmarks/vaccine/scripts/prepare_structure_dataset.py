"""Build the sequence-to-structure training set from AlphaFold v6 models (M. tuberculosis H37Rv proteome).

For each model (PDB, decompressed from the AlphaFold archive):
  - sequence from the CA atoms (one residue per CA, in file order)
  - pLDDT from the B-factor column of the CA atom
  - per-residue secondary structure from the CA pseudo-torsion of residues i-1..i+2:
      helix  if the torsion is in [20, 100] degrees
      strand if the torsion is <= -150 or >= 150 degrees
      coil   otherwise
    This is a CA-only approximation of DSSP, not DSSP itself.
  - per-residue contact number: CA atoms within 10 A of the residue (self excluded), divided by 30

Only residues with pLDDT >= 70 get a label; the others are masked in training.
Proteins longer than MAX_LEN residues are skipped (CPU training budget).

Splits:
  - test_vaccine: the nine vaccine components (held out, never used for training)
  - train / val / test: remaining proteins, split 80 / 10 / 10 by protein

Output: data/structures/derived/structure_dataset.npz (git-ignored) and results/structure/dataset_summary.tsv

Usage (repository root):
    python benchmarks/vaccine/scripts/prepare_structure_dataset.py
"""
import csv
import math
import random
from pathlib import Path

import numpy as np

STRUCT = Path("benchmarks/vaccine/data/structures")
OUT_DIR = STRUCT / "derived"
RESULTS = Path("benchmarks/vaccine/results/structure")
MAX_LEN = 600
MIN_LEN = 30
PLDDT_MIN = 70.0
VACCINE = {"P9WIP9", "P9WJE1", "P9WIP1", "P9WK55", "L7N675", "P9WNK7", "P9WNK5", "P9WK65", "P9WJD7"}
THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
    "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
    "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
SS_INDEX = {"coil": 0, "helix": 1, "strand": 2}


def parse_ca(path):
    seq, coords, plddt, seen = [], [], [], set()
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line.startswith("ATOM"):
                continue
            if line[12:16].strip() != "CA":
                continue
            if line[16] not in (" ", "A"):
                continue
            key = (line[21], line[22:27])
            if key in seen:
                continue
            seen.add(key)
            seq.append(THREE_TO_ONE.get(line[17:20].strip(), "X"))
            coords.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
            plddt.append(float(line[60:66]))
    return "".join(seq), np.array(coords), np.array(plddt)


def dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    x = np.dot(v, w)
    y = np.dot(np.cross(b1n, v), w)
    return math.degrees(math.atan2(y, x))


def ss_labels(coords):
    n = len(coords)
    labels = np.zeros(n, dtype=np.int64)  # coil by default
    for i in range(1, n - 2):
        d = dihedral(coords[i - 1], coords[i], coords[i + 1], coords[i + 2])
        if 20 <= d <= 100:
            labels[i] = SS_INDEX["helix"]
        elif d <= -150 or d >= 150:
            labels[i] = SS_INDEX["strand"]
    return labels


def contact_number(coords):
    diff = coords[:, None, :] - coords[None, :, :]
    dist = np.sqrt((diff ** 2).sum(-1))
    np.fill_diagonal(dist, np.inf)
    return (dist < 10.0).sum(1) / 30.0


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    pdbs = sorted(STRUCT.glob("AF-*-F1-model_v6.pdb"))
    print(f"{len(pdbs)} PDB files found", flush=True)

    records, skipped = [], {"too_short": 0, "too_long": 0, "no_ca": 0}
    for i, path in enumerate(pdbs):
        uid = path.name.split("-")[1]
        seq, coords, plddt = parse_ca(path)
        if len(seq) == 0:
            skipped["no_ca"] += 1
            continue
        if len(seq) < MIN_LEN:
            skipped["too_short"] += 1
            continue
        if len(seq) > MAX_LEN:
            skipped["too_long"] += 1
            continue
        ss = ss_labels(coords)
        cn = contact_number(coords).astype(np.float32)
        mask = (plddt >= PLDDT_MIN).astype(np.float32)
        records.append({"uid": uid, "seq": seq, "ss": ss, "cn": cn, "mask": mask,
                        "mean_plddt": float(plddt.mean()), "vaccine": uid in VACCINE})
        if (i + 1) % 500 == 0:
            print(f"parsed {i + 1}/{len(pdbs)}", flush=True)

    rng = random.Random(1)
    vaccine = [r for r in records if r["vaccine"]]
    others = [r for r in records if not r["vaccine"]]
    rng.shuffle(others)
    n = len(others)
    train = others[: int(0.8 * n)]
    val = others[int(0.8 * n): int(0.9 * n)]
    test = others[int(0.9 * n):]
    for name, group in (("train", train), ("val", val), ("test", test), ("test_vaccine", vaccine)):
        for r in group:
            r["split"] = name

    all_records = train + val + test + vaccine
    np.savez_compressed(
        OUT_DIR / "structure_dataset.npz",
        uid=np.array([r["uid"] for r in all_records]),
        seq=np.array([r["seq"] for r in all_records]),
        split=np.array([r["split"] for r in all_records]),
        ss=np.array([r["ss"] for r in all_records], dtype=object),
        cn=np.array([r["cn"] for r in all_records], dtype=object),
        mask=np.array([r["mask"] for r in all_records], dtype=object),
        allow_pickle=True,
    )

    with open(RESULTS / "dataset_summary.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["split", "proteins", "residues", "confident_residues", "helix", "strand", "coil_confident"])
        for name in ("train", "val", "test", "test_vaccine"):
            group = [r for r in all_records if r["split"] == name]
            res = sum(len(r["seq"]) for r in group)
            conf = sum(int(r["mask"].sum()) for r in group)
            helix = sum(int(((r["ss"] == 1) & (r["mask"] > 0)).sum()) for r in group)
            strand = sum(int(((r["ss"] == 2) & (r["mask"] > 0)).sum()) for r in group)
            coil = conf - helix - strand
            w.writerow([name, len(group), res, conf, helix, strand, coil])
        w.writerow(["skipped", sum(skipped.values()), "", "", "", "", ""])
        for k, v in skipped.items():
            w.writerow([f"skipped_{k}", v, "", "", "", "", ""])
    print(open(RESULTS / "dataset_summary.tsv", encoding="utf-8").read(), flush=True)


if __name__ == "__main__":
    main()
