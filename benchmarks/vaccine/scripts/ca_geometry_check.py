"""C-alpha-only geometry checks, applied identically to any CA trace (PDB with CA atoms).

Reports:
  - consecutive CA-CA bond length (mean, max deviation from 3.8 A, count outside 3.6-4.0 A)
  - non-neighbour CA pairs (|i-j| >= 3) closer than 3.8 A and 4.0 A, and the closest pair
  - virtual bond angle theta(i-1,i,i+1) and virtual torsion tau(i-1,i,i+1,i+2) classes:
        helix   theta 80-100 deg, tau 30-70 deg
        strand  theta 110-130 deg, |tau| >= 150 deg
        other   everything else
    These are the CA-only analogue of the phi/psi check. They need no backbone atoms, so the same
    code runs on the ESMFold model (full atoms, CA taken) and on the domain model (CA only).

Usage (repository root):
    python benchmarks/vaccine/scripts/ca_geometry_check.py <model.pdb> [more.pdb ...]
Prints a TSV summary to stdout. Optional: pass --out <path> to also write it to a file.
"""
import sys

import numpy as np


def read_ca(path):
    xyz, b = [], []
    with open(path, encoding="utf-8") as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                b.append(float(line[60:66]))
    return np.array(xyz), np.array(b)


def angle(a, b, c):
    u, v = a - b, c - b
    cosv = np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))
    return np.degrees(np.arccos(np.clip(cosv, -1.0, 1.0)))


def torsion(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    x = np.dot(v, w)
    y = np.dot(np.cross(b1n, v), w)
    return np.degrees(np.arctan2(y, x))


def analyse(path):
    x, _ = read_ca(path)
    n = len(x)
    bonds = np.linalg.norm(x[1:] - x[:-1], axis=1)
    d = np.linalg.norm(x[:, None] - x[None], axis=2)
    iu = np.triu_indices(n, k=3)
    dn = d[iu]
    closest = np.unravel_index(np.argmin(np.where(np.triu(np.ones((n, n), bool), 3), d, np.inf)), d.shape)
    theta = np.array([angle(x[i - 1], x[i], x[i + 1]) for i in range(1, n - 1)])
    tau = np.array([torsion(x[i - 1], x[i], x[i + 1], x[i + 2]) for i in range(1, n - 2)])
    th = theta[:n - 3]
    helix = np.sum((th >= 80) & (th <= 100) & (tau >= 30) & (tau <= 70))
    strand = np.sum((th >= 110) & (th <= 130) & (np.abs(tau) >= 150))
    m = len(tau)
    return {
        "model": path,
        "residues": n,
        "ca_ca_bond_mean_A": round(float(bonds.mean()), 3),
        "ca_ca_bond_max_dev_A": round(float(np.abs(bonds - 3.8).max()), 3),
        "bonds_outside_3.6_4.0": int(((bonds < 3.6) | (bonds > 4.0)).sum()),
        "nonneigh_pairs_under_3.8A": int((dn < 3.8).sum()),
        "nonneigh_pairs_under_4.0A": int((dn < 4.0).sum()),
        "closest_nonneigh_pair": f"{closest[0] + 1}-{closest[1] + 1} at {d[closest]:.2f} A",
        "virtual_helix_fraction": round(float(helix / m), 3),
        "virtual_strand_fraction": round(float(strand / m), 3),
        "virtual_other_fraction": round(float(1 - (helix + strand) / m), 3),
    }


def main(argv):
    out = None
    if "--out" in argv:
        i = argv.index("--out")
        out = argv[i + 1]
        argv = argv[:i] + argv[i + 2:]
    rows = [analyse(p) for p in argv]
    keys = list(rows[0].keys())
    lines = ["\t".join(keys)] + ["\t".join(str(r[k]) for k in keys) for r in rows]
    text = "\n".join(lines) + "\n"
    print(text, end="")
    if out:
        with open(out, "w", encoding="utf-8") as f:
            f.write(text)


if __name__ == "__main__":
    main(sys.argv[1:])
