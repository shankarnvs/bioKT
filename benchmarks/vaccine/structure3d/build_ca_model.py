"""Build a 3D C-alpha model of the MTBV8 construct from the BioKt seq2struct predictions.

The BioKt head predicts per-residue secondary structure (coil, helix, strand probabilities) and a
contact number (CA atoms within 10 angstroms). It does not predict coordinates. This script turns those
predictions into a C-alpha trace by gradient descent on restraints:

    bond       consecutive CA-CA distance 3.8 A
    clash      non-neighbour CA-CA distance at least 4.0 A
    helix      i,i+3 = 5.0 A and i,i+4 = 6.2 A, weighted by the helix probabilities of both residues
    strand     i,i+2 = 6.6 A, weighted by the strand probabilities of both residues
    contact    soft count of CA atoms within 10 A, matched to the predicted contact number

This is a coarse, low-resolution model. It is not an atomic structure, and it is not validated against
any experimental or reference structure. Its purpose is to show the predicted fold layout.

Usage (repository root):
    python benchmarks/vaccine/structure3d/build_ca_model.py \
        benchmarks/vaccine/structure3d/construct_seq2struct.tsv benchmarks/vaccine/structure3d
Outputs in the output directory: construct_ca_model.pdb, construct_ca_model.json, model_report.tsv
"""
import json
import sys
from pathlib import Path

import numpy as np
import torch

BOND = 3.8
CLASH = 4.0
HELIX_I3, HELIX_I4 = 5.0, 6.2
STRAND_I2 = 6.6
CONTACT_RADIUS = 10.0
W = dict(bond=100.0, clash=10.0, helix=3.0, strand=3.0, contact=0.02)
STEPS = 3000
SEEDS = [0, 1, 2]


def load_predictions(path):
    rows = [line.rstrip("\n").split("\t") for line in Path(path).read_text().splitlines()[1:] if line.strip()]
    aa = "".join(r[1] for r in rows)
    ss = "".join(r[2] for r in rows)
    p = np.array([[float(r[3]), float(r[4]), float(r[5])] for r in rows])  # coil, helix, strand
    cn = np.array([float(r[6]) for r in rows])
    return aa, ss, p, cn


def optimise(p, cn, seed):
    n = len(cn)
    g = torch.Generator().manual_seed(seed)
    # random-walk start with 3.8 A steps
    steps = torch.randn(n, 3, generator=g, dtype=torch.float64)
    steps = steps / steps.norm(dim=1, keepdim=True) * BOND
    x = torch.nn.Parameter(torch.cumsum(steps, dim=0))

    ph = torch.tensor(p[:, 1], dtype=torch.float64)
    pe = torch.tensor(p[:, 2], dtype=torch.float64)
    cn_t = torch.tensor(cn, dtype=torch.float64)

    idx = torch.arange(n)
    sep = (idx[None, :] - idx[:, None]).abs()
    off = torch.triu(sep >= 3, diagonal=0)  # non-neighbour pairs, each once
    i_bond = idx[:-1]
    i3 = idx[:-3]
    i4 = idx[:-4]
    i2 = idx[:-2]
    w3 = ph[i3] * ph[i3 + 3]
    w4 = ph[i4] * ph[i4 + 4]
    w2 = pe[i2] * pe[i2 + 2]

    opt = torch.optim.Adam([x], lr=0.05)
    for step in range(STEPS):
        opt.zero_grad()
        d = torch.cdist(x, x) + torch.eye(n, dtype=torch.float64) * 1e3  # avoid zero self distance
        db = (x[1:] - x[:-1]).norm(dim=1)
        loss_bond = W["bond"] * ((db - BOND) ** 2).sum()

        d_off = d[off]
        loss_clash = W["clash"] * (torch.relu(CLASH - d_off) ** 2).sum()

        d3 = (x[i3 + 3] - x[i3]).norm(dim=1)
        d4 = (x[i4 + 4] - x[i4]).norm(dim=1)
        d2 = (x[i2 + 2] - x[i2]).norm(dim=1)
        loss_ss = W["helix"] * ((w3 * (d3 - HELIX_I3) ** 2).sum() + (w4 * (d4 - HELIX_I4) ** 2).sum()) \
            + W["strand"] * (w2 * (d2 - STRAND_I2) ** 2).sum()

        soft = torch.sigmoid((CONTACT_RADIUS - d) / 0.5)
        soft = soft * (1.0 - torch.eye(n, dtype=torch.float64))
        count = soft.sum(dim=1)
        loss_cn = W["contact"] * ((count - cn_t) ** 2).sum()

        loss = loss_bond + loss_clash + loss_ss + loss_cn
        loss.backward()
        opt.step()
        if step % 1000 == 0 or step == STEPS - 1:
            print(f"  seed {seed} step {step:5d} loss {loss.item():12.2f} "
                  f"bond {loss_bond.item():9.2f} clash {loss_clash.item():9.2f} "
                  f"ss {loss_ss.item():9.2f} cn {loss_cn.item():9.2f}", file=sys.stderr)
    return x.detach().numpy(), loss.item()


def report(coords, ss, p, cn):
    n = len(coords)
    d = np.linalg.norm(coords[:, None, :] - coords[None, :, :], axis=2)
    bonds = np.linalg.norm(coords[1:] - coords[:-1], axis=1)
    pairs = np.triu_indices(n, k=3)
    clash_pairs = int((d[pairs] < CLASH - 0.2).sum())
    # secondary structure read back from geometry: helix if i,i+3 < 5.6 A, strand if i,i+2 > 6.0 A
    geo = []
    for i in range(n):
        if i + 3 < n and d[i, i + 3] < 5.6:
            geo.append("H")
        elif i + 2 < n and d[i, i + 2] > 6.0:
            geo.append("E")
        else:
            geo.append("C")
    geo = "".join(geo)
    agree = np.mean([a == b for a, b in zip(geo, ss)])
    count = (d < CONTACT_RADIUS).sum(axis=1) - 1
    rg = np.sqrt(((coords - coords.mean(axis=0)) ** 2).sum(axis=1).mean())
    return {
        "residues": n,
        "ca_ca_bond_mean_A": round(float(bonds.mean()), 3),
        "ca_ca_bond_max_dev_A": round(float(np.abs(bonds - BOND).max()), 3),
        "nonneighbour_pairs_under_3.8A": clash_pairs,
        "radius_of_gyration_A": round(float(rg), 2),
        "contact_number_corr_with_prediction": round(float(np.corrcoef(count, cn)[0, 1]), 3),
        "geometry_ss_agreement_with_prediction": round(float(agree), 3),
        "geometry_ss_counts": {k: geo.count(k) for k in "CHE"},
    }


def write_pdb(path, aa, ss, p, coords):
    three = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN", "E": "GLU", "G": "GLY",
             "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO", "S": "SER",
             "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL"}
    lines = ["REMARK  BioKt coarse C-alpha model of MTBV8 from seq2struct predictions (not an atomic structure)"]
    conf = (p.max(axis=1) * 100.0)  # B-factor column: max SS class probability (0-100), not pLDDT
    for i, (a, c, xyz) in enumerate(zip(aa, conf, coords), start=1):
        lines.append(
            "ATOM  {serial:5d}  CA  {res:>3s} A{resseq:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{occ:6.2f}{b:6.2f}           C"
            .format(serial=i, res=three[a], resseq=i, x=xyz[0], y=xyz[1], z=xyz[2], occ=1.0, b=c))
    lines.append("END")
    Path(path).write_text("\n".join(lines) + "\n")


def main():
    pred_path = Path(sys.argv[1])
    out_dir = Path(sys.argv[2])
    out_dir.mkdir(parents=True, exist_ok=True)
    aa, ss, p, cn = load_predictions(pred_path)
    print(f"residues {len(aa)}", file=sys.stderr)

    best = None
    for seed in SEEDS:
        coords, loss = optimise(p, cn, seed)
        if best is None or loss < best[1]:
            best = (coords, loss, seed)
    coords, loss, seed = best
    coords = coords - coords.mean(axis=0)
    print(f"selected seed {seed}, final loss {loss:.2f}", file=sys.stderr)

    rep = report(coords, ss, p, cn)
    rep["selected_seed"] = seed
    rep["final_loss"] = round(loss, 2)
    write_pdb(out_dir / "construct_ca_model.pdb", aa, ss, p, coords)
    (out_dir / "construct_ca_model.json").write_text(json.dumps({
        "aa": aa, "ss_pred": ss, "contact_pred": [round(float(v), 2) for v in cn],
        "p_helix": [round(float(v), 3) for v in p[:, 1]], "p_strand": [round(float(v), 3) for v in p[:, 2]],
        "coords": [[round(float(c), 2) for c in row] for row in coords],
    }))
    with open(out_dir / "model_report.tsv", "w") as f:
        f.write("metric\tvalue\n")
        for k, v in rep.items():
            f.write(f"{k}\t{v}\n")
    print(json.dumps(rep, indent=2))


if __name__ == "__main__":
    main()
