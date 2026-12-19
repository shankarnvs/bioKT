"""Rigid-body docking of the v4 whole-construct C-alpha model onto human TLR4 (AlphaFold v6, O00206),
optionally with MD-2 placed from the 3FXI crystal complex.

Ligand: v4 confident CA atoms (rigid_group != -1, 581 residues). The other 352 residues are excluded.
Receptor:
  - TLR4 CA atoms with AlphaFold pLDDT >= 70.
  - With --md2: MD-2 CA atoms from 3FXI chain C, moved into the AlphaFold TLR4 frame. The move is a
    Kabsch fit of 3FXI TLR4 chain A onto AlphaFold TLR4 over residues 27-631 with pLDDT >= 80.
Method (CA-only, shape and contact based, no side chains, no energy model):
  - Search: random rotations (seeded) x translations on the outward receptor surface.
  - Score (lower is better): -(CA pairs 4.5-8.0 A) + 20 * (CA pairs under 4.0 A).
  - Poses with more than --max-clash CA pairs under 4 A (full resolution) are rejected.
  - Top poses are kept after removing near-duplicates (centroids within 10 A).

Usage (system Python with numpy):
  python dock_v4_tlr4.py [--md2] [--seed 1] [--out DIR]
"""
import argparse
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
V4_RES = os.path.join(HERE, "domain_model_esmfold_hbha", "residues.tsv")
TLR4_PDB = os.path.join(HERE, "..", "data", "structures", "library", "AF-O00206-F1-model_v6.pdb")
CRYSTAL = os.path.join(HERE, "docking_v4_tlr4", "template", "3FXI.pdb")  # RCSB 3FXI, human TLR4-MD-2

CONTACT_LO, CONTACT_HI, CLASH = 4.5, 8.0, 4.0
CLASH_PENALTY = 20.0
THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
    "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
    "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def read_ca_pdb(path, chain=None):
    """CA atoms: (resnum list, xyz array, b-factor array, aa list)."""
    res, xyz, bf, aa = [], [], [], []
    with open(path) as fh:
        for line in fh:
            if not line.startswith("ATOM") or line[12:16].strip() != "CA":
                continue
            if chain is not None and line[21] != chain:
                continue
            res.append(int(line[22:26]))
            xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            bf.append(float(line[60:66]))
            aa.append(THREE_TO_ONE.get(line[17:20], "X"))
    return res, np.array(xyz), np.array(bf), aa


def read_v4():
    xyz, seg, pos = [], [], []
    with open(V4_RES) as fh:
        next(fh)
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[4] == "-1":
                continue
            pos.append(int(p[0]))
            seg.append(p[2])
            xyz.append([float(p[5]), float(p[6]), float(p[7])])
    return np.array(xyz), pos, seg


def kabsch(P, Q):
    """Rotation R and translation t that map rows of P onto rows of Q (least squares)."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, d])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc


def md2_in_af_frame():
    """MD-2 CA atoms (3FXI chain C) placed in the AlphaFold TLR4 frame, plus the fit RMSD."""
    af_res, af_xyz, af_bf, _ = read_ca_pdb(TLR4_PDB)
    cr_res, cr_xyz, _, _ = read_ca_pdb(CRYSTAL, chain="A")
    af = {r: (x, b) for r, x, b in zip(af_res, af_xyz, af_bf)}
    cr = {r: x for r, x in zip(cr_res, cr_xyz)}
    common = [r for r in sorted(set(af) & set(cr)) if 27 <= r <= 631 and af[r][1] >= 80]
    P = np.array([cr[r] for r in common])
    Q = np.array([af[r][0] for r in common])
    R, t = kabsch(P, Q)
    fit = np.sqrt((((P @ R.T + t) - Q) ** 2).sum(1).mean())
    m_res, m_xyz, _, m_aa = read_ca_pdb(CRYSTAL, chain="C")
    return m_res, m_xyz @ R.T + t, m_aa, fit, len(common)


def load_receptor(with_md2):
    rec_res, rec_xyz, rec_bf, rec_aa = read_ca_pdb(TLR4_PDB)
    labels = [f"TLR4:{r}{a}" for r, a in zip(rec_res, rec_aa)]
    keep = rec_bf >= 70
    xyz = [rec_xyz[keep]]
    lab = [l for l, k in zip(labels, keep) if k]
    info = {"tlr4_total": len(rec_res), "tlr4_kept": int(keep.sum()), "md2_atoms": 0, "fit": None}
    if with_md2:
        m_res, m_xyz, m_aa, fit, n_common = md2_in_af_frame()
        xyz.append(m_xyz)
        lab += [f"MD2:{r}{a}" for r, a in zip(m_res, m_aa)]
        info.update(md2_atoms=len(m_res), fit=fit, fit_n=n_common)
    return np.vstack(xyz), lab, info


def random_rotations(n, rng):
    q = rng.normal(size=(n, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    w, x, y, z = q.T
    R = np.stack([
        1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w),
        2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w),
        2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y),
    ], axis=1).reshape(n, 3, 3)
    return R


def surface_points(rec_xyz, n, rng, mode="outer"):
    """Anchor points on the receptor and the direction to place the ligand from each.

    mode "outer": the original filter. Anchors are the 30% of CA farthest from the receptor centre,
      normals point away from that centre. This cannot reach the concave face of the LRR
      horseshoe, where MD-2 binds (see dock_control_md2.py).
    mode "all": every CA is a candidate anchor. Normals point away from the local neighbourhood
      (CA within 10 A), so a concave face is sampled from the side it faces.
    """
    if mode == "outer":
        c = rec_xyz.mean(axis=0)
        d = np.linalg.norm(rec_xyz - c, axis=1)
        pool = np.where(d >= np.quantile(d, 0.7))[0]
        pick = rng.choice(pool, size=min(n, len(pool)), replace=False)
        normals = rec_xyz[pick] - c
    elif mode == "all":
        pool = np.arange(len(rec_xyz))
        pick = rng.choice(pool, size=min(n, len(pool)), replace=False)
        normals = np.empty((len(pick), 3))
        for k, i in enumerate(pick):
            near = rec_xyz[np.linalg.norm(rec_xyz - rec_xyz[i], axis=1) <= 10.0]
            normals[k] = rec_xyz[i] - near.mean(axis=0)
    else:
        raise ValueError(f"unknown anchor mode {mode}")
    normals /= np.linalg.norm(normals, axis=1, keepdims=True)
    return rec_xyz[pick], normals


def pair_dist(a, b):
    d2 = (a * a).sum(-1)[..., :, None] + (b * b).sum(-1)[..., None, :] - 2.0 * a @ np.swapaxes(b, -1, -2)
    return np.sqrt(np.maximum(d2, 0.0))


def score_batch(lig_rot, rec):
    dist = pair_dist(lig_rot, rec[None].repeat(lig_rot.shape[0], 0))  # (R, L, M)
    clashes = (dist < CLASH).sum(axis=(1, 2))
    contacts = ((dist >= CONTACT_LO) & (dist <= CONTACT_HI)).sum(axis=(1, 2))
    return (-contacts + CLASH_PENALTY * clashes).astype(float), clashes, contacts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--md2", action="store_true", help="include MD-2 from 3FXI in the receptor")
    ap.add_argument("--rotations", type=int, default=300)
    ap.add_argument("--translations", type=int, default=80)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--top", type=int, default=10)
    ap.add_argument("--max-clash", type=int, default=15, help="max full-resolution CA pairs under 4 A")
    ap.add_argument("--anchors", choices=["outer", "all"], default="all",
                    help="anchor set: all (default) = every receptor CA; outer = old convex-face filter, kept for reproducing earlier runs")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    default_sub = f"{'md2' if args.md2 else 'tlr4_only'}_anchors-{args.anchors}"
    out = args.out or os.path.join(HERE, "docking_v4_tlr4", default_sub, f"seed{args.seed}")
    os.makedirs(out, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    lig_xyz, lig_pos, lig_seg = read_v4()
    rec, rec_lab, info = load_receptor(args.md2)

    lig = lig_xyz - lig_xyz.mean(axis=0)
    lig_s, rec_s = lig[::3], rec[::3]

    R = random_rotations(args.rotations, rng)
    anchors, normals = surface_points(rec_s, args.translations, rng, args.anchors)
    offset = 8.0

    cand = []
    for a, nrm in zip(anchors, normals):
        centre = a + nrm * offset
        lig_rot = np.einsum("rij,lj->rli", R, lig_s) + centre
        scores, _, _ = score_batch(lig_rot, rec_s)
        for r_idx in np.argsort(scores)[:5]:
            cand.append((float(scores[r_idx]), int(r_idx), centre))
    cand.sort(key=lambda c: c[0])
    cand = cand[:600]

    final = []
    for score, r_idx, centre in cand:
        pts = lig @ R[r_idx].T + centre
        s_full, c_full, n_full = score_batch(pts[None], rec)
        if int(c_full[0]) > args.max_clash:
            continue
        if any(np.linalg.norm(centre - f["centre"]) < 10.0 for f in final):
            continue
        d_all = pair_dist(pts, rec)
        within8 = np.where(d_all.min(axis=1) <= 8.0)[0]
        near_rec = sorted({rec_lab[j] for j in np.where((d_all <= 8.0).any(axis=0))[0]})
        final.append(dict(score=float(s_full[0]), clashes=int(c_full[0]), contacts=int(n_full[0]),
                          centre=centre, pts=pts, within8=within8, near=near_rec))
        if len(final) == args.top:
            break
    if not final:
        raise SystemExit("no clash-free pose found; raise --max-clash or the search size")
    final.sort(key=lambda f: f["score"])
    best = final[0]

    with open(os.path.join(out, "poses.tsv"), "w") as fh:
        fh.write("rank\tscore\tclashes_under_4A\tcontacts_4.5_8A\tcentroid_x\tcentroid_y\tcentroid_z\t"
                 "ligand_residues_within_8A\treceptor_residues_within_8A\n")
        for k, f in enumerate(final, 1):
            fh.write(f"{k}\t{f['score']:.1f}\t{f['clashes']}\t{f['contacts']}\t"
                     f"{f['centre'][0]:.1f}\t{f['centre'][1]:.1f}\t{f['centre'][2]:.1f}\t"
                     f"{len(f['within8'])}\t{len(f['near'])}\n")

    with open(os.path.join(out, "best_pose_ligand.pdb"), "w") as fh:
        fh.write("REMARK  v4 confident CA atoms docked to the receptor (rank 1)\n")
        for i, (p, pos) in enumerate(zip(best["pts"], lig_pos), 1):
            fh.write(f"ATOM  {i:5d}  CA  ALA L{pos % 10000:4d}    "
                     f"{p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}  1.00  0.00           C\n")
        fh.write("END\n")

    with open(os.path.join(out, "interface_receptor.tsv"), "w") as fh:
        fh.write("receptor_residue\n")
        for l in best["near"]:
            fh.write(f"{l}\n")

    dmin = pair_dist(best["pts"], rec).min(axis=1)
    seg_total, seg_near = {}, {}
    for s, near in zip(lig_seg, dmin):
        seg_total[s] = seg_total.get(s, 0) + 1
        seg_near[s] = seg_near.get(s, 0) + int(near <= 8.0)
    with open(os.path.join(out, "interface_construct.tsv"), "w") as fh:
        fh.write("segment\tconfident_residues\twithin_8A_of_receptor\tfraction\n")
        for s in sorted(seg_total, key=lambda x: -seg_near[x]):
            fh.write(f"{s}\t{seg_total[s]}\t{seg_near[s]}\t{seg_near[s] / seg_total[s]:.3f}\n")

    with open(os.path.join(out, "run_summary.txt"), "w") as fh:
        fh.write(f"receptor: TLR4 CA pLDDT>=70 = {info['tlr4_kept']} of {info['tlr4_total']}; "
                 f"MD-2 CA = {info['md2_atoms']}\n")
        if info["fit"] is not None:
            fh.write(f"MD-2 placement: Kabsch fit of 3FXI TLR4 onto AlphaFold TLR4, "
                     f"{info['fit_n']} residues, RMSD {info['fit']:.2f} A\n")
        fh.write(f"ligand: v4 confident CA = {len(lig_xyz)}; seed = {args.seed}; rotations = {args.rotations}; "
                 f"anchors = {len(anchors)}; search on every 3rd CA\n")
        fh.write("score: -(CA pairs 4.5-8 A) + 20*(CA pairs under 4 A); lower is better; "
                 f"poses with more than {args.max_clash} full-resolution clashes rejected\n")
        fh.write(f"best: score {best['score']:.1f}, clashes {best['clashes']}, contacts {best['contacts']}\n")
        fh.write("caveats: CA-only, no side chains, no energy function; search is blind over the receptor\n")
    print(open(os.path.join(out, "run_summary.txt")).read())


if __name__ == "__main__":
    main()
