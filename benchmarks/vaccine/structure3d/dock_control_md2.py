"""Positive control for dock_v4_tlr4.py: can the same CA-only search recover a known interface?

Ligand: MD-2 CA atoms from the 3FXI crystal complex (chain C).
Receptor: TLR4 CA atoms from the same crystal (chain A), in the crystal frame, so the true
pose is known and is the identity transform applied to the ligand as it sits in 3FXI.

For each top pose, the CA RMSD to the crystal MD-2 position is reported. A pose with RMSD
under 5 A counts as recovering the interface. Scoring and search are imported unchanged from
dock_v4_tlr4.py; only the ligand and receptor differ.

Usage (system Python with numpy):
  python dock_control_md2.py [--seeds 1 2 3] [--out DIR]
"""
import argparse
import os

import numpy as np

import dock_v4_tlr4 as d

HERE = os.path.dirname(os.path.abspath(__file__))
CRYSTAL = d.CRYSTAL
SUCCESS_RMSD = 5.0


def load_control(rec_chain="A", lig_chain="C"):
    _, rec_xyz, _, _ = d.read_ca_pdb(CRYSTAL, chain=rec_chain)
    lig_res, lig_xyz, _, _ = d.read_ca_pdb(CRYSTAL, chain=lig_chain)
    return lig_xyz, np.array(lig_res), rec_xyz


def contact_set(lig, rec, cut=8.0):
    """Receptor CA indices within `cut` A of any ligand CA."""
    d_ = d.pair_dist(lig, rec)
    return set(np.where((d_ <= cut).any(axis=0))[0].tolist())


def search(lig_xyz, rec, rotations, translations, seed, max_clash, top, anchors="outer"):
    """Same pipeline as dock_v4_tlr4.main(), without the file output."""
    rng = np.random.default_rng(seed)
    lig = lig_xyz - lig_xyz.mean(axis=0)
    lig_s, rec_s = lig[::3], rec[::3]
    R = d.random_rotations(rotations, rng)
    anchor_pts, normals = d.surface_points(rec_s, translations, rng, anchors)
    offset = 8.0
    cand = []
    for a, nrm in zip(anchor_pts, normals):
        centre = a + nrm * offset
        lig_rot = np.einsum("rij,lj->rli", R, lig_s) + centre
        scores, _, _ = d.score_batch(lig_rot, rec_s)
        for r_idx in np.argsort(scores)[:5]:
            cand.append((float(scores[r_idx]), int(r_idx), centre))
    cand.sort(key=lambda c: c[0])
    cand = cand[:600]
    final = []
    for score, r_idx, centre in cand:
        pts = lig @ R[r_idx].T + centre
        s_full, c_full, n_full = d.score_batch(pts[None], rec)
        if int(c_full[0]) > max_clash:
            continue
        if any(np.linalg.norm(centre - f["centre"]) < 10.0 for f in final):
            continue
        final.append(dict(score=float(s_full[0]), clashes=int(c_full[0]), contacts=int(n_full[0]),
                          centre=centre, pts=pts))
        if len(final) == top:
            break
    final.sort(key=lambda f: f["score"])
    return final


def small_rotation(rng, deg):
    """Random rotation about a random axis by up to deg degrees."""
    axis = rng.normal(size=3)
    axis /= np.linalg.norm(axis)
    ang = np.deg2rad(rng.uniform(-deg, deg))
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(ang) * K + (1 - np.cos(ang)) * K @ K


def refine(pose_lig, rec, rng, steps, rot_deg, trans_a, max_clash):
    """Accept-if-better local search over rigid-body moves about the ligand centroid.
    Scoring is the same as dock_v4_tlr4.score_batch. Returns (pts, score, clashes, contacts)."""
    cur = pose_lig.copy()
    s0, c0, n0 = d.score_batch(cur[None], rec)
    best = (float(s0[0]), int(c0[0]), int(n0[0]))
    for _ in range(steps):
        cen = cur.mean(axis=0)
        R = small_rotation(rng, rot_deg)
        t = rng.normal(size=3) * trans_a / np.sqrt(3)
        trial = (cur - cen) @ R.T + cen + t
        s, c, n = d.score_batch(trial[None], rec)
        if int(c[0]) <= max_clash and float(s[0]) < best[0]:
            cur, best = trial, (float(s[0]), int(c[0]), int(n[0]))
    return cur, best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3])
    ap.add_argument("--rotations", type=int, default=300)
    ap.add_argument("--translations", type=int, default=80)
    ap.add_argument("--max-clash", type=int, default=15)
    ap.add_argument("--top", type=int, default=10)
    ap.add_argument("--anchors", choices=["outer", "all"], default="all")
    ap.add_argument("--refine-steps", type=int, default=0, help="local-search moves per pose (0 = off)")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    if args.out is None:
        args.out = os.path.join(HERE, "docking_control_md2", f"anchors-{args.anchors}_refine-{args.refine_steps}")
    os.makedirs(args.out, exist_ok=True)

    lig_xyz, lig_res, rec = load_control()
    # Reference: crystal MD-2 CA coordinates, the same frame as the receptor.
    ref = lig_xyz
    ref_centroid = ref.mean(axis=0)
    ref_contacts = contact_set(ref, rec)
    rows = []  # (seed, rank, score, clashes, contacts, rmsd, centroid_err, interface_jaccard)
    for seed in args.seeds:
        poses = search(lig_xyz, rec, args.rotations, args.translations, seed, args.max_clash, args.top, args.anchors)
        if args.refine_steps > 0:
            rrng = np.random.default_rng(1000 + seed)
            for p in poses:
                p["pts"], (p["score"], p["clashes"], p["contacts"]) = refine(
                    p["pts"], rec, rrng, args.refine_steps, 10.0, 2.0, args.max_clash)
            poses.sort(key=lambda p: p["score"])
        for k, p in enumerate(poses, 1):
            rmsd = float(np.sqrt(((p["pts"] - ref) ** 2).sum(1).mean()))
            cerr = float(np.linalg.norm(p["pts"].mean(axis=0) - ref_centroid))
            pc = contact_set(p["pts"], rec)
            jac = len(pc & ref_contacts) / max(1, len(pc | ref_contacts))
            rows.append((seed, k, p["score"], p["clashes"], p["contacts"], rmsd, cerr, jac))
        top_rows = [r for r in rows if r[0] == seed]
        b = top_rows[0]
        print(f"seed {seed}: best-scoring pose score {b[2]:.1f}, RMSD {b[5]:.1f} A, "
              f"centroid error {b[6]:.1f} A, interface Jaccard {b[7]:.2f}", flush=True)

    with open(os.path.join(args.out, "control_poses.tsv"), "w") as fh:
        fh.write("seed\trank\tscore\tclashes_under_4A\tcontacts_4.5_8A\tca_rmsd_A\t"
                 "centroid_error_A\tinterface_jaccard\n")
        for r in rows:
            fh.write(f"{r[0]}\t{r[1]}\t{r[2]:.1f}\t{r[3]}\t{r[4]}\t{r[5]:.2f}\t{r[6]:.2f}\t{r[7]:.3f}\n")

    best_rows = [r for r in rows if r[1] == 1]
    site_hits = [r for r in best_rows if r[6] <= 15.0]
    pose_hits = [r for r in rows if r[5] <= SUCCESS_RMSD]
    jac_best = [round(r[7], 2) for r in best_rows]
    summary = (
        f"Control: MD-2 (3FXI chain C, {len(ref)} CA) docked to TLR4 (3FXI chain A, {len(rec)} CA), "
        f"same search as dock_v4_tlr4.py (anchors={args.anchors}, refine_steps={args.refine_steps}). Crystal interface: {len(ref_contacts)} TLR4 CA within 8 A of MD-2.\n"
        f"Seeds: {args.seeds}, top {args.top} poses each.\n"
        f"Pose success (CA RMSD <= {SUCCESS_RMSD} A): {len(pose_hits)} of {len(rows)} poses.\n"
        f"Site success (best pose centroid within 15 A of crystal MD-2 centroid): {len(site_hits)} of {len(best_rows)} seeds.\n"
        f"Best-pose centroid error per seed: {[round(r[6], 1) for r in best_rows]} A.\n"
        f"Best-pose interface Jaccard per seed: {jac_best}.\n"
        f"Best-pose RMSD per seed: {[round(r[5], 1) for r in best_rows]} A.\n"
    )
    with open(os.path.join(args.out, "control_summary.txt"), "w") as fh:
        fh.write(summary)
    print(summary)


if __name__ == "__main__":
    main()
