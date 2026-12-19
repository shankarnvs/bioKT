"""CA-only rigid docking with a smooth energy, more sampling, and local refinement.

Builds on dock_v4_tlr4.py (I/O, anchors, rotations) and dock_control_md2.py (control).

Energy (lower is better), summed over ligand-receptor CA pairs, no side chains:
  - repulsion:   100 * max(0, 4.0 - d)^2                       (steep wall below 4 A; an
                 overlap costs more than the well can gain)
  - attraction: -exp(-((d - 6.0) / 1.5)^2)                      (soft well centred on 6 A)
The attraction has no cutoff, so the score changes smoothly with position and orientation,
which local refinement needs. This is a CA-level heuristic, not a calibrated force field.

Sampling: random rotations (seeded) x anchors. Coarse scoring on every third atom,
then the top poses are rescored at full resolution, locally refined, and deduplicated.
Scoring is chunked so the pose batch size stays bounded in memory.

Usage (system Python with numpy):
  python dock_search.py control --seeds 1 2 3 [--rotations 3000] [--anchors 300] [--refine 2000]
  python dock_search.py v4 [--md2] --seeds 1 2 3 [--rotations ...] [--anchors ...] [--refine ...]
"""
import argparse
import os

import numpy as np

import dock_v4_tlr4 as d
import dock_control_md2 as c

HERE = os.path.dirname(os.path.abspath(__file__))
REP_CUT, REP_K = 4.0, 100.0
WELL_CENTRE, WELL_WIDTH = 6.0, 1.5
CHUNK = 256  # poses per scoring batch


SCORE = "contact"  # "contact" (dock_v4_tlr4 score, default) or "smooth" (soft energy, failed control)


def energy_batch(lig_poses, rec):
    """lig_poses: (P, L, 3). Returns score (P,) and CA pairs under 4 A (P,). Lower is better.

    "contact": -(CA pairs 4.5-8 A) + 20 * (CA pairs under 4 A), the dock_v4_tlr4 score.
    "smooth":  soft energy described in the module docstring.
    """
    out_e = np.empty(lig_poses.shape[0])
    out_c = np.empty(lig_poses.shape[0], dtype=int)
    for s in range(0, lig_poses.shape[0], CHUNK):
        block = lig_poses[s:s + CHUNK]
        dist = d.pair_dist(block, rec[None].repeat(block.shape[0], 0))
        clash = dist < REP_CUT
        if SCORE == "contact":
            contacts = ((dist >= 4.5) & (dist <= 8.0)).sum(axis=(1, 2))
            out_e[s:s + CHUNK] = -contacts + 20.0 * clash.sum(axis=(1, 2))
        else:
            rep = REP_K * np.clip(REP_CUT - dist, 0.0, None) ** 2
            att = -np.exp(-((dist - WELL_CENTRE) / WELL_WIDTH) ** 2)
            out_e[s:s + CHUNK] = (rep + att).sum(axis=(1, 2))
        out_c[s:s + CHUNK] = clash.sum(axis=(1, 2))
    return out_e, out_c


def refine(pts, rec, rng, steps, rot_deg, trans_a, max_clash):
    """Accept-if-better local search over rigid moves about the centroid."""
    cur = pts.copy()
    e0, c0 = energy_batch(cur[None], rec)
    best = float(e0[0])
    for _ in range(steps):
        cen = cur.mean(axis=0)
        R = c.small_rotation(rng, rot_deg)
        t = rng.normal(size=3) * trans_a / np.sqrt(3)
        trial = (cur - cen) @ R.T + cen + t
        e, cl = energy_batch(trial[None], rec)
        if int(cl[0]) <= max_clash and float(e[0]) < best:
            cur, best = trial, float(e[0])
    return cur, best


def search(lig_xyz, rec, rotations, n_anchors, seed, max_clash, top, refine_steps, anchors="all"):
    rng = np.random.default_rng(seed)
    lig = lig_xyz - lig_xyz.mean(axis=0)
    lig_s, rec_s = lig[::3], rec[::3]
    R = d.random_rotations(rotations, rng)
    anchor_pts, normals = d.surface_points(rec_s, n_anchors, rng, anchors)
    offset = 8.0

    cand = []
    for a, nrm in zip(anchor_pts, normals):
        centre = a + nrm * offset
        lig_rot = np.einsum("rij,lj->rli", R, lig_s) + centre
        e, _ = energy_batch(lig_rot, rec_s)
        for r_idx in np.argsort(e)[:5]:
            cand.append((float(e[r_idx]), int(r_idx), centre))
    cand.sort(key=lambda x: x[0])
    cand = cand[:300]

    # Rank the coarse candidates again at full resolution before choosing poses.
    full = []
    for _, r_idx, centre in cand:
        pts = lig @ R[r_idx].T + centre
        e, cl = energy_batch(pts[None], rec)
        if int(cl[0]) <= max_clash:
            full.append((float(e[0]), int(cl[0]), centre, pts))
    full.sort(key=lambda x: x[0])
    final = []
    for e_val, cl_val, centre, pts in full:
        if any(np.linalg.norm(centre - f["centre"]) < 10.0 for f in final):
            continue
        final.append(dict(pts=pts, centre=centre, energy=e_val, clashes=cl_val))
        if len(final) == top:
            break
    rrng = np.random.default_rng(1000 + seed)
    for f in final:
        if refine_steps > 0:
            f["pts"], f["energy"] = refine(f["pts"], rec, rrng, refine_steps, 10.0, 2.0, max_clash)
        f["clashes"] = int(energy_batch(f["pts"][None], rec)[1][0])
    final.sort(key=lambda f: f["energy"])
    return final


def run_control(args):
    lig_xyz, lig_res, rec = c.load_control()
    ref_centroid = lig_xyz.mean(axis=0)
    ref_contacts = c.contact_set(lig_xyz, rec)
    out = os.path.join(HERE, "docking_search", "control", args.tag)
    os.makedirs(out, exist_ok=True)
    rows = []
    for seed in args.seeds:
        poses = search(lig_xyz, rec, args.rotations, args.anchors, seed, args.max_clash, args.top,
                       args.refine, args.anchor_mode)
        for k, p in enumerate(poses, 1):
            rmsd = float(np.sqrt(((p["pts"] - lig_xyz) ** 2).sum(1).mean()))
            cerr = float(np.linalg.norm(p["pts"].mean(axis=0) - ref_centroid))
            pc = c.contact_set(p["pts"], rec)
            jac = len(pc & ref_contacts) / max(1, len(pc | ref_contacts))
            rows.append((seed, k, p["energy"], p["clashes"], rmsd, cerr, jac))
        mine = [r for r in rows if r[0] == seed]
        if not mine:
            print(f"seed {seed}: no clash-free pose found (max_clash={args.max_clash})", flush=True)
            continue
        b = mine[0]
        print(f"seed {seed}: best energy {b[2]:.1f}, RMSD {b[4]:.1f} A, centroid error {b[5]:.1f} A, "
              f"Jaccard {b[6]:.2f}", flush=True)
    with open(os.path.join(out, "control_poses.tsv"), "w") as fh:
        fh.write("seed\trank\tenergy\tclashes_under_4A\tca_rmsd_A\tcentroid_error_A\tinterface_jaccard\n")
        for r in rows:
            fh.write(f"{r[0]}\t{r[1]}\t{r[2]:.2f}\t{r[3]}\t{r[4]:.2f}\t{r[5]:.2f}\t{r[6]:.3f}\n")
    best = [r for r in rows if r[1] == 1]
    print(f"site (centroid <=15 A) for best pose: {sum(r[5] <= 15 for r in best)} of {len(best)} seeds")
    print(f"pose (RMSD <=5 A) among all poses: {sum(r[4] <= 5 for r in rows)} of {len(rows)}")


def run_v4(args):
    lig_xyz = d.read_v4()[0]
    rec, rec_lab, info = d.load_receptor(args.md2)
    tag = f"{'md2' if args.md2 else 'tlr4_only'}_{args.tag}"
    out = os.path.join(HERE, "docking_search", "v4", tag)
    os.makedirs(out, exist_ok=True)
    rows = []
    for seed in args.seeds:
        poses = search(lig_xyz, rec, args.rotations, args.anchors, seed, args.max_clash, args.top,
                       args.refine, args.anchor_mode)
        for k, p in enumerate(poses, 1):
            cen = p["pts"].mean(axis=0)
            rows.append((seed, k, p["energy"], p["clashes"], cen))
        mine = [r for r in rows if r[0] == seed]
        if not mine:
            print(f"seed {seed}: no clash-free pose found", flush=True)
            continue
        b = mine[0]
        print(f"seed {seed}: best energy {b[2]:.1f}, centroid {np.round(b[4], 1).tolist()}", flush=True)
    with open(os.path.join(out, "poses.tsv"), "w") as fh:
        fh.write("seed\trank\tenergy\tclashes_under_4A\tcx\tcy\tcz\n")
        for r in rows:
            fh.write(f"{r[0]}\t{r[1]}\t{r[2]:.2f}\t{r[3]}\t{r[4][0]:.2f}\t{r[4][1]:.2f}\t{r[4][2]:.2f}\n")
    best = [r for r in rows if r[1] == 1]
    cents = np.array([r[4] for r in best])
    spread = float(np.linalg.norm(cents[:, None] - cents[None], axis=-1).max()) if len(cents) > 1 else 0.0
    print(f"max centroid spread across seeds (best poses): {spread:.1f} A")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("target", choices=["control", "v4"])
    ap.add_argument("--md2", action="store_true")
    ap.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3])
    ap.add_argument("--rotations", type=int, default=3000)
    ap.add_argument("--anchors", type=int, default=300, help="anchor points sampled per seed")
    ap.add_argument("--anchor-mode", choices=["outer", "all"], default="all")
    ap.add_argument("--refine", type=int, default=2000, help="local moves per top pose (0 = off)")
    ap.add_argument("--top", type=int, default=10)
    ap.add_argument("--max-clash", type=int, default=15)
    ap.add_argument("--tag", default="r3000_a300_ref2000")
    ap.add_argument("--score", choices=["contact", "smooth"], default="contact")
    args = ap.parse_args()
    global SCORE
    SCORE = args.score
    if args.target == "control":
        run_control(args)
    else:
        run_v4(args)


if __name__ == "__main__":
    main()
