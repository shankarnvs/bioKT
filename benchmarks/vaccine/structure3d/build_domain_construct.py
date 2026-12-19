"""Whole-construct C-alpha model with confident domains taken from AlphaFold.

The fused construct is not predicted as one chain. Instead:

  - HBHA (construct residues 1-199) and every epitope are placed from their native AlphaFold v6 models.
    Within each run of residues with pLDDT >= 70, all pairwise C-alpha distances are kept as rigid restraints,
    so each confident run keeps its native internal geometry.
  - Linkers, PADRE, the His6 tag and low-confidence residues are free. They are restrained only by
    the chain bond (3.8 A), a clash term, and a weak i,i+2 spacing term.

The model is a C-alpha trace. Confident runs have their native internal geometry. The relative placement of
the runs is not determined by any data: it comes from the optimiser, and it is not validated against
experiment. Epitopes are assumed to keep their native conformation when fused, which is a hypothesis.

Usage (repository root; needs torch, e.g. the ML conda environment):
    python benchmarks/vaccine/structure3d/build_domain_construct.py
Outputs in benchmarks/vaccine/structure3d/domain_model/: construct_domain_model.pdb,
residues.tsv, model_report.tsv, segments.tsv
"""
import csv
import os
import sys
from pathlib import Path

import numpy as np
import torch

ROOT = Path(".")
CONSTRUCT = ROOT / "benchmarks/vaccine/results/MTBV8_construct.fasta"
EPITOPES = ROOT / "benchmarks/vaccine/results/epitope_locations.tsv"
LIB = ROOT / "benchmarks/vaccine/data/structures/library"
# Output folder and HBHA source can be overridden with environment variables (used to rebuild v1 with AlphaFold HBHA).
OUT = ROOT / os.environ.get("DOMAIN_OUT", "benchmarks/vaccine/structure3d/domain_model_esmfold_hbha")
# Default HBHA domain: ESMFold on HBHA alone (mean pLDDT 80.4, 92% >= 70). AlphaFold HBHA is the v1 source.
HBHA_PDB = ROOT / os.environ.get("HBHA_PDB", "benchmarks/vaccine/structure3d/esmfold_subsets/HBHA_1-199/construct_esmfold.pdb")

ACC = {"HBHA": "P9WIP9", "EspA": "P9WJE1", "Mpt63": "P9WIP1", "LprA": "P9WK55", "PPE18": "L7N675",
       "EsxA": "P9WNK7", "EsxB": "P9WNK5", "LppX": "P9WK65", "EspC": "P9WJD7"}
BOND, CLASH, CONF = 3.8, 4.0, 70.0
# From-scratch weights (v1: best run RMSD 0.07 A, 4 clashes at 3.7-3.8 A). Refinement from a saved model
# switches to clash 100 / rigid 100 with a lower learning rate (see main). Clash 100 with rigid 100 from a
# random start did not converge (v3: clash 509 at step 2500), so it is used only as a refinement stage.
W = dict(bond=100.0, clash=10.0, rigid=3.0, spacing=0.3)
SPACING_I2 = 6.5
STEPS = 4000
SEEDS = [0, 1, 2]
THREE = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN", "E": "GLU", "G": "GLY",
         "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO", "S": "SER",
         "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL"}


def read_fasta(path):
    seq = "".join(l.strip() for l in Path(path).read_text().splitlines() if not l.startswith(">"))
    return seq


def load_native(name, path=None):
    """Return {resnum: (aa, xyz, plddt)} for C-alpha atoms of an AlphaFold v6 model, plus the sequence."""
    res = {}
    seq = {}
    three_to_one = {v: k for k, v in THREE.items()}
    with open(path or (LIB / f"AF-{ACC[name]}-F1-model_v6.pdb"), encoding="utf-8") as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                num = int(line[22:26])
                aa = three_to_one.get(line[17:20].strip(), "X")
                res[num] = (aa, np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]),
                            float(line[60:66]))
    nums = sorted(res)
    return {n: res[n] for n in nums}


def locate_build_order(seq, epitopes):
    """Find each epitope in the construct, in build order HTL, CTL, B-cell, resolving repeats by order."""
    cursor = 0
    placed = []
    for cls in ("HTL", "CTL", "Bcell"):
        for pep, src, start in [(e["peptide"], e["source_protein"], int(e["start_1based"]))
                                for e in epitopes if e["class"] == cls]:
            pos = seq.find(pep, cursor)
            if pos < 0:
                raise SystemExit(f"epitope not found in build order: {pep}")
            placed.append(dict(cls=cls, peptide=pep, source=src, src_start=start, c_start=pos,
                               c_end=pos + len(pep)))
            cursor = pos + len(pep)
    return placed


def runs_of_confident(plddt_list):
    """Contiguous runs (start, end) of indices with pLDDT >= CONF."""
    runs, start = [], None
    for i, v in enumerate(plddt_list + [-1.0]):
        if v >= CONF and start is None:
            start = i
        if v < CONF and start is not None:
            runs.append((start, i))
            start = None
    return runs


def build_groups(seq, cursor_segments):
    """Rigid groups as lists of (construct_index, native_xyz, native_plddt, source_name, native_resnum)."""
    groups = []
    for seg in cursor_segments:
        native = seg["native"]
        resnums = sorted(native)
        pl = [native[r][2] for r in resnums]
        for a, b in runs_of_confident(pl):
            members = []
            for k in range(a, b):
                r = resnums[k]
                members.append(dict(c_idx=seg["c_start"] + (r - seg["src_start_native"]),
                                    xyz=native[r][1], plddt=native[r][2], source=seg["name"], resnum=r))
            groups.append(members)
    return groups


def main():
    # Use all logical cores (4 physical, 8 logical on this PC); override with TORCH_THREADS.
    torch.set_num_threads(int(os.environ.get("TORCH_THREADS", str(os.cpu_count() or 8))))
    print(f"torch threads {torch.get_num_threads()}", file=sys.stderr, flush=True)
    seq = read_fasta(CONSTRUCT)
    n = len(seq)
    epitopes = list(csv.DictReader(open(EPITOPES, encoding="utf-8"), delimiter="\t"))
    placed = locate_build_order(seq, epitopes)

    segments = []
    # HBHA is the N-terminal adjuvant, construct residues 1-199
    hbha = load_native("HBHA", HBHA_PDB)
    hbha_seq = "".join(hbha[k][0] for k in sorted(hbha))
    if seq[:len(hbha_seq)] != hbha_seq:
        raise SystemExit("construct N-terminus does not match AlphaFold HBHA sequence")
    segments.append(dict(name="HBHA", native=hbha, c_start=0, src_start_native=1))
    # Epitopes: one segment each, native residues from their source protein
    cache = {}
    for e in placed:
        if e["source"] not in cache:
            cache[e["source"]] = load_native(e["source"])
        native_all = cache[e["source"]]
        native = {r: native_all[r] for r in range(e["src_start"], e["src_start"] + (e["c_end"] - e["c_start"]))}
        # check native sequence matches the epitope text
        if "".join(native[r][0] for r in sorted(native)) != e["peptide"]:
            raise SystemExit(f"native residues do not match epitope {e['peptide']}")
        segments.append(dict(name=f"{e['cls']}:{e['peptide']}", native=native, c_start=e["c_start"],
                             src_start_native=e["src_start"]))

    groups = build_groups(seq, segments)
    rigid_idx = {m["c_idx"] for g in groups for m in g}
    plddt_per_res = np.zeros(n)
    source_per_res = [""] * n
    for seg in segments:
        for r, (aa, xyz, pl) in seg["native"].items():
            c = seg["c_start"] + (r - seg["src_start_native"])
            plddt_per_res[c] = pl
            source_per_res[c] = seg["name"]
    group_id = np.full(n, -1)
    for gi, g in enumerate(groups):
        for m in g:
            group_id[m["c_idx"]] = gi

    print(f"construct {n} residues; {len(groups)} confident runs; {len(rigid_idx)} residues rigid "
          f"({100 * len(rigid_idx) / n:.1f}%)", file=sys.stderr)

    # rigid pair restraints inside each group
    pairs_i, pairs_j, pairs_d = [], [], []
    for g in groups:
        for a in range(len(g)):
            for b in range(a + 1, len(g)):
                pairs_i.append(g[a]["c_idx"])
                pairs_j.append(g[b]["c_idx"])
                pairs_d.append(float(np.linalg.norm(g[a]["xyz"] - g[b]["xyz"])))
    pairs_i = torch.tensor(pairs_i, dtype=torch.long)
    pairs_j = torch.tensor(pairs_j, dtype=torch.long)
    pairs_d = torch.tensor(pairs_d, dtype=torch.float64)

    idx = torch.arange(n)
    nonneigh = torch.triu((idx[None, :] - idx[:, None]).abs() >= 3)
    # i,i+2 spacing for free residues only (confident runs are fixed by the rigid restraints)
    free2 = [i for i in range(n - 2) if i not in rigid_idx or (i + 2) not in rigid_idx]
    free2 = torch.tensor(free2, dtype=torch.long)

    def initial_coords(seed):
        g = np.random.default_rng(seed)
        x = np.zeros((n, 3))
        cur = np.zeros(3)
        i = 0
        while i < n:
            gi = group_id[i]
            if gi >= 0 and (i == 0 or group_id[i - 1] != gi):
                grp = sorted(groups[gi], key=lambda m: m["c_idx"])
                u = g.normal(size=3)
                u /= np.linalg.norm(u)
                start = cur + BOND * u if i > 0 else np.zeros(3)
                q, _ = np.linalg.qr(g.normal(size=(3, 3)))
                native0 = grp[0]["xyz"]
                for m in grp:
                    x[m["c_idx"]] = start + q @ (m["xyz"] - native0)
                i = grp[-1]["c_idx"] + 1
                cur = x[grp[-1]["c_idx"]]
                continue
            if gi >= 0:
                i += 1
                continue
            step = g.normal(size=3)
            step /= np.linalg.norm(step)
            cur = cur + BOND * step if i > 0 else np.zeros(3)
            x[i] = cur
            i += 1
        return x - x.mean(axis=0)

    def loss_fn(x):
        bonds = (x[1:] - x[:-1]).norm(dim=1)
        loss_bond = W["bond"] * ((bonds - BOND) ** 2).sum()
        d = torch.cdist(x, x)
        d_off = d[nonneigh]
        loss_clash = W["clash"] * (torch.relu(CLASH - d_off) ** 2).sum()
        if len(pairs_i):
            dr = (x[pairs_i] - x[pairs_j]).norm(dim=1)
            loss_rigid = W["rigid"] * ((dr - pairs_d) ** 2).sum()
        else:
            loss_rigid = torch.zeros((), dtype=torch.float64)
        d2 = (x[free2 + 2] - x[free2]).norm(dim=1)
        loss_sp = W["spacing"] * ((d2 - SPACING_I2) ** 2).sum()
        return loss_bond + loss_clash + loss_rigid + loss_sp, dict(
            bond=float(loss_bond), clash=float(loss_clash), rigid=float(loss_rigid), spacing=float(loss_sp))

    # Optional argument: a residues.tsv from an earlier run. Refines it with clash 100 / rigid 100, lr 0.01.
    refine_from = sys.argv[1] if len(sys.argv) > 1 else None
    if refine_from:
        W.update(clash=100.0, rigid=100.0)
        lr, steps = 0.01, 2000
        with open(refine_from, encoding="utf-8") as f:
            ref = np.array([[float(r["x"]), float(r["y"]), float(r["z"])] for r in csv.DictReader(f, delimiter="\t")])
        starts = [(0, ref)]
        print(f"refining from {refine_from}", file=sys.stderr, flush=True)
    else:
        lr, steps = 0.05, STEPS
        starts = [(s, initial_coords(s)) for s in SEEDS]
    best = None
    for seed, init in starts:
        x0 = torch.tensor(init, dtype=torch.float64, requires_grad=True)
        opt = torch.optim.Adam([x0], lr=lr)
        for step in range(steps):
            opt.zero_grad()
            loss, parts = loss_fn(x0)
            loss.backward()
            opt.step()
            if step % 500 == 0 or step == steps - 1:
                print(f"seed {seed} step {step}/{STEPS} loss {float(loss):.2f} {parts}", file=sys.stderr, flush=True)
        with torch.no_grad():
            loss, parts = loss_fn(x0)
        print(f"seed {seed}: loss {float(loss):.2f} {parts}", file=sys.stderr)
        if best is None or float(loss) < best[0]:
            best = (float(loss), x0.detach().numpy().copy(), seed, parts)
    _, coords, seed, parts = best
    coords -= coords.mean(axis=0)

    # ---- report
    OUT.mkdir(parents=True, exist_ok=True)
    bonds = np.linalg.norm(coords[1:] - coords[:-1], axis=1)
    dmat = np.linalg.norm(coords[:, None] - coords[None, :], axis=2)
    iu = np.triu_indices(n, k=3)
    clash_n = int((dmat[iu] < CLASH - 0.2).sum())
    rg = float(np.sqrt(((coords - coords.mean(axis=0)) ** 2).sum(axis=1).mean()))
    rigid_rmsd = []
    rigid_by_seg = {}
    for g in groups:
        ci = [m["c_idx"] for m in g]
        native = np.array([m["xyz"] for m in g])
        native = native - native.mean(axis=0)
        mod = coords[ci] - coords[ci].mean(axis=0)
        # Kabsch: rotation R minimising |mod @ R - native| (checked on a synthetic rotated copy: RMSD 0.0)
        u, _, vt = np.linalg.svd(mod.T @ native)
        dsign = np.sign(np.linalg.det(u @ vt))
        rot = u @ np.diag([1.0, 1.0, dsign]) @ vt
        fitted = mod @ rot
        r = float(np.sqrt(((fitted - native) ** 2).sum(axis=1).mean()))
        rigid_rmsd.append(r)
        rigid_by_seg.setdefault(g[0]["source"], []).append(r)
    with open(OUT / "residues.tsv", "w", encoding="utf-8") as f:
        f.write("construct_pos\taa\tsegment\tsource_plddt\trigid_group\tx\ty\tz\n")
        for i in range(n):
            f.write(f"{i + 1}\t{seq[i]}\t{source_per_res[i] or 'linker_or_tag'}\t{plddt_per_res[i]:.2f}\t"
                    f"{group_id[i]}\t{coords[i, 0]:.3f}\t{coords[i, 1]:.3f}\t{coords[i, 2]:.3f}\n")
    with open(OUT / "construct_domain_model.pdb", "w", encoding="utf-8") as f:
        f.write("REMARK  BioKt C-alpha model of MTBV8 with AlphaFold confident domains (not an atomic structure)\n")
        f.write("REMARK  B-factor column = source AlphaFold pLDDT (0 for linkers and tags)\n")
        for i in range(n):
            f.write("ATOM  {s:5d}  CA  {r:>3s} A{q:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{o:6.2f}{b:6.2f}           C\n"
                    .format(s=i + 1, r=THREE[seq[i]], q=i + 1, x=coords[i, 0], y=coords[i, 1], z=coords[i, 2],
                            o=1.0, b=plddt_per_res[i]))
        f.write("END\n")
    with open(OUT / "segments.tsv", "w", encoding="utf-8") as f:
        f.write("segment\tconstruct_start\tconstruct_end\tmean_source_plddt\tresidues_in_confident_runs\t"
                "rigid_fit_rmsd_A\n")
        for seg in segments:
            cs = seg["c_start"]
            ce = cs + len(seg["native"]) - 1
            pl = [v[2] for v in seg["native"].values()]
            in_runs = sum(1 for i in range(cs, ce + 1) if i in rigid_idx)
            rm = rigid_by_seg.get(seg["name"])
            rm_txt = f"{np.mean(rm):.3f}" if rm else "-"
            f.write(f"{seg['name']}\t{cs + 1}\t{ce + 1}\t{np.mean(pl):.1f}\t{in_runs}\t{rm_txt}\n")
    with open(OUT / "model_report.tsv", "w", encoding="utf-8") as f:
        f.write("metric\tvalue\n")
        rows = [
            ("residues", n),
            ("confident_runs", len(groups)),
            ("residues_in_confident_runs", len(rigid_idx)),
            ("fraction_residues_in_confident_runs", round(len(rigid_idx) / n, 3)),
            ("ca_ca_bond_mean_A", round(float(bonds.mean()), 3)),
            ("ca_ca_bond_max_dev_A", round(float(np.abs(bonds - BOND).max()), 3)),
            ("nonneighbour_pairs_under_3.8A", clash_n),
            ("radius_of_gyration_A", round(rg, 2)),
            ("confident_run_rigid_fit_rmsd_mean_A", round(float(np.mean(rigid_rmsd)), 3)),
            ("confident_run_rigid_fit_rmsd_max_A", round(float(np.max(rigid_rmsd)), 3)),
            ("selected_seed", seed),
            ("final_loss", round(best[0], 2)),
        ]
        for k, v in rows:
            f.write(f"{k}\t{v}\n")
    print(f"wrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
