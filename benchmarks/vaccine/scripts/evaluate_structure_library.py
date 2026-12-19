"""Test the 3D model library: BioKt geometry checks and the Kotlin sequence-to-structure head.

For each model in benchmarks/vaccine/data/structures/library (see build_structure_library.py):
  1. Reference labels come from the model's own CA coordinates, using the training label definitions
     (prepare_structure_dataset.py): secondary structure from CA pseudo-torsions, contact number within 10 A / 30.
  2. BioKt (Kotlin) runs its backbone validation on the same PDB file, and the ESM-2 + head predictor on the
     sequence. The Java driver in scratchpad writes both results to TSV files.
  3. Python scores the predictions against the reference labels on residues with pLDDT >= 70, as in training.

Outputs:
    benchmarks/vaccine/results/structure/library_eval.tsv        per model: length, Q3, CN correlation, backbone checks
    benchmarks/vaccine/results/structure/library_per_residue.tsv per residue predictions and labels

Usage (repository root), with the BioKt classes compiled (see the Java driver arguments below):
    python benchmarks/vaccine/scripts/evaluate_structure_library.py <driver_classpath> <scratch_dir>
"""
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from prepare_structure_dataset import PLDDT_MIN, contact_number, parse_ca, ss_labels  # noqa: E402

LIBRARY = Path("benchmarks/vaccine/data/structures/library")
MANIFEST = LIBRARY / "library_manifest.tsv"
RESULTS = Path("benchmarks/vaccine/results/structure")
DRIVER = "LibraryEvalDriver"


def main():
    classpath, scratch = sys.argv[1], Path(sys.argv[2])
    scratch.mkdir(parents=True, exist_ok=True)
    manifest = [l.split("\t") for l in MANIFEST.read_text(encoding="utf-8").strip().splitlines()[1:]]

    models = []
    seq_lines = ["uid\tsequence\tpdb"]
    for row in manifest:
        acc, name, pdb = row[0], row[1], Path(row[6])
        seq, coords, plddt = parse_ca(pdb)
        labels = ss_labels(coords)
        cn = contact_number(coords)
        models.append({"acc": acc, "name": name, "seq": seq, "coords": coords, "plddt": plddt,
                       "labels": labels, "cn": cn, "pdb": pdb})
        seq_lines.append(f"{acc}\t{seq}\t{pdb.as_posix()}")
    seq_file = scratch / "library_sequences.tsv"
    seq_file.write_text("\n".join(seq_lines) + "\n", encoding="utf-8")

    # JDK 17 executable. Set JAVA_BIN to its full path if `java` on PATH is a different version.
    java = os.environ.get("JAVA_BIN", "java")
    subprocess.run([java, "-cp", classpath, DRIVER, str(seq_file.resolve()), str(scratch.resolve())],
                   check=True)

    preds = {}
    for line in (scratch / "library_predictions.tsv").read_text(encoding="utf-8").splitlines()[1:]:
        uid, resi, ss, pc, ph, pe, cn = line.split("\t")
        preds.setdefault(uid, []).append((ss, float(pc), float(ph), float(pe), float(cn)))
    backbone = {}
    for line in (scratch / "library_backbone.tsv").read_text(encoding="utf-8").splitlines()[1:]:
        uid, n_res, missing, outliers, max_z = line.split("\t")
        backbone[uid] = (int(n_res), int(missing), int(outliers), float(max_z))

    RESULTS.mkdir(parents=True, exist_ok=True)
    eval_rows = ["accession\tname\tlength\tconfident_residues\tq3\tcontact_number_corr\tcontact_number_mae"
                 "\tbackbone_residues\tmissing_atoms\tbond_outliers_4sigma\tmax_abs_bond_z"]
    per_res = ["accession\tresidue\taa\tplddt\tlabel_ss\tpred_ss\tp_coil\tp_helix\tp_strand\tlabel_cn\tpred_cn"]
    all_true, all_pred, all_cn_true, all_cn_pred = [], [], [], []
    labels_str = {0: "C", 1: "H", 2: "E"}  # training label order: coil, helix, strand
    for m in models:
        p = preds[m["acc"]]
        assert len(p) == len(m["seq"]), (m["acc"], len(p), len(m["seq"]))
        confident = m["plddt"] >= PLDDT_MIN
        pred_ss = np.array([labels_str_rev(x[0]) for x in p])
        ss_true = m["labels"]
        q3 = float((pred_ss[confident] == ss_true[confident]).mean())
        pred_cn = np.array([x[4] for x in p])
        cn_true = m["cn"] * 30  # training target is CA count / 30; compare in CA counts
        corr = float(np.corrcoef(cn_true[confident], pred_cn[confident])[0, 1])
        mae = float(np.abs(cn_true[confident] - pred_cn[confident]).mean())
        nres, missing, outliers, max_z = backbone[m["acc"]]
        eval_rows.append(f"{m['acc']}\t{m['name']}\t{len(m['seq'])}\t{int(confident.sum())}\t{q3:.4f}\t{corr:.4f}"
                         f"\t{mae:.3f}\t{nres}\t{missing}\t{outliers}\t{max_z:.2f}")
        for i, aa in enumerate(m["seq"]):
            ss, pc, ph, pe, cn_hat = p[i]
            per_res.append(f"{m['acc']}\t{i + 1}\t{aa}\t{m['plddt'][i]:.2f}\t{labels_str[int(ss_true[i])]}\t{ss}"
                           f"\t{pc:.4f}\t{ph:.4f}\t{pe:.4f}\t{cn_true[i]:.3f}\t{cn_hat:.3f}")
        all_true.append(ss_true[confident]); all_pred.append(pred_ss[confident])
        all_cn_true.append(cn_true[confident]); all_cn_pred.append(pred_cn[confident])
        print(eval_rows[-1], flush=True)

    t = np.concatenate(all_true); q = np.concatenate(all_pred)
    ct = np.concatenate(all_cn_true); cp = np.concatenate(all_cn_pred)
    eval_rows.append(f"ALL\t-\t-\t{len(t)}\t{float((t == q).mean()):.4f}\t{float(np.corrcoef(ct, cp)[0, 1]):.4f}"
                     f"\t{float(np.abs(ct - cp).mean()):.3f}\t-\t-\t-\t-")
    (RESULTS / "library_eval.tsv").write_text("\n".join(eval_rows) + "\n", encoding="utf-8")
    (RESULTS / "library_per_residue.tsv").write_text("\n".join(per_res) + "\n", encoding="utf-8")
    print("\n".join(eval_rows))


def labels_str_rev(s):
    return {"C": 0, "H": 1, "E": 2}[s]


if __name__ == "__main__":
    main()
