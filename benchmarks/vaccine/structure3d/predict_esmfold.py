"""Fold the MTBV8 construct with ESMFold on CPU and write a PDB file.

Loads the ESMFold weights from the PyTorch hub cache (see ESMFOLD_DOWNLOAD.md), predicts the structure,
and writes the model with per-residue pLDDT in the B-factor column.

Usage (repository root, ML conda environment):
    python benchmarks/vaccine/structure3d/predict_esmfold.py benchmarks/vaccine/results/MTBV8_construct.fasta benchmarks/vaccine/structure3d

Outputs in the output directory: construct_esmfold.pdb, construct_esmfold_summary.tsv
"""
import sys
import time
from pathlib import Path

import torch
import esm


def read_fasta(path):
    lines = Path(path).read_text().splitlines()
    return "".join(line.strip() for line in lines if not line.startswith(">")).upper()


def main():
    fasta, out_dir = Path(sys.argv[1]), Path(sys.argv[2])
    out_dir.mkdir(parents=True, exist_ok=True)
    sequence = read_fasta(fasta)
    print(f"sequence length {len(sequence)}", flush=True)

    torch.set_num_threads(max(1, torch.get_num_threads()))
    t0 = time.time()
    model = esm.pretrained.esmfold_v1()
    model = model.eval()
    model.set_chunk_size(128)  # lower memory use on CPU
    print(f"model loaded in {time.time() - t0:.0f}s", flush=True)

    t1 = time.time()
    with torch.no_grad():
        pdb_text = model.infer_pdb(sequence)
    print(f"prediction took {time.time() - t1:.0f}s", flush=True)

    pdb_path = out_dir / "construct_esmfold.pdb"
    pdb_path.write_text(pdb_text)

    plddt = []
    for line in pdb_text.splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            plddt.append(float(line[60:66]))
    mean = sum(plddt) / len(plddt)
    summary = out_dir / "construct_esmfold_summary.tsv"
    summary.write_text(
        "metric\tvalue\n"
        f"residues\t{len(sequence)}\n"
        f"ca_atoms\t{len(plddt)}\n"
        f"mean_plddt\t{mean:.2f}\n"
        f"plddt_ge_70_fraction\t{sum(v >= 70 for v in plddt) / len(plddt):.3f}\n"
        f"plddt_ge_90_fraction\t{sum(v >= 90 for v in plddt) / len(plddt):.3f}\n"
    )
    print(summary.read_text(), flush=True)
    print(f"wrote {pdb_path}", flush=True)


if __name__ == "__main__":
    main()
