"""Per-residue ESM-2 (t6, 8M parameters) embeddings for the structure dataset.

Model: facebook/esm2_t6_8M_UR50D, loaded offline from the Hugging Face cache in data/esm/hub.
Input: data/structures/derived/structure_dataset.npz (same proteins and order as the structure model).
Output: data/structures/derived/esm2_t6_residue.npz, one array per protein uid, shape (length, 320),
        float16. The special tokens added by the tokenizer are removed, so row i is residue i.

Usage (repository root):
    python benchmarks/vaccine/scripts/compute_esm_residue_embeddings.py
"""
import os
from pathlib import Path

import numpy as np
import torch

CACHE = Path("benchmarks/vaccine/data/esm/hub").resolve()
MODEL = "facebook/esm2_t6_8M_UR50D"
INPUT = Path("benchmarks/vaccine/data/structures/derived/structure_dataset.npz")
OUTPUT = Path("benchmarks/vaccine/data/structures/derived/esm2_t6_residue.npz")
MAX_RESIDUES = 1022  # ESM-2 context limit


def main():
    os.environ["HF_HUB_OFFLINE"] = "1"
    os.environ["HF_HOME"] = str(CACHE.parent)
    os.environ["HF_HUB_CACHE"] = str(CACHE)
    from transformers import AutoModel, AutoTokenizer

    tok = AutoTokenizer.from_pretrained(MODEL, cache_dir=CACHE, local_files_only=True)
    model = AutoModel.from_pretrained(MODEL, cache_dir=CACHE, local_files_only=True).eval()
    torch.set_num_threads(max(1, os.cpu_count() or 1))

    data = np.load(INPUT, allow_pickle=True)
    uids, seqs = data["uid"], data["seq"]
    out, skipped = {}, []
    with torch.no_grad():
        for i, (uid, seq) in enumerate(zip(uids, seqs)):
            seq = str(seq)
            if len(seq) > MAX_RESIDUES:
                skipped.append(str(uid))
                continue
            enc = tok(seq, return_tensors="pt")
            hidden = model(**enc).last_hidden_state[0]  # (len + 2, 320) including CLS and EOS
            emb = hidden[1:-1].numpy().astype(np.float16)
            assert emb.shape[0] == len(seq), (uid, emb.shape, len(seq))
            out[str(uid)] = emb
            if (i + 1) % 500 == 0:
                print(f"{i + 1}/{len(uids)} proteins", flush=True)

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    np.savez(OUTPUT, **out)
    print(f"wrote {len(out)} proteins to {OUTPUT}; skipped {len(skipped)} longer than {MAX_RESIDUES}")


if __name__ == "__main__":
    main()
