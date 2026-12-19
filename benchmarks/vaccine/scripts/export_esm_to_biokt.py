"""Export ESM-2 (t6, 8M) and the selected sequence-to-structure head to plain binary weight files for BioKt.

BioKt has no ML runtime, so the forward passes are written in Kotlin (biokt/structure/Esm2Encoder.kt and
biokt/structure/Seq2StructNetwork.kt). This script writes the weights they read, and a reference output for
one short test protein that the Kotlin unit test checks against.

Binary format (little-endian):
    magic  "BKTW" (4 bytes), version int32 = 1, tensor count int32
    per tensor: name length int32, name (utf-8), ndim int32, dims int32 x ndim, float32 data (row-major)

Outputs:
    biokt/structure/weights/esm2_t6_8m.bin
    biokt/structure/weights/seq2struct_esm_cnn_bilstm.bin
    biokt/src/test/resources/esm_embedding_parity.tsv   ESM-2 residue embeddings (40 x 320) for the parity test
    biokt/src/test/resources/seq2struct_parity.tsv      head outputs for the same residues

Usage (repository root):
    python benchmarks/vaccine/scripts/export_esm_to_biokt.py
"""
import struct
import sys
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).parent))
import train_sequence_to_structure as s2  # noqa: E402
from train_sequence_to_structure_esm import EsmCnnBiLSTM  # noqa: E402

CACHE = Path("benchmarks/vaccine/data/esm/hub").resolve()
MODEL = "facebook/esm2_t6_8M_UR50D"
DERIVED = Path("benchmarks/vaccine/data/structures/derived")
HEAD_WEIGHTS = DERIVED / "seq2struct_esm_selected.pt"
OUT_DIR = Path("biokt/structure/weights")
PARITY_EMBEDDING = Path("biokt/src/test/resources/esm_embedding_parity.tsv")  # ESM output, one row per residue
PARITY_HEAD = Path("biokt/src/test/resources/seq2struct_parity.tsv")  # head output for the same residues
REF_RESIDUES = 40
CLASS_NAMES = ["coil", "helix", "strand"]  # training label order, see prepare_structure_dataset.py


def write_bin(path, tensors):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as f:
        f.write(b"BKTW")
        f.write(struct.pack("<ii", 1, len(tensors)))
        for name, arr in tensors.items():
            arr = np.ascontiguousarray(arr, dtype="<f4")
            raw = name.encode("utf-8")
            f.write(struct.pack("<i", len(raw)))
            f.write(raw)
            f.write(struct.pack("<i", arr.ndim))
            f.write(struct.pack(f"<{arr.ndim}i", *arr.shape))
            f.write(arr.tobytes())
    print(f"wrote {path} ({path.stat().st_size / 1e6:.1f} MB, {len(tensors)} tensors)")


def main():
    import os
    os.environ["HF_HUB_OFFLINE"] = "1"
    from transformers import AutoModel, AutoTokenizer

    tok = AutoTokenizer.from_pretrained(MODEL, cache_dir=CACHE, local_files_only=True)
    esm = AutoModel.from_pretrained(MODEL, cache_dir=CACHE, local_files_only=True).eval()
    cfg = esm.config
    print("ESM config: layers", cfg.num_hidden_layers, "hidden", cfg.hidden_size,
          "heads", cfg.num_attention_heads, "intermediate", cfg.intermediate_size,
          "eps", cfg.layer_norm_eps, "token_dropout", cfg.token_dropout)

    esm_tensors = {k: v.detach().float().numpy() for k, v in esm.state_dict().items()
                   if "contact_head" not in k and "pooler" not in k}
    write_bin(OUT_DIR / "esm2_t6_8m.bin", esm_tensors)

    head = EsmCnnBiLSTM().eval()
    head.load_state_dict(torch.load(HEAD_WEIGHTS, map_location="cpu"))
    head_tensors = {k: v.detach().float().numpy() for k, v in head.state_dict().items()}
    write_bin(OUT_DIR / "seq2struct_esm_cnn_bilstm.bin", head_tensors)

    # Reference output for one short test protein.
    rows = [r for r in s2.load() if r["split"] == "test" and len(r["seq"]) >= REF_RESIDUES]
    row = min(rows, key=lambda r: len(r["seq"]))
    seq = row["seq"][:REF_RESIDUES]
    enc = tok(seq, return_tensors="pt")
    with torch.no_grad():
        hidden = esm(**enc).last_hidden_state[0][1:-1]  # drop CLS and EOS
        x = hidden.unsqueeze(0)
        pad = torch.zeros(1, len(seq), dtype=torch.bool)
        logits, cn = head(x, pad)
        probs = torch.softmax(logits[0], dim=-1)
    # Parity fixtures for the Kotlin tests (read from src/test/resources, as the other BioKt parity tests do).
    emb = hidden.numpy()
    np.savetxt(PARITY_EMBEDDING, emb, fmt="%.8g", delimiter="\t")
    probs_np = probs.numpy()
    cn_np = cn[0].numpy() * 30
    with open(PARITY_HEAD, "w", encoding="utf-8") as f:
        f.write(f"# sequence={seq}\n")
        f.write("residue\taa\tp_coil\tp_helix\tp_strand\tcontact_number\n")
        for i, aa in enumerate(seq):
            f.write(f"{i}\t{aa}\t{probs_np[i, 0]:.8g}\t{probs_np[i, 1]:.8g}\t{probs_np[i, 2]:.8g}\t{cn_np[i]:.8g}\n")
    print("sequence", seq, "source", row["uid"])
    print("wrote", PARITY_EMBEDDING, "and", PARITY_HEAD)


if __name__ == "__main__":
    main()
