"""Sequence-to-structure predictor: per-residue secondary structure and contact number from sequence alone.

Trained on AlphaFold v6 models (prepare_structure_dataset.py). Two heads on a transformer encoder:
  - secondary structure, 3 classes (coil, helix, strand), from CA pseudo-torsions; cross-entropy on
    residues with pLDDT >= 70
  - contact number (CA within 10 A, divided by 30); MSE on the same residues

Model selection uses the validation split only (best epoch). The test split and the nine vaccine
components (test_vaccine) are scored once at the end.

Baseline: for each amino acid, predict the most frequent secondary-structure class seen in training.
This shows how much of the score comes from residue identity alone.

Outputs: results/structure/seq2struct_eval.tsv, model weights data/structures/derived/seq2struct.pt

Usage (repository root):
    python benchmarks/vaccine/scripts/train_sequence_to_structure.py
"""
import sys
from pathlib import Path

import numpy as np
import torch
import torch.nn as nn

STRUCT = Path("benchmarks/vaccine/data/structures/derived")
RESULTS = Path("benchmarks/vaccine/results/structure")
AA = "ACDEFGHIKLMNPQRSTVWY"
IDX = {a: i + 1 for i, a in enumerate(AA)}
MAXLEN = 600
EPOCHS = 12
BATCH = 16
SEED = 0
torch.manual_seed(SEED)
np.random.seed(SEED)


def load():
    # Each NpzFile lookup re-reads the whole array, so read every array once before the loop.
    d = np.load(STRUCT / "structure_dataset.npz", allow_pickle=True)
    uid, seq, split = d["uid"], d["seq"], d["split"]
    ss, cn, mask = d["ss"], d["cn"], d["mask"]
    rows = []
    for i in range(len(uid)):
        rows.append({"uid": str(uid[i]), "seq": str(seq[i]), "split": str(split[i]),
                     "ss": ss[i], "cn": cn[i], "mask": mask[i]})
    return rows


def batchify(items):
    n = len(items)
    L = max(len(r["seq"]) for r in items)
    x = torch.zeros(n, L, dtype=torch.long)
    ss = torch.full((n, L), -100, dtype=torch.long)
    cn = torch.zeros(n, L)
    cm = torch.zeros(n, L)
    pad = torch.ones(n, L, dtype=torch.bool)
    for i, r in enumerate(items):
        l = len(r["seq"])
        x[i, :l] = torch.tensor([IDX.get(a, 0) for a in r["seq"]])
        conf = r["mask"] > 0
        target = np.where(conf, r["ss"], -100)
        ss[i, :l] = torch.tensor(target)
        cn[i, :l] = torch.tensor(r["cn"])
        cm[i, :l] = torch.tensor(r["mask"])
        pad[i, :l] = False
    return x, ss, cn, cm, pad


class SeqToStruct(nn.Module):
    def __init__(self, d=96, heads=4, layers=3, dropout=0.1):
        super().__init__()
        self.emb = nn.Embedding(len(AA) + 1, d, padding_idx=0)
        self.pos = nn.Embedding(MAXLEN, d)
        layer = nn.TransformerEncoderLayer(d_model=d, nhead=heads, dim_feedforward=2 * d,
                                           dropout=dropout, batch_first=True)
        self.enc = nn.TransformerEncoder(layer, num_layers=layers)
        self.ss_head = nn.Linear(d, 3)
        self.cn_head = nn.Linear(d, 1)

    def forward(self, x, pad):
        h = self.emb(x) + self.pos(torch.arange(x.shape[1]))[None]
        h = self.enc(h, src_key_padding_mask=pad)
        return self.ss_head(h), self.cn_head(h).squeeze(-1)


def run_epoch(model, data, opt=None):
    model.train(opt is not None)
    total = 0.0
    order = np.random.permutation(len(data)) if opt is not None else np.arange(len(data))
    ce = nn.CrossEntropyLoss(ignore_index=-100)
    mse = nn.MSELoss(reduction="none")
    for i in range(0, len(order), BATCH):
        items = [data[j] for j in order[i:i + BATCH]]
        x, ss, cn, cm, pad = batchify(items)
        logits, pred_cn = model(x, pad)
        loss_ss = ce(logits.reshape(-1, 3), ss.reshape(-1))
        loss_cn = (mse(pred_cn, cn) * cm).sum() / cm.sum().clamp(min=1)
        loss = loss_ss + loss_cn
        if opt is not None:
            opt.zero_grad()
            loss.backward()
            opt.step()
        total += float(loss) * len(items)
    return total / max(len(data), 1)


def evaluate(model, data):
    model.eval()
    correct = count = 0
    cn_true, cn_pred = [], []
    preds = {}
    with torch.no_grad():
        for i in range(0, len(data), BATCH):
            items = data[i:i + BATCH]
            x, ss, cn, cm, pad = batchify(items)
            logits, pred_cn = model(x, pad)
            p = logits.argmax(-1)
            mask = ss != -100
            correct += int((p[mask] == ss[mask]).sum())
            count += int(mask.sum())
            cn_true.append(cn[cm > 0].numpy())
            cn_pred.append(pred_cn[cm > 0].numpy())
    cn_true = np.concatenate(cn_true)
    cn_pred = np.concatenate(cn_pred)
    q3 = correct / max(count, 1)
    corr = float(np.corrcoef(cn_true, cn_pred)[0, 1]) if len(cn_true) > 2 else float("nan")
    mae = float(np.abs(cn_true - cn_pred).mean() * 30)
    return q3, corr, mae


def residue_baseline(train, data):
    """Most frequent confident SS class per amino acid, learned on training residues only."""
    counts = {a: np.zeros(3) for a in AA}
    for r in train:
        for a, s, m in zip(r["seq"], r["ss"], r["mask"]):
            if m > 0 and a in counts:
                counts[a][s] += 1
    best = {a: int(np.argmax(c)) for a, c in counts.items()}
    correct = count = 0
    for r in data:
        for a, s, m in zip(r["seq"], r["ss"], r["mask"]):
            if m > 0 and a in best:
                correct += int(best[a] == s)
                count += 1
    return correct / max(count, 1)


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    rows = load()
    by = {s: [r for r in rows if r["split"] == s] for s in ("train", "val", "test", "test_vaccine")}
    for s, v in by.items():
        print(f"{s}: {len(v)} proteins", flush=True)

    model = SeqToStruct()
    opt = torch.optim.AdamW(model.parameters(), lr=5e-4, weight_decay=1e-4)
    best_val, best_state = float("inf"), None
    for epoch in range(EPOCHS):
        tr = run_epoch(model, by["train"], opt)
        model.eval()
        with torch.no_grad():
            val_q3, val_corr, _ = evaluate(model, by["val"])
        print(f"epoch {epoch + 1}: train loss {tr:.4f}  val Q3 {val_q3:.4f}  val CN corr {val_corr:.4f}", flush=True)
        score = -val_q3
        if score < best_val:
            best_val = score
            best_state = {k: v.clone() for k, v in model.state_dict().items()}
    model.load_state_dict(best_state)
    torch.save(best_state, STRUCT / "seq2struct.pt")

    base_q3 = residue_baseline(by["train"], by["test"])
    base_vac = residue_baseline(by["train"], by["test_vaccine"])
    rows_out = []
    for name in ("test", "test_vaccine"):
        q3, corr, mae = evaluate(model, by[name])
        rows_out.append((name, len(by[name]), q3, corr, mae, base_q3 if name == "test" else base_vac))

    with open(RESULTS / "seq2struct_eval.tsv", "w", encoding="utf-8") as f:
        f.write("split\tproteins\tq3\tcontact_number_corr\tcontact_number_mae\tresidue_identity_baseline_q3\n")
        for name, n, q3, corr, mae, base in rows_out:
            f.write(f"{name}\t{n}\t{q3:.4f}\t{corr:.4f}\t{mae:.3f}\t{base:.4f}\n")
    print(open(RESULTS / "seq2struct_eval.tsv", encoding="utf-8").read(), flush=True)


if __name__ == "__main__":
    main()
