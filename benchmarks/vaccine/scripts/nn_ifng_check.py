"""Neural models for the v2 IFN-gamma dataset: attention (transformer encoder) and residual 1D CNN.

Same data and split as train_ifng_v2.py and svm_ifnepitope_check.py: publication holdout (about 20% of
peptides in test), 9-mer purge of training peptides, and length matching inside each split.
No tuning on the test set: fixed architecture, fixed epochs, 3 seeds per model.

Output: results/ifng/nn_check.tsv
Usage (repository root):
    python benchmarks/vaccine/scripts/nn_ifng_check.py
"""
import random
import sys
from pathlib import Path

import numpy as np
import torch
import torch.nn as nn
from sklearn.metrics import accuracy_score, matthews_corrcoef, roc_auc_score

sys.path.insert(0, str(Path(__file__).parent))
import train_ifng_v2 as t  # noqa: E402

OUT = Path("benchmarks/vaccine/results/ifng/nn_check.tsv")
AA = "ACDEFGHIKLMNPQRSTVWY"
IDX = {a: i + 1 for i, a in enumerate(AA)}  # 0 = padding
MAXLEN = 30
EPOCHS = 15
SEEDS = (0, 1, 2)


def encode(peptides):
    x = np.zeros((len(peptides), MAXLEN), dtype=np.int64)
    for i, p in enumerate(peptides):
        for j, a in enumerate(p[:MAXLEN]):
            x[i, j] = IDX[a]
    return torch.tensor(x)


class Attention(nn.Module):
    """Learned residue + position embeddings, two transformer encoder layers (residual connections built in)."""

    def __init__(self, d=64, heads=4, layers=2, dropout=0.2):
        super().__init__()
        self.emb = nn.Embedding(len(AA) + 1, d, padding_idx=0)
        self.pos = nn.Embedding(MAXLEN, d)
        layer = nn.TransformerEncoderLayer(d_model=d, nhead=heads, dim_feedforward=2 * d,
                                           dropout=dropout, batch_first=True)
        self.enc = nn.TransformerEncoder(layer, num_layers=layers)
        self.head = nn.Linear(d, 1)

    def forward(self, x):
        mask = x == 0
        h = self.emb(x) + self.pos(torch.arange(x.shape[1]))[None]
        h = self.enc(h, src_key_padding_mask=mask)
        keep = (~mask).float().unsqueeze(-1)
        pooled = (h * keep).sum(1) / keep.sum(1).clamp(min=1)
        return self.head(pooled).squeeze(-1)


class ResBlock(nn.Module):
    def __init__(self, d, k=3, dilation=1, dropout=0.2):
        super().__init__()
        pad = dilation * (k - 1) // 2
        self.net = nn.Sequential(nn.Conv1d(d, d, k, padding=pad, dilation=dilation), nn.BatchNorm1d(d),
                                 nn.ReLU(), nn.Dropout(dropout), nn.Conv1d(d, d, k, padding=pad, dilation=dilation),
                                 nn.BatchNorm1d(d))

    def forward(self, h):
        return torch.relu(h + self.net(h))


class ResCNN(nn.Module):
    """Residual 1D CNN with dilations, global max pooling over positions."""

    def __init__(self, d=64):
        super().__init__()
        self.emb = nn.Embedding(len(AA) + 1, d, padding_idx=0)
        self.blocks = nn.Sequential(ResBlock(d, dilation=1), ResBlock(d, dilation=2), ResBlock(d, dilation=4))
        self.head = nn.Linear(d, 1)

    def forward(self, x):
        mask = (x != 0).float()
        h = self.emb(x).transpose(1, 2)
        h = self.blocks(h).transpose(1, 2)
        h = h.masked_fill(mask.unsqueeze(-1) == 0, -1e9).max(1).values
        return self.head(h).squeeze(-1)


def train_eval(model_cls, x_tr, y_tr, x_te, y_te, seed):
    torch.manual_seed(seed)
    model = model_cls()
    opt = torch.optim.AdamW(model.parameters(), lr=1e-3, weight_decay=1e-4)
    loss_fn = nn.BCEWithLogitsLoss()
    yt = torch.tensor(y_tr, dtype=torch.float32)
    g = torch.Generator().manual_seed(seed)
    for _ in range(EPOCHS):
        model.train()
        perm = torch.randperm(len(x_tr), generator=g)
        for i in range(0, len(perm), 64):
            idx = perm[i:i + 64]
            opt.zero_grad()
            loss = loss_fn(model(x_tr[idx]), yt[idx])
            loss.backward()
            opt.step()
    model.eval()
    with torch.no_grad():
        score = model(x_te).numpy()
    pred = (score > 0).astype(int)
    return (roc_auc_score(y_te, score), accuracy_score(y_te, pred), matthews_corrcoef(y_te, pred))


def split():
    rows = list({r["peptide"]: r for r in t.load()}.values())
    rng = random.Random(1)
    all_pmids = sorted({pm for r in rows for pm in r["pmids"]})
    rng.shuffle(all_pmids)
    test_pmids, count, target = set(), 0, 0.2 * len(rows)
    for pm in all_pmids:
        if count >= target:
            break
        test_pmids.add(pm)
        count = sum(1 for r in rows if r["pmids"] & test_pmids)
    is_test = [bool(r["pmids"] & test_pmids) for r in rows]
    test_kmers = {r["peptide"][i:i + 9] for r, f in zip(rows, is_test) if f
                  for i in range(len(r["peptide"]) - 8)}
    train = [r for r, f in zip(rows, is_test) if not f
             and not any(r["peptide"][i:i + 9] in test_kmers for i in range(len(r["peptide"]) - 8))]
    test = [r for r, f in zip(rows, is_test) if f]
    return t.match_lengths(train, rng), t.match_lengths(test, random.Random(1))


def main():
    OUT.parent.mkdir(parents=True, exist_ok=True)
    torch.set_num_threads(max(1, torch.get_num_threads()))
    train, test = split()
    x_tr = encode([r["peptide"] for r in train])
    y_tr = np.array([r["label"] for r in train])
    x_te = encode([r["peptide"] for r in test])
    y_te = np.array([r["label"] for r in test])
    print(f"train {len(train)} (pos {int(y_tr.sum())}), test {len(test)} (pos {int(y_te.sum())})", flush=True)

    rows_out = []
    for name, cls in (("attention_transformer", Attention), ("residual_cnn", ResCNN)):
        for seed in SEEDS:
            auc, acc, mcc = train_eval(cls, x_tr, y_tr, x_te, y_te, seed)
            rows_out.append((name, seed, auc, acc, mcc))
            print(f"{name} seed {seed}: AUC {auc:.4f} acc {acc:.4f} MCC {mcc:.4f}", flush=True)

    with open(OUT, "w", encoding="utf-8") as f:
        f.write("model\tseed\ttest_auc\ttest_accuracy\ttest_mcc\n")
        for name, seed, auc, acc, mcc in rows_out:
            f.write(f"{name}\t{seed}\t{auc:.4f}\t{acc:.4f}\t{mcc:.4f}\n")
        for name in ("attention_transformer", "residual_cnn"):
            aucs = [a for n, _, a, _, _ in rows_out if n == name]
            f.write(f"{name}_mean_auc\t-\t{np.mean(aucs):.4f}\t-\t-\n")
    print(open(OUT, encoding="utf-8").read())


if __name__ == "__main__":
    main()
