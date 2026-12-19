"""Sequence-to-structure heads on per-residue ESM-2 (t6) embeddings.

Input: data/structures/derived/esm2_t6_residue.npz (from compute_esm_residue_embeddings.py).
Targets, loss, splits, metrics and early stopping are those of train_sequence_to_structure_v2.py, so the
scores are comparable to that model.

Architectures (input is the 320-d ESM residue embedding, optionally with a learned one-hot residue embedding):
    esm_linear    linear layer on ESM features (no sequence context beyond what ESM provides)
    esm_bilstm    linear projection -> 2-layer bidirectional LSTM (128 per direction)
    esm_cnn_bilstm projection -> 4 dilated residual conv blocks -> 1-layer bidirectional LSTM

Selection uses validation Q3 only. Test and test_vaccine are scored once for the selected head.

Outputs:
    results/structure/seq2struct_esm_arch.tsv     validation scores per head
    results/structure/seq2struct_esm_eval.tsv     selected head: test, test_vaccine, baseline
    data/structures/derived/seq2struct_esm_<arch>.pt

Usage (repository root):
    python benchmarks/vaccine/scripts/train_sequence_to_structure_esm.py
"""
import sys
import time
from pathlib import Path

import numpy as np
import torch
import torch.nn as nn

sys.path.insert(0, str(Path(__file__).parent))
import train_sequence_to_structure as s2  # noqa: E402

RESULTS = Path("benchmarks/vaccine/results/structure")
WEIGHTS = Path("benchmarks/vaccine/data/structures/derived")
EMB = WEIGHTS / "esm2_t6_residue.npz"
EMB_DIM = 320
EPOCHS = 15
PATIENCE = 5
CROP = 256  # training windows, as in train_sequence_to_structure_v2.py; evaluation uses full sequences
BATCH = 16
LR = 1e-3
WEIGHT_DECAY = 1e-4
CLIP = 1.0
SEED = 0


def batchify(items, feats):
    n = len(items)
    L = max(len(r["seq"]) for r in items)
    x = torch.zeros(n, L, EMB_DIM)
    ss = torch.full((n, L), -100, dtype=torch.long)
    cn = torch.zeros(n, L)
    cm = torch.zeros(n, L)
    pad = torch.ones(n, L, dtype=torch.bool)
    for i, r in enumerate(items):
        l = len(r["seq"])
        s = r.get("start", 0)  # crop offset; the embedding window must match the residue window
        x[i, :l] = torch.from_numpy(feats[r["uid"]][s:s + l].astype(np.float32))
        ss[i, :l] = torch.tensor(np.where(r["mask"] > 0, r["ss"], -100))
        cn[i, :l] = torch.tensor(r["cn"])
        cm[i, :l] = torch.tensor(r["mask"])
        pad[i, :l] = False
    return x, ss, cn, cm, pad


class EsmLinear(nn.Module):
    def __init__(self):
        super().__init__()
        self.ss_head = nn.Linear(EMB_DIM, 3)
        self.cn_head = nn.Linear(EMB_DIM, 1)

    def forward(self, x, pad):
        return self.ss_head(x), self.cn_head(x).squeeze(-1)


class EsmBiLSTM(nn.Module):
    def __init__(self, hidden=128, dropout=0.2):
        super().__init__()
        self.proj = nn.Linear(EMB_DIM, 128)
        self.lstm = nn.LSTM(128, hidden, num_layers=2, bidirectional=True, batch_first=True, dropout=dropout)
        self.drop = nn.Dropout(dropout)
        self.ss_head = nn.Linear(2 * hidden, 3)
        self.cn_head = nn.Linear(2 * hidden, 1)

    def forward(self, x, pad):
        lengths = (~pad).sum(dim=1).clamp(min=1).cpu()
        h = torch.relu(self.proj(x))
        packed = nn.utils.rnn.pack_padded_sequence(h, lengths, batch_first=True, enforce_sorted=False)
        out, _ = self.lstm(packed)
        out, _ = nn.utils.rnn.pad_packed_sequence(out, batch_first=True, total_length=x.shape[1])
        out = self.drop(out)
        return self.ss_head(out), self.cn_head(out).squeeze(-1)


class ResConv(nn.Module):
    def __init__(self, ch, dil, drop):
        super().__init__()
        self.c1 = nn.Conv1d(ch, ch, 5, padding=2 * dil, dilation=dil)
        self.c2 = nn.Conv1d(ch, ch, 5, padding=2)
        self.drop = nn.Dropout(drop)

    def forward(self, x):
        return torch.relu(x + self.c2(self.drop(torch.relu(self.c1(x)))))


class EsmCnnBiLSTM(nn.Module):
    def __init__(self, ch=128, hidden=128, dropout=0.2):
        super().__init__()
        self.proj = nn.Conv1d(EMB_DIM, ch, 1)
        self.convs = nn.Sequential(*[ResConv(ch, dl, dropout) for dl in (1, 2, 4, 8)])
        self.lstm = nn.LSTM(ch, hidden, num_layers=1, bidirectional=True, batch_first=True)
        self.drop = nn.Dropout(dropout)
        self.ss_head = nn.Linear(2 * hidden, 3)
        self.cn_head = nn.Linear(2 * hidden, 1)

    def forward(self, x, pad):
        lengths = (~pad).sum(dim=1).clamp(min=1).cpu()
        h = self.convs(torch.relu(self.proj(x.transpose(1, 2)))).transpose(1, 2)
        packed = nn.utils.rnn.pack_padded_sequence(h, lengths, batch_first=True, enforce_sorted=False)
        out, _ = self.lstm(packed)
        out, _ = nn.utils.rnn.pad_packed_sequence(out, batch_first=True, total_length=x.shape[1])
        out = self.drop(out)
        return self.ss_head(out), self.cn_head(out).squeeze(-1)


ARCHS = {"esm_linear": EsmLinear, "esm_bilstm": EsmBiLSTM, "esm_cnn_bilstm": EsmCnnBiLSTM}


def evaluate(model, data, feats):
    model.eval()
    correct = count = 0
    cn_true, cn_pred = [], []
    with torch.no_grad():
        for i in range(0, len(data), BATCH):
            x, ss, cn, cm, pad = batchify(data[i:i + BATCH], feats)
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
    corr = float(np.corrcoef(cn_true, cn_pred)[0, 1])
    mae = float(np.abs(cn_true - cn_pred).mean() * 30)
    return q3, corr, mae


def crop(r):
    """Random window of CROP residues (the whole protein if it is shorter)."""
    n = len(r["seq"])
    if n <= CROP:
        return r
    s = np.random.randint(0, n - CROP + 1)
    return {"uid": r["uid"], "seq": r["seq"][s:s + CROP], "split": r["split"],
            "ss": r["ss"][s:s + CROP], "cn": r["cn"][s:s + CROP], "mask": r["mask"][s:s + CROP],
            "start": s}


def train_epoch(model, data, feats, opt, sched):
    model.train()
    ce = nn.CrossEntropyLoss(ignore_index=-100)
    mse = nn.MSELoss(reduction="none")
    total, order = 0.0, np.random.permutation(len(data))
    for i in range(0, len(order), BATCH):
        items = [crop(data[j]) for j in order[i:i + BATCH]]
        x, ss, cn, cm, pad = batchify(items, feats)
        logits, pred_cn = model(x, pad)
        loss = ce(logits.reshape(-1, 3), ss.reshape(-1)) + (mse(pred_cn, cn) * cm).sum() / cm.sum().clamp(min=1)
        opt.zero_grad()
        loss.backward()
        nn.utils.clip_grad_norm_(model.parameters(), CLIP)
        opt.step()
        sched.step()
        total += float(loss) * len(items)
    return total / max(len(data), 1)


def train_arch(name, cls, by, feats):
    torch.manual_seed(SEED)
    np.random.seed(SEED)
    model = cls()
    opt = torch.optim.AdamW(model.parameters(), lr=LR, weight_decay=WEIGHT_DECAY)
    steps = (len(by["train"]) + BATCH - 1) // BATCH
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=EPOCHS * steps)
    best_q3, best_state, best_epoch, bad = -1.0, None, 0, 0
    for epoch in range(EPOCHS):
        start = time.time()
        loss = train_epoch(model, by["train"], feats, opt, sched)
        val_q3, val_corr, _ = evaluate(model, by["val"], feats)
        print(f"{name} epoch {epoch + 1}: train loss {loss:.4f}  val Q3 {val_q3:.4f}  "
              f"val CN corr {val_corr:.4f}  ({time.time() - start:.0f}s)", flush=True)
        if val_q3 > best_q3 + 1e-4:
            best_q3, best_epoch, bad = val_q3, epoch + 1, 0
            best_state = {k: v.clone() for k, v in model.state_dict().items()}
        else:
            bad += 1
            if bad >= PATIENCE:
                break
    model.load_state_dict(best_state)
    return model, best_q3, best_epoch


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    WEIGHTS.mkdir(parents=True, exist_ok=True)
    feats = dict(np.load(EMB))
    rows = [r for r in s2.load() if r["uid"] in feats]
    by = {s: [r for r in rows if r["split"] == s] for s in ("train", "val", "test", "test_vaccine")}
    print({s: len(v) for s, v in by.items()}, flush=True)

    trained, arch_lines = {}, ["architecture\tbest_epoch\tval_q3\tval_cn_corr\tparameters"]
    for name, cls in ARCHS.items():
        model, val_q3, epoch = train_arch(name, cls, by, feats)
        _, val_corr, _ = evaluate(model, by["val"], feats)
        params = sum(p.numel() for p in model.parameters())
        arch_lines.append(f"{name}\t{epoch}\t{val_q3:.4f}\t{val_corr:.4f}\t{params}")
        torch.save(model.state_dict(), WEIGHTS / f"seq2struct_esm_{name}.pt")
        trained[name] = (model, val_q3)
    (RESULTS / "seq2struct_esm_arch.tsv").write_text("\n".join(arch_lines) + "\n", encoding="utf-8")
    print("\n".join(arch_lines), flush=True)

    best = max(trained, key=lambda k: trained[k][1])
    model = trained[best][0]
    base_test = s2.residue_baseline(by["train"], by["test"])
    base_vac = s2.residue_baseline(by["train"], by["test_vaccine"])
    out = ["split\tproteins\tq3\tcontact_number_corr\tcontact_number_mae\tresidue_identity_baseline_q3"]
    for split, base in (("test", base_test), ("test_vaccine", base_vac)):
        q3, corr, mae = evaluate(model, by[split], feats)
        out.append(f"{split}\t{len(by[split])}\t{q3:.4f}\t{corr:.4f}\t{mae:.3f}\t{base:.4f}")
    text = "\n".join(out) + f"\n# selected architecture: {best}\n"
    (RESULTS / "seq2struct_esm_eval.tsv").write_text(text, encoding="utf-8")
    torch.save(model.state_dict(), WEIGHTS / "seq2struct_esm_selected.pt")
    print(text, flush=True)


if __name__ == "__main__":
    main()
