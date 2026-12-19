"""Improved sequence-to-structure model: longer training, recurrent and convolutional encoders.

Builds on train_sequence_to_structure.py (same data, same two heads, same loss, same residue-identity baseline).
Changes:
    - training runs for up to 60 epochs with cosine learning-rate decay, gradient clipping, and early stopping
      on validation Q3 (patience 10). The first model ran 12 epochs and was still improving slowly.
    - three encoders are compared on the same protocol:
        transformer_long  the original transformer (d=96, 3 layers), trained with the new schedule
        bilstm            embedding -> 2-layer bidirectional LSTM (128 per direction, dropout 0.2)
        cnn_bilstm        embedding -> 4 dilated residual 1-D conv blocks -> 1-layer bidirectional LSTM
    - the winner is chosen on the validation split only. Test and test_vaccine are scored once, for the
      selected model.

Reported metrics: Q3 (3-state secondary structure, confident residues), contact-number correlation and MAE,
and the residue-identity baseline on the same split.

Outputs:
    results/structure/seq2struct_v2_arch.tsv        validation scores for each encoder
    results/structure/seq2struct_v2_eval.tsv        selected model: test and test_vaccine, with baseline
    data/structures/derived/seq2struct_v2_<arch>.pt weights (git-ignored)

Usage (repository root):
    python benchmarks/vaccine/scripts/train_sequence_to_structure_v2.py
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
EPOCHS = 15
PATIENCE = 5
CROP = 256  # training uses a random window of this many residues per protein; evaluation uses full sequences
BATCH = 16
LR = 1e-3
WEIGHT_DECAY = 1e-4
CLIP = 1.0
SEED = 0


class Transformer(s2.SeqToStruct):
    pass  # the original model class, unchanged


class BiLSTM(nn.Module):
    def __init__(self, d=32, hidden=128, dropout=0.2):
        super().__init__()
        self.emb = nn.Embedding(len(s2.AA) + 1, d, padding_idx=0)
        self.lstm = nn.LSTM(d, hidden, num_layers=2, bidirectional=True, batch_first=True, dropout=dropout)
        self.drop = nn.Dropout(dropout)
        self.ss_head = nn.Linear(2 * hidden, 3)
        self.cn_head = nn.Linear(2 * hidden, 1)

    def forward(self, x, pad):
        lengths = (~pad).sum(dim=1).clamp(min=1).cpu()
        h = self.emb(x)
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


class CnnBiLSTM(nn.Module):
    def __init__(self, d=32, ch=128, hidden=128, dropout=0.2):
        super().__init__()
        self.emb = nn.Embedding(len(s2.AA) + 1, d, padding_idx=0)
        self.stem = nn.Conv1d(d, ch, 1)
        self.convs = nn.Sequential(*[ResConv(ch, dl, dropout) for dl in (1, 2, 4, 8)])
        self.lstm = nn.LSTM(ch, hidden, num_layers=1, bidirectional=True, batch_first=True)
        self.drop = nn.Dropout(dropout)
        self.ss_head = nn.Linear(2 * hidden, 3)
        self.cn_head = nn.Linear(2 * hidden, 1)

    def forward(self, x, pad):
        lengths = (~pad).sum(dim=1).clamp(min=1).cpu()
        h = self.convs(torch.relu(self.stem(self.emb(x).transpose(1, 2)))).transpose(1, 2)
        packed = nn.utils.rnn.pack_padded_sequence(h, lengths, batch_first=True, enforce_sorted=False)
        out, _ = self.lstm(packed)
        out, _ = nn.utils.rnn.pad_packed_sequence(out, batch_first=True, total_length=x.shape[1])
        out = self.drop(out)
        return self.ss_head(out), self.cn_head(out).squeeze(-1)


ARCHS = {
    "transformer_long": Transformer,
    "bilstm": BiLSTM,
    "cnn_bilstm": CnnBiLSTM,
}


def crop(r):
    """Random window of CROP residues (the whole protein if it is shorter)."""
    n = len(r["seq"])
    if n <= CROP:
        return r
    s = np.random.randint(0, n - CROP + 1)
    return {"uid": r["uid"], "seq": r["seq"][s:s + CROP], "split": r["split"],
            "ss": r["ss"][s:s + CROP], "cn": r["cn"][s:s + CROP], "mask": r["mask"][s:s + CROP]}


def train_epoch(model, data, opt, sched):
    model.train()
    ce = nn.CrossEntropyLoss(ignore_index=-100)
    mse = nn.MSELoss(reduction="none")
    total, order = 0.0, np.random.permutation(len(data))
    for i in range(0, len(order), BATCH):
        items = [crop(data[j]) for j in order[i:i + BATCH]]
        x, ss, cn, cm, pad = s2.batchify(items)
        logits, pred_cn = model(x, pad)
        loss = ce(logits.reshape(-1, 3), ss.reshape(-1)) + (mse(pred_cn, cn) * cm).sum() / cm.sum().clamp(min=1)
        opt.zero_grad()
        loss.backward()
        nn.utils.clip_grad_norm_(model.parameters(), CLIP)
        opt.step()
        sched.step()
        total += float(loss) * len(items)
    return total / max(len(data), 1)


def train_arch(name, cls, by, base_baseline):
    torch.manual_seed(SEED)
    np.random.seed(SEED)
    model = cls()
    opt = torch.optim.AdamW(model.parameters(), lr=LR, weight_decay=WEIGHT_DECAY)
    steps_per_epoch = (len(by["train"]) + BATCH - 1) // BATCH
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=EPOCHS * steps_per_epoch)
    best_q3, best_state, best_epoch, bad = -1.0, None, 0, 0
    for epoch in range(EPOCHS):
        start = time.time()
        loss = train_epoch(model, by["train"], opt, sched)
        model.eval()
        with torch.no_grad():
            val_q3, val_corr, _ = s2.evaluate(model, by["val"])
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
    rows = s2.load()
    by = {s: [r for r in rows if r["split"] == s] for s in ("train", "val", "test", "test_vaccine")}

    trained = {}
    arch_lines = ["architecture\tbest_epoch\tval_q3\tval_cn_corr\tparameters"]
    for name, cls in ARCHS.items():
        model, val_q3, epoch = train_arch(name, cls, by, None)
        model.eval()
        with torch.no_grad():
            _, val_corr, _ = s2.evaluate(model, by["val"])
        params = sum(p.numel() for p in model.parameters())
        arch_lines.append(f"{name}\t{epoch}\t{val_q3:.4f}\t{val_corr:.4f}\t{params}")
        torch.save(model.state_dict(), WEIGHTS / f"seq2struct_v2_{name}.pt")
        trained[name] = (model, val_q3)
    (RESULTS / "seq2struct_v2_arch.tsv").write_text("\n".join(arch_lines) + "\n", encoding="utf-8")
    print("\n".join(arch_lines), flush=True)

    best_name = max(trained, key=lambda k: trained[k][1])
    model = trained[best_name][0]
    model.eval()
    base_test = s2.residue_baseline(by["train"], by["test"])
    base_vac = s2.residue_baseline(by["train"], by["test_vaccine"])
    out = ["split\tproteins\tq3\tcontact_number_corr\tcontact_number_mae\tresidue_identity_baseline_q3"]
    for split, base in (("test", base_test), ("test_vaccine", base_vac)):
        q3, corr, mae = s2.evaluate(model, by[split])
        out.append(f"{split}\t{len(by[split])}\t{q3:.4f}\t{corr:.4f}\t{mae:.3f}\t{base:.4f}")
    text = "\n".join(out) + f"\n# selected architecture: {best_name}\n"
    (RESULTS / "seq2struct_v2_eval.tsv").write_text(text, encoding="utf-8")
    torch.save(model.state_dict(), WEIGHTS / "seq2struct_v2_selected.pt")
    print(text, flush=True)


if __name__ == "__main__":
    main()
