"""Residual network with learned embeddings for the class I IFN-gamma model.

Data, publication holdout and length matching are those of train_ifng_class1_hla.py. For each split seed,
about 15% of the training publications are held out as a validation set for early stopping. The test set is
never used for training or stopping.

Architecture (PyTorch):
    peptide     residue embedding (21 tokens, 32-d), 1-D residual CNN (3 blocks, dilations 1, 2, 4,
                64 channels, dropout), masked max and mean pooling
    allele      learned allele-ID embedding (32-d) + learned pseudo-sequence embedding (16-d per column)
                -> 1-D convolution and max pooling (32-d); joined to a 64-d allele vector. A peptide with
                several restricting alleles gets the mean of their vectors.
    interaction elementwise product of the projected peptide vector and the allele vector
    head        residual MLP on [peptide, allele, product, length embedding] -> logit

Variants:
    R-full   peptide + allele (ID and pseudo-sequence) + interaction
    R-pep    peptide only (ablation, allele inputs removed)

Protocol: development seeds 1-5 and confirmation seeds 6-10 (both variants), same splits as
compare_ifng_class1_models.py.

Outputs (benchmarks/vaccine/results/ifng/class1_resnet/):
    resnet_eval.tsv   per-seed AUC, accuracy, MCC for each variant; mean and SD

Usage (repository root):
    python benchmarks/vaccine/scripts/train_ifng_class1_resnet.py
"""
import csv
import random
import sys
import time
from pathlib import Path

import numpy as np
import torch
import torch.nn as nn
from sklearn.metrics import accuracy_score, matthews_corrcoef, roc_auc_score

sys.path.insert(0, str(Path(__file__).parent))
import train_ifng_class1_hla as h  # noqa: E402
import train_ifng_class1_hla2 as h2  # noqa: E402
import train_ifng_v2 as t  # noqa: E402

OUT = Path("benchmarks/vaccine/results/ifng/class1_resnet")
PSEUDO = Path("benchmarks/vaccine/data/iedb/derived/hla_class1_pseudoseq.tsv")
DEV_SEEDS = [1, 2, 3, 4, 5]
CONFIRM_SEEDS = [6, 7, 8, 9, 10]
MAX_LEN = 30
AA_INDEX = {a: i + 1 for i, a in enumerate(t.AA)}  # 0 = padding
MAX_EPOCHS = 80
PATIENCE = 10
BATCH = 64
LR = 1e-3
WEIGHT_DECAY = 1e-4
VAL_FRACTION = 0.15


class ResBlock1d(nn.Module):
    def __init__(self, channels, dilation, dropout=0.2):
        super().__init__()
        self.conv1 = nn.Conv1d(channels, channels, 3, padding=dilation, dilation=dilation)
        self.conv2 = nn.Conv1d(channels, channels, 3, padding=1)
        self.drop = nn.Dropout(dropout)

    def forward(self, x):
        y = torch.relu(self.conv1(x))
        y = self.drop(y)
        y = self.conv2(y)
        return torch.relu(x + y)


class ResMLPBlock(nn.Module):
    def __init__(self, dim, dropout=0.2):
        super().__init__()
        self.net = nn.Sequential(nn.Linear(dim, dim), nn.ReLU(), nn.Dropout(dropout), nn.Linear(dim, dim))

    def forward(self, x):
        return torch.relu(x + self.net(x))


class ResidualNet(nn.Module):
    def __init__(self, pseudo_table, n_alleles, use_allele=True):
        super().__init__()
        self.use_allele = use_allele
        self.register_buffer("pseudo_table", pseudo_table)  # (n_alleles + 1, columns) token ids
        self.aa_emb = nn.Embedding(21, 32, padding_idx=0)
        self.stem = nn.Conv1d(32, 64, 1)
        self.blocks = nn.Sequential(*[ResBlock1d(64, d) for d in (1, 2, 4)])
        self.len_emb = nn.Embedding(MAX_LEN + 1, 8)
        self.allele_id_emb = nn.Embedding(n_alleles + 1, 32, padding_idx=0)
        self.pseudo_emb = nn.Embedding(21, 16)
        self.pseudo_conv = nn.Conv1d(16, 32, 5, padding=2)
        self.allele_proj = nn.Linear(64, 64)
        self.pep_proj = nn.Linear(128, 64)
        head_in = 128 + 64 + 64 + 8 if use_allele else 128 + 8
        self.head_in = nn.Linear(head_in, 128)
        self.head_res = nn.Sequential(ResMLPBlock(128), ResMLPBlock(128))
        self.out = nn.Linear(128, 1)

    def encode_alleles(self):
        """(n_alleles + 1, 64) vectors for all alleles, computed once per forward pass."""
        ids = torch.arange(self.allele_id_emb.num_embeddings, device=self.pseudo_table.device)
        ps = self.pseudo_emb(self.pseudo_table).transpose(1, 2)  # (A, 16, columns)
        ps = torch.relu(self.pseudo_conv(ps)).max(dim=2).values  # (A, 32)
        return torch.relu(self.allele_proj(torch.cat([self.allele_id_emb(ids), ps], dim=1)))

    def forward(self, tokens, mask, lengths, allele_ids, allele_mask):
        x = self.aa_emb(tokens).transpose(1, 2)  # (B, 32, L)
        x = self.blocks(torch.relu(self.stem(x)))
        m = mask[:, None, :]
        x_max = x.masked_fill(~m, -1e9).max(dim=2).values
        x_mean = (x * m).sum(dim=2) / m.sum(dim=2).clamp(min=1)
        pep = torch.cat([x_max, x_mean], dim=1)  # (B, 128)
        parts = [pep]
        if self.use_allele:
            av = self.encode_alleles()[allele_ids]  # (B, K, 64)
            am = allele_mask[:, :, None].float()
            allele_vec = (av * am).sum(dim=1) / am.sum(dim=1).clamp(min=1)  # (B, 64)
            prod = self.pep_proj(pep) * allele_vec
            parts += [allele_vec, prod]
        parts.append(self.len_emb(lengths))
        z = torch.relu(self.head_in(torch.cat(parts, dim=1)))
        z = self.head_res(z)
        return self.out(z).squeeze(1)


def encode(peptides, allele_lists, allele_index):
    n = len(peptides)
    tokens = torch.zeros(n, MAX_LEN, dtype=torch.long)
    mask = torch.zeros(n, MAX_LEN, dtype=torch.bool)
    lengths = torch.zeros(n, dtype=torch.long)
    k = max(1, max(len(a) for a in allele_lists))
    allele_ids = torch.zeros(n, k, dtype=torch.long)
    allele_mask = torch.zeros(n, k, dtype=torch.bool)
    for i, (p, al) in enumerate(zip(peptides, allele_lists)):
        for j, c in enumerate(p[:MAX_LEN]):
            tokens[i, j] = AA_INDEX.get(c, 0)
            mask[i, j] = True
        lengths[i] = min(len(p), MAX_LEN)
        for j, a in enumerate(sorted(al)):
            allele_ids[i, j] = allele_index[a]
            allele_mask[i, j] = True
        if not al:  # no allele: use the unknown slot with mask on
            allele_mask[i, 0] = False
    return tokens, mask, lengths, allele_ids, allele_mask


def split_inner(train, rng):
    """Hold out about 15% of the training publications for early stopping."""
    pmids = sorted({pm for r in train for pm in r["pmids"]})
    rng.shuffle(pmids)
    val_pmids, count, target = set(), 0, VAL_FRACTION * len(train)
    for pm in pmids:
        if count >= target:
            break
        val_pmids.add(pm)
        count = sum(1 for r in train if r["pmids"] & val_pmids)
    fit = [r for r in train if not (r["pmids"] & val_pmids)]
    val = [r for r in train if r["pmids"] & val_pmids]
    return fit, val


def predict(model, batch):
    model.eval()
    with torch.no_grad():
        logits = model(*batch)
    return torch.sigmoid(logits).numpy()


def train_model(use_allele, fit, val, pseudo_table, n_alleles, allele_index, alleles, seed):
    torch.manual_seed(seed)
    np.random.seed(seed)
    model = ResidualNet(pseudo_table, n_alleles, use_allele=use_allele)
    opt = torch.optim.AdamW(model.parameters(), lr=LR, weight_decay=WEIGHT_DECAY)
    loss_fn = nn.BCEWithLogitsLoss()

    fit_batch = encode([r["peptide"] for r in fit], [alleles[r["peptide"]] for r in fit], allele_index)
    y_fit = torch.tensor([r["label"] for r in fit], dtype=torch.float32)
    val_batch = encode([r["peptide"] for r in val], [alleles[r["peptide"]] for r in val], allele_index)
    y_val = np.array([r["label"] for r in val])

    best_auc, best_state, bad = -1.0, None, 0
    rng = np.random.default_rng(seed)
    for epoch in range(MAX_EPOCHS):
        model.train()
        order = rng.permutation(len(fit))
        for s in range(0, len(order), BATCH):
            idx = torch.tensor(order[s:s + BATCH])
            batch = [x[idx] for x in fit_batch]
            opt.zero_grad()
            loss = loss_fn(model(*batch), y_fit[idx])
            loss.backward()
            opt.step()
        val_auc = roc_auc_score(y_val, predict(model, val_batch))
        if val_auc > best_auc + 1e-4:
            best_auc, bad = val_auc, 0
            best_state = {k: v.clone() for k, v in model.state_dict().items()}
        else:
            bad += 1
            if bad >= PATIENCE:
                break
    model.load_state_dict(best_state)
    return model, best_auc, epoch + 1


def run_seed(seed, rows, alleles, allele_index, pseudo_table, n_alleles, variants):
    rng = random.Random(seed)
    train, test_all, _ = h.split(rows, rng)
    train = t.match_lengths(train, rng)
    test = t.match_lengths(test_all, rng)
    rng.shuffle(train)
    rng.shuffle(test)
    fit, val = split_inner(train, random.Random(seed + 1000))

    test_batch = encode([r["peptide"] for r in test], [alleles[r["peptide"]] for r in test], allele_index)
    y_test = np.array([r["label"] for r in test])
    out = {"seed": seed, "fit": len(fit), "val": len(val), "test": len(test),
           "test_pos": int(y_test.sum())}
    for name, use_allele in variants:
        start = time.time()
        model, val_auc, epochs = train_model(use_allele, fit, val, pseudo_table, n_alleles,
                                             allele_index, alleles, seed)
        score = predict(model, test_batch)
        pred = (score >= 0.5).astype(int)
        out[name] = {"auc": roc_auc_score(y_test, score), "acc": accuracy_score(y_test, pred),
                     "mcc": matthews_corrcoef(y_test, pred), "val_auc": val_auc, "epochs": epochs}
        print(f"seed {seed} {name:<7} test AUC {out[name]['auc']:.4f}  val AUC {val_auc:.4f}  "
              f"epochs {epochs}  ({time.time() - start:.0f}s)", flush=True)
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    torch.set_num_threads(max(1, torch.get_num_threads()))
    rows = []
    with open(h.PEPTIDES, encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rows.append({"peptide": r["peptide"], "label": int(r["label"]), "length": int(r["length"]),
                         "pmids": set(r["publications"].split(";"))})
    rows = list({r["peptide"]: r for r in rows}.values())

    alleles = h.load_alleles()
    all_alleles = sorted({a for s in alleles.values() for a in s})
    allele_index = {a: i + 1 for i, a in enumerate(all_alleles)}  # 0 = padding
    pseudo = {}
    with open(PSEUDO, encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            pseudo[r["allele"]] = r["pseudoseq"]
    n_cols = len(next(iter(pseudo.values())))
    table = torch.zeros(len(all_alleles) + 1, n_cols, dtype=torch.long)
    table[:] = h2.SYMBOLS.index("-")  # unknown alleles: all gaps
    for a in all_alleles:
        if a in pseudo:
            table[allele_index[a]] = torch.tensor([h2.SYMBOLS.index(c) if c in h2.SYMBOLS else 20
                                                   for c in pseudo[a]])
    table[0] = h2.SYMBOLS.index("-")

    variants = [("R-full", True), ("R-pep", False)]
    seeds = DEV_SEEDS + CONFIRM_SEEDS
    runs = [run_seed(s, rows, alleles, allele_index, table, len(all_alleles), variants) for s in seeds]

    lines = ["seed\tfit\tval\ttest\ttest_positive\t" +
             "\t".join(f"auc_{n}\tacc_{n}\tmcc_{n}\tval_auc_{n}\tepochs_{n}" for n, _ in variants)]
    for r in runs:
        cells = [str(r["seed"]), str(r["fit"]), str(r["val"]), str(r["test"]), str(r["test_pos"])]
        for n, _ in variants:
            v = r[n]
            cells += [f"{v['auc']:.4f}", f"{v['acc']:.4f}", f"{v['mcc']:.4f}",
                      f"{v['val_auc']:.4f}", str(v["epochs"])]
        lines.append("\t".join(cells))
    lines.append("")
    lines.append("set\tseeds\tmean_auc\tsd_auc\tmean_mcc")
    for n, _ in variants:
        for label, group in (("dev 1-5", DEV_SEEDS), ("confirm 6-10", CONFIRM_SEEDS)):
            sel = [r for r in runs if r["seed"] in group]
            auc = np.array([r[n]["auc"] for r in sel])
            mcc = np.array([r[n]["mcc"] for r in sel])
            lines.append(f"{n}\t{label}\t{auc.mean():.4f}\t{auc.std(ddof=1):.4f}\t{mcc.mean():.4f}")
    text = "\n".join(lines) + "\n"
    (OUT / "resnet_eval.tsv").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
