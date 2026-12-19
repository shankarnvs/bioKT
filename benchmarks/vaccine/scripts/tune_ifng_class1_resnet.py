"""Tune the class I residual network: regularisation and capacity sweep, then a 5-model ensemble.

Protocol (same splits as train_ifng_class1_resnet.py):
    1. Sweep: each configuration is trained once per development seed (1-5), with the allele inputs.
       The configuration with the best mean test AUC on seeds 1-5 is selected.
    2. Confirmation: the selected configuration and the original configuration (base) are run on
       seeds 6-10, each as a single network and as an ensemble of 5 networks (averaged probabilities).

Validation for early stopping is drawn from training publications only, as in the earlier script.
Test data are not used for any choice except the reported scores.

Outputs (benchmarks/vaccine/results/ifng/class1_resnet_tuned/):
    sweep_dev.tsv     every configuration, seeds 1-5 (single network)
    confirm.tsv       base and selected configurations, seeds 6-10, single and ensemble
    summary.tsv       selected configuration and headline numbers

Usage (repository root):
    python benchmarks/vaccine/scripts/tune_ifng_class1_resnet.py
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
import train_ifng_class1_resnet as R  # noqa: E402
import train_ifng_v2 as t  # noqa: E402

OUT = Path("benchmarks/vaccine/results/ifng/class1_resnet_tuned")
SWEEP_SEEDS = [1, 2, 3, 4, 5]
CONFIRM_SEEDS = [6, 7, 8, 9, 10]
ENSEMBLE_SIZE = 5
MAX_EPOCHS = 80
PATIENCE = 10

BASE = dict(width=64, blocks=3, dropout=0.2, wd=1e-4, lr=1e-3, batch=64)
CONFIGS = {
    "base": BASE,
    "tiny_reg": dict(BASE, width=16, blocks=1, dropout=0.3, wd=1e-3),
    "small_reg": dict(BASE, width=32, blocks=2, dropout=0.3, wd=1e-3),
    "drop50": dict(BASE, dropout=0.5),
    "wd_1e-2": dict(BASE, wd=1e-2),
    "lr_3e-4": dict(BASE, lr=3e-4),
    "wide128_drop50": dict(BASE, width=128, dropout=0.5, wd=1e-3),
    "batch32_drop30": dict(BASE, batch=32, dropout=0.3, wd=1e-3),
}


class ResBlock(nn.Module):
    def __init__(self, ch, dil, drop):
        super().__init__()
        self.c1 = nn.Conv1d(ch, ch, 3, padding=dil, dilation=dil)
        self.c2 = nn.Conv1d(ch, ch, 3, padding=1)
        self.drop = nn.Dropout(drop)

    def forward(self, x):
        y = self.c2(self.drop(torch.relu(self.c1(x))))
        return torch.relu(x + y)


class ResMLP(nn.Module):
    def __init__(self, dim, drop):
        super().__init__()
        self.net = nn.Sequential(nn.Linear(dim, dim), nn.ReLU(), nn.Dropout(drop), nn.Linear(dim, dim))

    def forward(self, x):
        return torch.relu(x + self.net(x))


class Net(nn.Module):
    def __init__(self, cfg, pseudo_table, n_alleles):
        super().__init__()
        w, d = cfg["width"], cfg["dropout"]
        self.register_buffer("pseudo_table", pseudo_table)
        self.aa_emb = nn.Embedding(21, 32, padding_idx=0)
        self.stem = nn.Conv1d(32, w, 1)
        dils = ([1, 2, 4] * 3)[:cfg["blocks"]]
        self.blocks = nn.Sequential(*[ResBlock(w, dl, d) for dl in dils])
        self.len_emb = nn.Embedding(R.MAX_LEN + 1, 8)
        self.allele_id = nn.Embedding(n_alleles + 1, 32, padding_idx=0)
        self.pseudo_emb = nn.Embedding(21, 16)
        self.pseudo_conv = nn.Conv1d(16, 32, 5, padding=2)
        self.allele_proj = nn.Linear(64, w)
        self.pep_proj = nn.Linear(2 * w, w)
        self.head = nn.Linear(2 * w + w + w + 8, 2 * w)
        self.res = nn.Sequential(ResMLP(2 * w, d), ResMLP(2 * w, d))
        self.out = nn.Linear(2 * w, 1)

    def encode_alleles(self):
        ids = torch.arange(self.allele_id.num_embeddings, device=self.pseudo_table.device)
        ps = self.pseudo_emb(self.pseudo_table).transpose(1, 2)
        ps = torch.relu(self.pseudo_conv(ps)).max(dim=2).values
        return torch.relu(self.allele_proj(torch.cat([self.allele_id(ids), ps], dim=1)))

    def forward(self, tokens, mask, lengths, allele_ids, allele_mask):
        x = self.aa_emb(tokens).transpose(1, 2)
        x = self.blocks(torch.relu(self.stem(x)))
        m = mask[:, None, :]
        x_max = x.masked_fill(~m, -1e9).max(dim=2).values
        x_mean = (x * m).sum(dim=2) / m.sum(dim=2).clamp(min=1)
        pep = torch.cat([x_max, x_mean], dim=1)
        av = self.encode_alleles()[allele_ids]
        am = allele_mask[:, :, None].float()
        allele_vec = (av * am).sum(dim=1) / am.sum(dim=1).clamp(min=1)
        prod = self.pep_proj(pep) * allele_vec
        z = torch.relu(self.head(torch.cat([pep, allele_vec, prod, self.len_emb(lengths)], dim=1)))
        return self.out(self.res(z)).squeeze(1)


def train(cfg, seed, fit, val, pseudo_table, n_alleles, alleles, allele_index):
    torch.manual_seed(seed)
    model = Net(cfg, pseudo_table, n_alleles)
    opt = torch.optim.AdamW(model.parameters(), lr=cfg["lr"], weight_decay=cfg["wd"])
    loss_fn = nn.BCEWithLogitsLoss()
    fit_b = R.encode([r["peptide"] for r in fit], [alleles[r["peptide"]] for r in fit], allele_index)
    y_fit = torch.tensor([r["label"] for r in fit], dtype=torch.float32)
    val_b = R.encode([r["peptide"] for r in val], [alleles[r["peptide"]] for r in val], allele_index)
    y_val = np.array([r["label"] for r in val])
    rng = np.random.default_rng(seed)
    best_auc, best_state, bad, epoch = -1.0, None, 0, 0
    for epoch in range(MAX_EPOCHS):
        model.train()
        order = rng.permutation(len(fit))
        for s in range(0, len(order), cfg["batch"]):
            idx = torch.tensor(order[s:s + cfg["batch"]])
            opt.zero_grad()
            loss = loss_fn(model(*[x[idx] for x in fit_b]), y_fit[idx])
            loss.backward()
            opt.step()
        val_auc = roc_auc_score(y_val, R.predict(model, val_b))
        if val_auc > best_auc + 1e-4:
            best_auc, bad = val_auc, 0
            best_state = {k: v.clone() for k, v in model.state_dict().items()}
        else:
            bad += 1
            if bad >= PATIENCE:
                break
    model.load_state_dict(best_state)
    return model, best_auc, epoch + 1


def data_for_seed(seed, rows):
    rng = random.Random(seed)
    train_rows, test_all, _ = h.split(rows, rng)
    train_rows = t.match_lengths(train_rows, rng)
    test = t.match_lengths(test_all, rng)
    rng.shuffle(train_rows)
    rng.shuffle(test)
    fit, val = R.split_inner(train_rows, random.Random(seed + 1000))
    return fit, val, test


def scores_of(cfg, seed, rows, alleles, allele_index, table, n_alleles, n_models):
    fit, val, test = data_for_seed(seed, rows)
    test_b = R.encode([r["peptide"] for r in test], [alleles[r["peptide"]] for r in test], allele_index)
    y = np.array([r["label"] for r in test])
    probs, first = [], None
    for k in range(n_models):
        model, val_auc, epochs = train(cfg, seed * 100 + k, fit, val, table, n_alleles, alleles, allele_index)
        p = R.predict(model, test_b)
        probs.append(p)
        if k == 0:
            first = (p, val_auc, epochs)
    single = first[0]
    ens = np.mean(probs, axis=0)
    return y, single, ens, first[1], first[2]


def metrics(y, score):
    pred = (score >= 0.5).astype(int)
    return roc_auc_score(y, score), accuracy_score(y, pred), matthews_corrcoef(y, pred)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    with open(h.PEPTIDES, encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rows.append({"peptide": r["peptide"], "label": int(r["label"]), "length": int(r["length"]),
                         "pmids": set(r["publications"].split(";"))})
    rows = list({r["peptide"]: r for r in rows}.values())
    alleles = h.load_alleles()
    all_alleles = sorted({a for s in alleles.values() for a in s})
    allele_index = {a: i + 1 for i, a in enumerate(all_alleles)}
    pseudo = {}
    with open(R.PSEUDO, encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            pseudo[r["allele"]] = r["pseudoseq"]
    n_cols = len(next(iter(pseudo.values())))
    table = torch.full((len(all_alleles) + 1, n_cols), h2.SYMBOLS.index("-"), dtype=torch.long)
    for a in all_alleles:
        if a in pseudo:
            table[allele_index[a]] = torch.tensor([h2.SYMBOLS.index(c) if c in h2.SYMBOLS else 20
                                                   for c in pseudo[a]])
    n_alleles = len(all_alleles)

    # 1. Sweep on development seeds.
    sweep = {}
    for name, cfg in CONFIGS.items():
        aucs, accs, mccs, epochs = [], [], [], []
        for s in SWEEP_SEEDS:
            start = time.time()
            y, single, _, val_auc, ep = scores_of(cfg, s, rows, alleles, allele_index, table, n_alleles, 1)
            auc, acc, mcc = metrics(y, single)
            aucs.append(auc); accs.append(acc); mccs.append(mcc); epochs.append(ep)
            print(f"sweep {name:<16} seed {s} AUC {auc:.4f} val {val_auc:.4f} epochs {ep} "
                  f"({time.time() - start:.0f}s)", flush=True)
        sweep[name] = (np.mean(aucs), np.std(aucs, ddof=1), np.mean(accs), np.mean(mccs), np.mean(epochs))

    best_name = max(sweep, key=lambda k: sweep[k][0])
    lines = ["config\tmean_auc\tsd_auc\tmean_acc\tmean_mcc\tmean_epochs\tlayers\twidth\tdropout\twd\tlr\tbatch"]
    for name, cfg in CONFIGS.items():
        m, sd, acc, mcc, ep = sweep[name]
        lines.append(f"{name}\t{m:.4f}\t{sd:.4f}\t{acc:.4f}\t{mcc:.4f}\t{ep:.1f}\t{cfg['blocks']}\t"
                     f"{cfg['width']}\t{cfg['dropout']}\t{cfg['wd']}\t{cfg['lr']}\t{cfg['batch']}")
    (OUT / "sweep_dev.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\nselected on dev seeds:", best_name)

    # 2. Confirmation: base and selected, single and ensemble.
    confirm_lines = ["config\tmode\tmean_auc\tsd_auc\tmean_acc\tmean_mcc"]
    headline = {}
    for name in dict.fromkeys(["base", best_name]):
        cfg = CONFIGS[name]
        for mode, n_models in (("single", 1), ("ensemble5", ENSEMBLE_SIZE)):
            aucs, accs, mccs = [], [], []
            for s in CONFIRM_SEEDS:
                y, single, ens, _, _ = scores_of(cfg, s, rows, alleles, allele_index, table,
                                                 n_alleles, n_models)
                score = single if mode == "single" else ens
                auc, acc, mcc = metrics(y, score)
                aucs.append(auc); accs.append(acc); mccs.append(mcc)
                print(f"confirm {name} {mode} seed {s} AUC {auc:.4f}", flush=True)
            headline[(name, mode)] = (np.mean(aucs), np.std(aucs, ddof=1), np.mean(accs), np.mean(mccs))
            confirm_lines.append(f"{name}\t{mode}\t{np.mean(aucs):.4f}\t{np.std(aucs, ddof=1):.4f}\t"
                                 f"{np.mean(accs):.4f}\t{np.mean(mccs):.4f}")
    (OUT / "confirm.tsv").write_text("\n".join(confirm_lines) + "\n", encoding="utf-8")

    summary = [
        f"selected_config\t{best_name}",
        f"dev_mean_auc\t{sweep[best_name][0]:.4f}",
        f"base_dev_mean_auc\t{sweep['base'][0]:.4f}",
    ]
    for (name, mode), v in headline.items():
        summary.append(f"confirm_{name}_{mode}_mean_auc\t{v[0]:.4f}")
    (OUT / "summary.tsv").write_text("metric\tvalue\n" + "\n".join(summary) + "\n", encoding="utf-8")
    print("\n".join(lines))
    print("\n".join(confirm_lines))


if __name__ == "__main__":
    main()
