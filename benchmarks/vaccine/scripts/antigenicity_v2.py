"""Antigenicity v2: epitope-level model (step 2), dipeptide features (step 4), ESM-2 embeddings (step 5).

Same labels, proteome, candidate hold-out and 5-fold stratified split (seed 42) as train_antigenicity.py,
so the numbers are comparable with the earlier baseline (logistic 0.742, LightGBM 0.737, length 0.723).

Feature sets (protein level):
  base  : composition (20), log10 length, Kyte-Doolittle autocorrelation lags 1-5 (26)  [as v1]
  di    : base + dipeptide frequencies (400)
  esm   : base + mean-pooled ESM-2 (facebook/esm2_t6_8M_UR50D) final-layer embedding (320)
  pep   : base + epitope-model scores (max, mean, top-3 mean, fraction above 0.5)
  all   : base + di + esm + pep

Epitope model (step 2): LightGBM on one-hot 9-mers. Positives are 9-mers from IEDB positive linear peptides,
with any 9-mer that occurs in a held-out protein removed, so the test labels never reach training.
Negatives are 9-mers from training proteins that are not IEDB positives. Protein-level training features
for the pep set are computed out-of-fold with an inner 2-fold split, so the training features are not in-sample.

Outputs: benchmarks/vaccine/results/antigenicity_v2_cv.tsv
         benchmarks/vaccine/results/antigenicity_v2_folds.tsv

Usage (repository root; requires the ESM model in benchmarks/vaccine/data/esm, see antigenicity_v2 README note):
    python benchmarks/vaccine/scripts/antigenicity_v2.py
"""
import os
import random
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import train_antigenicity as t  # noqa: E402

ESM_HOME = os.path.abspath("benchmarks/vaccine/data/esm")
ESM_MODEL = "facebook/esm2_t6_8M_UR50D"
ESM_CACHE = "benchmarks/vaccine/data/esm/proteome_esm2_t6_embeddings.npz"
RESULTS = "benchmarks/vaccine/results"
EPI_SAMPLE = 200_000  # per class, per epitope-model fit

AA = t.AA
AA_INDEX = {a: i for i, a in enumerate(AA)}
DIPEP = [a + b for a in AA for b in AA]
DI_INDEX = {d: i for i, d in enumerate(DIPEP)}
LUT = np.full(256, -1, dtype=np.int64)
for a, i in AA_INDEX.items():
    LUT[ord(a)] = i


def dipeptide(seq):
    v = np.zeros(400)
    for i in range(len(seq) - 1):
        v[DI_INDEX[seq[i:i + 2]]] += 1
    return v / (len(seq) - 1)


def esm_embed_all(proteome, ids):
    if os.path.exists(ESM_CACHE):
        data = np.load(ESM_CACHE)
        if set(data.files) >= set(ids):
            return {k: data[k] for k in ids}
    os.environ["HF_HOME"] = ESM_HOME
    import torch
    from transformers import AutoModel, AutoTokenizer
    tok = AutoTokenizer.from_pretrained(ESM_MODEL)
    model = AutoModel.from_pretrained(ESM_MODEL).eval()
    out = {}
    start = time.time()
    for n, k in enumerate(ids, 1):
        seq = proteome[k][:1022]
        enc = tok(seq, return_tensors="pt")
        with torch.no_grad():
            h = model(**enc).last_hidden_state[0]
        out[k] = h[1:-1].mean(0).numpy()
        if n % 500 == 0:
            print(f"  esm {n}/{len(ids)} ({time.time() - start:.0f}s)", flush=True)
    np.savez(ESM_CACHE, **out)
    return out


def windows(seq, k=9):
    return [seq[i:i + k] for i in range(len(seq) - k + 1)]


def onehot_from_windows(ws):
    arr = np.frombuffer("".join(ws).encode("ascii"), dtype=np.uint8).reshape(-1, 9)
    idx = LUT[arr]
    return np.eye(20)[idx].reshape(len(ws), 180)


class EpitopeModel:
    def __init__(self, proteome, pos9_all, train_ids, exclude_windows, seed=0):
        import lightgbm as lgb
        rng = random.Random(seed)
        train_windows = set()
        for k in train_ids:
            train_windows.update(windows(proteome[k]))
        neg = [w for w in train_windows if w not in pos9_all]
        pos = [w for w in pos9_all if w not in exclude_windows]
        rng.shuffle(neg)
        rng.shuffle(pos)
        neg = neg[:EPI_SAMPLE]
        pos = pos[:EPI_SAMPLE]
        X = np.vstack([onehot_from_windows(pos), onehot_from_windows(neg)])
        y = np.concatenate([np.ones(len(pos)), np.zeros(len(neg))])
        self.model = lgb.LGBMClassifier(n_estimators=300, learning_rate=0.05, num_leaves=31,
                                        random_state=seed, verbose=-1)
        self.model.fit(X, y)
        self.n_pos, self.n_neg = len(pos), len(neg)

    def protein_features(self, seq):
        ws = windows(seq)
        p = self.model.predict_proba(onehot_from_windows(ws))[:, 1]
        top3 = np.sort(p)[-3:].mean()
        return np.array([p.max(), p.mean(), top3, (p > 0.5).mean()])


def pep_features_oof(proteome, pos9_all, train_ids):
    """Out-of-fold epitope features for training proteins (inner 2-fold)."""
    half = len(train_ids) // 2
    A, B = train_ids[:half], train_ids[half:]
    feats = {}
    for held, fit_on in ((A, B), (B, A)):
        exclude = set()
        for k in held:
            exclude.update(windows(proteome[k]))
        m = EpitopeModel(proteome, pos9_all, fit_on, exclude)
        for k in held:
            feats[k] = m.protein_features(proteome[k])
    return feats


def main():
    os.makedirs(RESULTS, exist_ok=True)
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import accuracy_score, roc_auc_score
    from sklearn.model_selection import StratifiedKFold
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    import lightgbm as lgb

    kd = t.read_scales()
    proteome = t.read_fasta(t.PROTEOME)
    with open(t.POSITIVES, encoding="utf-8") as f:
        positives = [l.strip() for l in f if l.strip()]
    cand = set()
    for c in t.CANDIDATES:
        s = "".join(t.read_fasta(os.path.join(t.CANDIDATE_FASTA_DIR, c + ".fasta")).values())
        cand |= {k for k, v in proteome.items() if v == s}
    labels = t.label_proteins(proteome, positives)
    ids = [k for k in proteome if k not in cand and len(proteome[k]) >= 30]
    y = np.array([labels[k] for k in ids])
    print(f"proteins {len(ids)}, positive {y.sum()}", flush=True)

    base = {k: np.array(t.features(proteome[k], kd)) for k in ids}
    di = {k: dipeptide(proteome[k]) for k in ids}
    print("computing ESM embeddings", flush=True)
    esm = esm_embed_all(proteome, ids)

    print("building epitope 9-mer positive set", flush=True)
    pos9_all = set()
    for p in positives:
        if len(p) >= 9:
            pos9_all.update(windows(p))
    print(f"positive 9-mers: {len(pos9_all)}", flush=True)

    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    fsets = ["base", "di", "esm", "pep", "all"]
    models = ["logistic", "lightgbm"]
    res = {(f, m): {"auc": [], "acc": []} for f in fsets for m in models}

    for fold, (tr_i, te_i) in enumerate(skf.split(np.zeros(len(ids)), y), 1):
        t0 = time.time()
        tr_ids = [ids[i] for i in tr_i]
        te_ids = [ids[i] for i in te_i]
        te_windows = set()
        for k in te_ids:
            te_windows.update(windows(proteome[k]))
        epi_full = EpitopeModel(proteome, pos9_all, tr_ids, te_windows)
        pep_te = {k: epi_full.protein_features(proteome[k]) for k in te_ids}
        pep_tr = pep_features_oof(proteome, pos9_all, tr_ids)

        def mat(ids_, fset):
            parts = []
            for k in ids_:
                v = [base[k]]
                if fset in ("di", "all"):
                    v.append(di[k])
                if fset in ("esm", "all"):
                    v.append(esm[k])
                if fset in ("pep", "all"):
                    v.append(pep_tr[k] if k in pep_tr else pep_te[k])
                parts.append(np.concatenate(v))
            return np.array(parts)

        ytr = np.array([labels[k] for k in tr_ids])
        yte = np.array([labels[k] for k in te_ids])
        for fset in fsets:
            Xtr, Xte = mat(tr_ids, fset), mat(te_ids, fset)
            lr = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, class_weight="balanced", max_iter=5000))
            lr.fit(Xtr, ytr)
            p = lr.predict_proba(Xte)[:, 1]
            res[(fset, "logistic")]["auc"].append(roc_auc_score(yte, p))
            res[(fset, "logistic")]["acc"].append(accuracy_score(yte, p >= 0.5))
            gb = lgb.LGBMClassifier(n_estimators=600, learning_rate=0.02, num_leaves=7, min_child_samples=40,
                                    subsample=0.8, subsample_freq=1, colsample_bytree=0.8,
                                    class_weight="balanced", random_state=0, verbose=-1)
            gb.fit(Xtr, ytr)
            p = gb.predict_proba(Xte)[:, 1]
            res[(fset, "lightgbm")]["auc"].append(roc_auc_score(yte, p))
            res[(fset, "lightgbm")]["acc"].append(accuracy_score(yte, p >= 0.5))
        print(f"fold {fold} done in {time.time() - t0:.0f}s", flush=True)

    with open(os.path.join(RESULTS, "antigenicity_v2_cv.tsv"), "w", encoding="utf-8", newline="\n") as f:
        f.write("features\tmodel\tauc_mean\tauc_sd\taccuracy_mean\taccuracy_sd\n")
        for (fset, m), v in res.items():
            f.write(f"{fset}\t{m}\t{np.mean(v['auc']):.4f}\t{np.std(v['auc']):.4f}\t"
                    f"{np.mean(v['acc']):.4f}\t{np.std(v['acc']):.4f}\n")
    with open(os.path.join(RESULTS, "antigenicity_v2_folds.tsv"), "w", encoding="utf-8", newline="\n") as f:
        f.write("features\tmodel\tfold\tauc\taccuracy\n")
        for (fset, m), v in res.items():
            for i, (a, c) in enumerate(zip(v["auc"], v["acc"]), 1):
                f.write(f"{fset}\t{m}\t{i}\t{a:.4f}\t{c:.4f}\n")
    for (fset, m), v in res.items():
        print(f"{fset:6s} {m:9s} AUC {np.mean(v['auc']):.4f} +- {np.std(v['auc']):.4f}   acc {np.mean(v['acc']):.4f}")


if __name__ == "__main__":
    main()
