"""Compare classifiers and HLA feature sets for the class I IFN-gamma model; pick the best.

Data and splits: same as train_ifng_class1_hla.py (publication holdout, about 20% test, purge of
9-mers shared with test, length matching inside each split).
HLA pseudo-sequences: read from derived/hla_class1_pseudoseq.tsv (written by train_ifng_class1_hla2.py).

Feature sets (peptide features of train_ifng_v2.py in all):
    A    peptide only
    B1   + full allele one-hot (121)
    B2   + pseudo-sequence one-hot (77 columns x 21)
    PC   + first 8 principal components of the pseudo-sequence one-hot

Models (scikit-learn defaults unless noted, class-balanced where the model allows):
    LR        logistic regression, C=1
    SVM-lin   linear SVC, C=1
    SVM-rbf   RBF SVC, C=1
    RF        random forest, 500 trees, min_samples_leaf=3
    ET        extra trees, 500 trees, min_samples_leaf=3
    HGB       histogram gradient boosting, 200 iterations, learning rate 0.05
    kNN       k=25, distance-weighted
    MLP       one hidden layer of 64 units, early stopping, L2 alpha=1e-3

Selection protocol:
    Development seeds 1-5: all combinations are run. The best by mean AUC is chosen.
    Confirmation seeds 6-10: the top 3 development combinations are rerun on new split draws.
    The winner is the top development combination with the highest mean AUC on the confirmation seeds.
    The confirmation seeds draw new splits of the same peptides, so they do not check against new
    publications. The result is still less optimistic than the development score.

Outputs (benchmarks/vaccine/results/ifng/class1_models/):
    dev_all.tsv        every combination, development seeds
    confirm_top3.tsv   top 3 combinations, confirmation seeds
    best_model.tsv     the selected combination and its scores

Usage (repository root):
    python benchmarks/vaccine/scripts/compare_ifng_class1_models.py
"""
import csv
import random
import sys
import time
import warnings
from pathlib import Path

import numpy as np
from sklearn.decomposition import PCA
from sklearn.ensemble import ExtraTreesClassifier, HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, matthews_corrcoef, roc_auc_score
from sklearn.neighbors import KNeighborsClassifier
from sklearn.neural_network import MLPClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

sys.path.insert(0, str(Path(__file__).parent))
import train_ifng_v2 as t  # noqa: E402
import train_ifng_class1_hla as h  # noqa: E402
import train_ifng_class1_hla2 as h2  # noqa: E402

warnings.filterwarnings("ignore")
OUT = Path("benchmarks/vaccine/results/ifng/class1_models")
PSEUDO = Path("benchmarks/vaccine/data/iedb/derived/hla_class1_pseudoseq.tsv")
DEV_SEEDS = [1, 2, 3, 4, 5]
CONFIRM_SEEDS = [6, 7, 8, 9, 10]
N_PC = 8


def make_models():
    return {
        "LR": lambda: make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=5000,
                                                                         class_weight="balanced")),
        "SVM-lin": lambda: make_pipeline(StandardScaler(), SVC(kernel="linear", C=1.0,
                                                               class_weight="balanced")),
        "SVM-rbf": lambda: make_pipeline(StandardScaler(), SVC(kernel="rbf", C=1.0,
                                                               class_weight="balanced")),
        "RF": lambda: RandomForestClassifier(n_estimators=500, min_samples_leaf=3,
                                             class_weight="balanced_subsample", n_jobs=-1, random_state=0),
        "ET": lambda: ExtraTreesClassifier(n_estimators=500, min_samples_leaf=3,
                                           class_weight="balanced", n_jobs=-1, random_state=0),
        "HGB": lambda: HistGradientBoostingClassifier(max_iter=200, learning_rate=0.05,
                                                      class_weight="balanced", random_state=0),
        "kNN": lambda: make_pipeline(StandardScaler(), KNeighborsClassifier(n_neighbors=25,
                                                                            weights="distance")),
        "MLP": lambda: make_pipeline(StandardScaler(), MLPClassifier(hidden_layer_sizes=(64,), alpha=1e-3,
                                                                     early_stopping=True,
                                                                     max_iter=500, random_state=0)),
    }


def score_of(model, x):
    if hasattr(model, "decision_function"):
        return model.decision_function(x)
    return model.predict_proba(x)[:, 1]


def load_pseudo():
    pseudo = {}
    with open(PSEUDO, encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            pseudo[r["allele"]] = r["pseudoseq"]
    return pseudo


def build_tables(alleles, pseudo):
    keys = sorted(pseudo)
    onehot = {a: h2.onehot_pseudo(pseudo[a]) for a in keys}
    pseudo_dim = len(pseudo[keys[0]]) * len(h2.SYMBOLS)
    pca = PCA(n_components=N_PC, random_state=0).fit(np.array([onehot[a] for a in keys]))
    pc = {a: pca.transform(onehot[a][None, :])[0] for a in keys}
    all_alleles = sorted({a for s in alleles.values() for a in s})
    full = {}
    for i, a in enumerate(all_alleles):
        v = np.zeros(len(all_alleles))
        v[i] = 1.0
        full[a] = v
    return {"full": (full, len(all_alleles)), "pseudo": (onehot, pseudo_dim), "pc": (pc, N_PC)}


def feature_sets(peptides, alleles, tables, xa):
    """Returns {set name: matrix} for the given peptides."""
    out = {"A": xa}
    for name, key in (("B1", "full"), ("B2", "pseudo"), ("PC", "pc")):
        table, dim = tables[key]
        block = np.array([h2.mean_over_alleles(alleles[p], table, dim) for p in peptides])
        out[name] = np.hstack([xa, block])
    return out


def evaluate(model, x_tr, y_tr, x_te, y_te):
    model.fit(x_tr, y_tr)
    score = score_of(model, x_te)
    pred = model.predict(x_te)
    return roc_auc_score(y_te, score), accuracy_score(y_te, pred), matthews_corrcoef(y_te, pred)


def run_seeds(seeds, rows, alleles, tables, models, sets):
    """Returns {(set, model): [(auc, acc, mcc) per seed]}."""
    res = {}
    for seed in seeds:
        rng = random.Random(seed)
        train, test_all, _ = h.split(rows, rng)
        train = t.match_lengths(train, rng)
        test = t.match_lengths(test_all, rng)
        rng.shuffle(train)
        rng.shuffle(test)
        tr = [r["peptide"] for r in train]
        te = [r["peptide"] for r in test]
        y_tr = np.array([r["label"] for r in train])
        y_te = np.array([r["label"] for r in test])
        xa_tr = np.array([t.features(p) for p in tr])
        xa_te = np.array([t.features(p) for p in te])
        f_tr = feature_sets(tr, alleles, tables, xa_tr)
        f_te = feature_sets(te, alleles, tables, xa_te)
        for s in sets:
            for m in models:
                start = time.time()
                scores = evaluate(models[m](), f_tr[s], y_tr, f_te[s], y_te)
                res.setdefault((s, m), []).append(scores)
                print(f"seed {seed} {s:>2} {m:<8} AUC {scores[0]:.4f}  ({time.time() - start:.1f}s)",
                      flush=True)
    return res


def summarize(res):
    rows = []
    for (s, m), vals in res.items():
        auc = np.array([v[0] for v in vals])
        mcc = np.array([v[2] for v in vals])
        acc = np.array([v[1] for v in vals])
        rows.append((s, m, auc.mean(), auc.std(ddof=1), acc.mean(), mcc.mean(), mcc.std(ddof=1)))
    rows.sort(key=lambda r: -r[2])
    return rows


def write_table(path, rows, header):
    with open(path, "w", encoding="utf-8") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            f.write("\t".join(str(x) if isinstance(x, str) else f"{x:.4f}" for x in r) + "\n")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    with open(h.PEPTIDES, encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rows.append({"peptide": r["peptide"], "label": int(r["label"]), "length": int(r["length"]),
                         "pmids": set(r["publications"].split(";"))})
    rows = list({r["peptide"]: r for r in rows}.values())
    alleles = h.load_alleles()
    tables = build_tables(alleles, load_pseudo())
    models = make_models()
    sets = ["A", "B1", "B2", "PC"]

    dev = run_seeds(DEV_SEEDS, rows, alleles, tables, models, sets)
    dev_rows = summarize(dev)
    header = ["feature_set", "model", "mean_auc", "sd_auc", "mean_acc", "mean_mcc", "sd_mcc"]
    write_table(OUT / "dev_all.tsv", dev_rows, header)
    top3 = [(s, m) for s, m, *_ in dev_rows[:3]]

    confirm = {}
    for s, m in top3:
        res = run_seeds(CONFIRM_SEEDS, rows, alleles, tables, {m: models[m]}, [s])
        confirm.update(res)
    conf_rows = summarize(confirm)
    write_table(OUT / "confirm_top3.tsv", conf_rows, header)

    best = max(conf_rows, key=lambda r: r[2])
    with open(OUT / "best_model.tsv", "w", encoding="utf-8") as f:
        f.write("metric\tvalue\n")
        f.write(f"feature_set\t{best[0]}\n")
        f.write(f"model\t{best[1]}\n")
        f.write(f"confirm_mean_auc\t{best[2]:.4f}\n")
        f.write(f"confirm_sd_auc\t{best[3]:.4f}\n")
        f.write(f"confirm_mean_acc\t{best[4]:.4f}\n")
        f.write(f"confirm_mean_mcc\t{best[5]:.4f}\n")
        f.write(f"dev_mean_auc\t{next(r[2] for r in dev_rows if (r[0], r[1]) == (best[0], best[1])):.4f}\n")
    print("\nDEV (seeds 1-5)")
    for r in dev_rows:
        print(f"{r[0]:>3} {r[1]:<8} AUC {r[2]:.4f} ± {r[3]:.4f}  MCC {r[5]:.4f}")
    print("\nCONFIRM (seeds 6-10), top 3")
    for r in conf_rows:
        print(f"{r[0]:>3} {r[1]:<8} AUC {r[2]:.4f} ± {r[3]:.4f}  MCC {r[5]:.4f}")
    print(f"\nBEST: {best[0]} + {best[1]}  confirm AUC {best[2]:.4f}")


if __name__ == "__main__":
    main()
