"""Build and benchmark a yeast promoter-strength model from Vaishnav et al. 2022 (Zenodo 4436477).

Run from this directory:  python build_model.py
Inputs : ../data/vaishnav2022-zenodo-4436477/Native_defined.csv, Native_complex.csv
Outputs: ../biokt/promoter/weights-defined.tsv, weights-complex.tsv   (loaded by Kotlin)
         ../biokt/src/test/resources/promoter_parity.tsv               (Kotlin parity fixture)
         results/audit.md, results/benchmark.md

Method
- Features: frequencies of all k-mers, k = 1..4 (340 features). For each k the count of each
  k-mer among the L-k+1 windows is divided by L-k+1.
- Model: ridge regression with an intercept (closed form). The penalty is chosen by 5-fold
  cross-validation on the training split only.
- Split: 80/20 by SEQUENCE identity with a fixed seed. Sequences are shared between media, so
  splitting by row would leak; the held-out sequences are unseen in both media.
- Baselines: predict the training mean; a linear model on GC content alone.
"""
import csv
import itertools
import json
import random
import statistics as st
from pathlib import Path

import numpy as np
from scipy.stats import pearsonr, spearmanr

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data" / "vaishnav2022-zenodo-4436477"
MODEL_DIR = HERE.parent / "biokt" / "promoter"
TEST_RES = HERE.parent / "biokt" / "src" / "test" / "resources"
RESULTS = HERE / "results"
SEED = 20260101
K_MAX = 4
LAMBDAS = [1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1, 10, 100]

KMERS = [''.join(p) for k in range(1, K_MAX + 1) for p in itertools.product("ACGT", repeat=k)]
INDEX = {km: i for i, km in enumerate(KMERS)}


def features(seq: str) -> np.ndarray:
    x = np.zeros(len(KMERS))
    L = len(seq)
    for k in range(1, K_MAX + 1):
        n = L - k + 1
        for i in range(n):
            x[INDEX[seq[i:i + k]]] += 1.0 / n
    return x


def gc(seq: str) -> float:
    return (seq.count("G") + seq.count("C")) / len(seq)


def load(path: Path):
    rows = list(csv.DictReader(path.open(encoding="utf-8")))
    return [(r["sequence"], float(r["Measured Expression"])) for r in rows]


def ridge_fit(X, y, lam):
    mu_x = X.mean(axis=0)
    mu_y = y.mean()
    Xc = X - mu_x
    yc = y - mu_y
    A = Xc.T @ Xc + lam * np.eye(X.shape[1])
    w = np.linalg.solve(A, Xc.T @ yc)
    b = mu_y - mu_x @ w
    return w, b


def ridge_predict(X, w, b):
    return X @ w + b


def cv_lambda(X, y, rng):
    idx = np.arange(len(y))
    rng.shuffle(idx)
    folds = np.array_split(idx, 5)
    scores = {}
    for lam in LAMBDAS:
        err = []
        for f in folds:
            tr = np.setdiff1d(idx, f)
            w, b = ridge_fit(X[tr], y[tr], lam)
            err.append(np.mean((ridge_predict(X[f], w, b) - y[f]) ** 2))
        scores[lam] = float(np.mean(err))
    return min(scores, key=scores.get), scores


def metrics(y, p):
    constant = np.ptp(p) == 0
    return {
        "n": len(y),
        # Correlation is undefined when the predictions are constant (the mean baseline).
        "pearson": None if constant else float(pearsonr(y, p)[0]),
        "spearman": None if constant else float(spearmanr(y, p)[0]),
        "rmse": float(np.sqrt(np.mean((y - p) ** 2))),
        "mae": float(np.mean(np.abs(y - p))),
    }


def write_weights(path: Path, w, b):
    with path.open("w", encoding="utf-8", newline="\n") as f:
        f.write("feature\tcoefficient\n")
        # float() first: numpy 2 repr() gives "np.float64(...)", which the Kotlin reader cannot parse.
        f.write(f"intercept\t{float(b)!r}\n")
        for km, c in zip(KMERS, w):
            f.write(f"{km}\t{float(c)!r}\n")


def main():
    RESULTS.mkdir(exist_ok=True)
    MODEL_DIR.mkdir(parents=True, exist_ok=True)
    TEST_RES.mkdir(parents=True, exist_ok=True)

    media = {"defined": load(DATA / "Native_defined.csv"), "complex": load(DATA / "Native_complex.csv")}
    all_seqs = sorted({s for rows in media.values() for s, _ in rows})
    rng = random.Random(SEED)
    shuffled = all_seqs[:]
    rng.shuffle(shuffled)
    n_test = round(0.2 * len(shuffled))
    test_set = set(shuffled[:n_test])
    train_set = set(shuffled[n_test:])
    assert not (test_set & train_set)

    report = {"seed": SEED, "sequences": len(all_seqs), "train_sequences": len(train_set), "test_sequences": len(test_set)}
    lines = []
    fixture = []
    np_rng = np.random.default_rng(SEED)
    for medium, rows in media.items():
        train = [(s, y) for s, y in rows if s in train_set]
        test = [(s, y) for s, y in rows if s in test_set]
        Xtr = np.array([features(s) for s, _ in train])
        ytr = np.array([y for _, y in train])
        Xte = np.array([features(s) for s, _ in test])
        yte = np.array([y for _, y in test])

        lam, cv = cv_lambda(Xtr, ytr, np_rng)
        w, b = ridge_fit(Xtr, ytr, lam)
        pred = ridge_predict(Xte, w, b)

        base_mean = np.full_like(yte, ytr.mean())
        gtr = np.array([[1.0, gc(s)] for s, _ in train])
        gcoef = np.linalg.lstsq(gtr, ytr, rcond=None)[0]
        base_gc = np.array([gcoef[0] + gcoef[1] * gc(s) for s, _ in test])

        report[medium] = {
            "chosen_lambda": lam,
            "cv_mse": {str(k): v for k, v in cv.items()},
            "ridge": metrics(yte, pred),
            "baseline_mean": metrics(yte, base_mean),
            "baseline_gc": metrics(yte, base_gc),
            "target_train_mean": float(ytr.mean()),
            "target_train_sd": float(st.pstdev(ytr)),
        }
        write_weights(MODEL_DIR / f"weights-{medium}.tsv", w, b)

        # Parity fixture: 25 held-out sequences with the Python prediction for this medium.
        for s, y in test[:25]:
            fixture.append((medium, s, float(ridge_predict(features(s)[None, :], w, b)[0])))

        lines.append(
            f"| {medium} | {lam:g} | {report[medium]['ridge']['pearson']:.3f} | {report[medium]['ridge']['spearman']:.3f} | "
            f"{report[medium]['ridge']['rmse']:.3f} | {report[medium]['baseline_gc']['pearson']:.3f} | "
            f"{report[medium]['baseline_gc']['spearman']:.3f} | {report[medium]['baseline_gc']['rmse']:.3f} | "
            f"{report[medium]['baseline_mean']['rmse']:.3f} |"
        )
        print(medium, "lambda", lam, "CV MSE", {k: round(v, 4) for k, v in cv.items()})

    with (TEST_RES / "promoter_parity.tsv").open("w", encoding="utf-8", newline="\n") as f:
        f.write("medium\tsequence\tprediction\n")
        for medium, s, p in fixture:
            f.write(f"{medium}\t{s}\t{float(p)!r}\n")

    (RESULTS / "summary.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    md = [
        "# Benchmark: held-out sequences (20%, split by sequence identity)",
        "",
        f"Seed {SEED}. Sequences: {len(all_seqs)} total, {len(train_set)} train, {len(test_set)} test. "
        "Target: 'Measured Expression' as published (units not stated in the source README).",
        "",
        "| medium | lambda | ridge r | ridge rho | ridge RMSE | GC-only r | GC-only rho | GC-only RMSE | mean-only RMSE |",
        "|---|---|---|---|---|---|---|---|---|",
        *lines,
    ]
    (RESULTS / "benchmark.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()
