"""Out-of-distribution benchmark: score the SHIPPED weights on Vaishnav et al. random sequences.

Run after build_model.py:  python benchmark_random.py
Inputs : ../data/vaishnav2022-zenodo-4436477/Random_testdata_defined_media.csv   (column meanEL)
         ../data/vaishnav2022-zenodo-4436477/Random_testdata_complex_media.txt    (sequence, value; no header)
Writes : results/benchmark_random.md, results/benchmark_random.json

The shipped model was trained only on native sequences, so every random sequence is out of
training distribution. The script first checks that no random sequence occurs in the native data.
"""
import csv
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.stats import pearsonr, spearmanr

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data" / "vaishnav2022-zenodo-4436477"
MODEL = HERE.parent / "biokt" / "promoter"
RESULTS = HERE / "results"
KMERS = [''.join(p) for k in range(1, 5) for p in itertools.product("ACGT", repeat=k)]


def load_weights(path):
    rows = path.read_text(encoding="utf-8").splitlines()[1:]
    intercept = float(rows[0].split("\t")[1])
    coef = {r.split("\t")[0]: float(r.split("\t")[1]) for r in rows[1:]}
    return intercept, coef


def predict(seq, intercept, coef):
    total = intercept
    for k in range(1, 5):
        windows = len(seq) - k + 1
        for i in range(windows):
            total += coef[seq[i:i + k]] / windows
    return total


def random_sets():
    defined = [(r["seq110"], float(r["meanEL"])) for r in csv.DictReader(
        (DATA / "Random_testdata_defined_media.csv").open(encoding="utf-8"))]
    complex_ = []
    for line in (DATA / "Random_testdata_complex_media.txt").read_text(encoding="utf-8").splitlines():
        if line.strip():
            seq, val = line.split("\t")
            complex_.append((seq, float(val)))
    return {"defined": defined, "complex": complex_}


def native_sequences():
    out = set()
    for name in ("Native_defined.csv", "Native_complex.csv"):
        out |= {r["sequence"] for r in csv.DictReader((DATA / name).open(encoding="utf-8"))}
    return out


def main():
    RESULTS.mkdir(exist_ok=True)
    natives = native_sequences()
    summary = json.loads((RESULTS / "summary.json").read_text(encoding="utf-8"))
    sets = random_sets()
    report, rows = {}, []
    for medium, data in sets.items():
        overlap = sum(1 for s, _ in data if s in natives)
        seqs = [s for s, _ in data]
        y = np.array([v for _, v in data])
        intercept, coef = load_weights(MODEL / f"weights-{medium}.tsv")
        p = np.array([predict(s, intercept, coef) for s in seqs])
        const = np.full_like(y, summary[medium]["target_train_mean"])
        r = {
            "n": len(y),
            "native_overlap": overlap,
            "ridge": {"pearson": float(pearsonr(y, p)[0]), "spearman": float(spearmanr(y, p)[0]),
                      "rmse": float(np.sqrt(np.mean((y - p) ** 2)))},
            "mean_baseline_rmse": float(np.sqrt(np.mean((y - const) ** 2))),
            "target_mean": float(y.mean()), "target_sd": float(y.std()),
            # Level shift between predictions and measurements; a large value explains RMSE worse than the mean.
            "prediction_mean": float(p.mean()), "bias": float(p.mean() - y.mean()),
            "ridge_rmse_after_bias_removed": float(np.sqrt(np.mean((y - (p - (p.mean() - y.mean()))) ** 2))),
        }
        report[medium] = r
        rows.append(f"| {medium} | {r['n']} | {overlap} | {r['ridge']['pearson']:.3f} | {r['ridge']['spearman']:.3f} | "
                    f"{r['ridge']['rmse']:.3f} | {r['mean_baseline_rmse']:.3f} | {r['target_sd']:.3f} |")
    (RESULTS / "benchmark_random.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    md = [
        "# Benchmark: random sequences (out of training distribution)",
        "",
        "Shipped weights trained on native sequences only. Random sets from Vaishnav et al. (Zenodo 4436477).",
        "",
        "| medium | n | native overlap | ridge r | ridge rho | ridge RMSE | mean-only RMSE | target SD |",
        "|---|---|---|---|---|---|---|---|",
        *rows,
    ]
    (RESULTS / "benchmark_random.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()
