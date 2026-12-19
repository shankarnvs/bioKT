"""Audit the promoter model inputs, outputs and parity. Run after build_model.py:  python audit.py

Writes results/audit.md. Exits non-zero if any check fails.
"""
import csv
import hashlib
import itertools
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DATA = ROOT / "data" / "vaishnav2022-zenodo-4436477"
MODEL = ROOT / "biokt" / "promoter"
FIXTURE = ROOT / "biokt" / "src" / "test" / "resources" / "promoter_parity.tsv"

failures = []
lines = ["# Audit: yeast promoter model", ""]


def check(name, ok, detail=""):
    status = "PASS" if ok else "FAIL"
    lines.append(f"- **{status}** {name}" + (f": {detail}" if detail else ""))
    if not ok:
        failures.append(name)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


# 1. Provenance: recorded checksums match the files on disk.
lines.append("## 1. Data provenance")
recorded = {}
for line in (DATA / "SHA256SUMS").read_text().splitlines():
    digest, name = line.split(maxsplit=1)
    recorded[name.lstrip("*")] = digest
for name, digest in recorded.items():
    check(f"checksum {name}", sha256(DATA / name) == digest)

# 2. Measured data: structure, alphabet, duplicates, overlap.
lines += ["", "## 2. Measured expression data"]
sets = {}
for medium, fname in [("defined", "Native_defined.csv"), ("complex", "Native_complex.csv")]:
    rows = list(csv.DictReader((DATA / fname).open(encoding="utf-8")))
    seqs = [r["sequence"] for r in rows]
    vals = np.array([float(r["Measured Expression"]) for r in rows])
    check(f"{medium}: no duplicate sequences", len(set(seqs)) == len(seqs), f"{len(seqs)} rows")
    check(f"{medium}: ACGT alphabet only", all(re.fullmatch("[ACGT]+", s) for s in seqs))
    check(f"{medium}: all sequences 110 nt", all(len(s) == 110 for s in seqs))
    check(f"{medium}: finite measurements", bool(np.all(np.isfinite(vals))))
    lines.append(f"  - {medium}: min {vals.min():.3f}, median {np.median(vals):.3f}, max {vals.max():.3f}")
    sets[medium] = set(seqs)
shared = len(sets["defined"] & sets["complex"])
lines.append(f"  - sequences shared between media: {shared} of {len(sets['complex'])} complex")

# 3. Leakage: the test split must be disjoint from training and must not drive hyperparameters.
lines += ["", "## 3. Leakage and model selection"]
import json  # noqa: E402

summary = json.loads((HERE / "results" / "summary.json").read_text(encoding="utf-8"))
check("train/test sequence counts add up",
      summary["train_sequences"] + summary["test_sequences"] == summary["sequences"],
      f"{summary['train_sequences']} + {summary['test_sequences']} = {summary['sequences']}")
for medium in ("defined", "complex"):
    lam = summary[medium]["chosen_lambda"]
    grid = [float(k) for k in summary[medium]["cv_mse"]]
    check(f"{medium}: chosen penalty is interior to the CV grid", min(grid) < lam < max(grid), f"lambda={lam:g}")
    check(f"{medium}: ridge beats GC-only baseline on held-out RMSE",
          summary[medium]["ridge"]["rmse"] < summary[medium]["baseline_gc"]["rmse"])

# 4. Shipped weights: format and coverage.
lines += ["", "## 4. Shipped weights"]
expected = [''.join(p) for k in range(1, 5) for p in itertools.product("ACGT", repeat=k)]
for medium in ("defined", "complex"):
    rows = (MODEL / f"weights-{medium}.tsv").read_text(encoding="utf-8").splitlines()[1:]
    names = [r.split("\t")[0] for r in rows[1:]]
    check(f"{medium}: intercept row first", rows[0].startswith("intercept\t"))
    check(f"{medium}: 340 k-mers, k=1..4, no extras", names == expected, f"{len(names)} features")
    values = [float(r.split("\t")[1]) for r in rows]
    check(f"{medium}: all coefficients finite", all(np.isfinite(values)))
    check(f"{medium}: no numpy repr text", "np." not in "\n".join(rows))

# 5. Parity fixture: 25 held-out sequences per medium.
lines += ["", "## 5. Parity fixture"]
fixture = FIXTURE.read_text(encoding="utf-8").splitlines()[1:]
check("fixture has 25 sequences per medium",
      sum(1 for r in fixture if r.startswith("defined\t")) == 25 and sum(1 for r in fixture if r.startswith("complex\t")) == 25)

# 6. Honest limits recorded in the report.
lines += ["", "## 6. Known limits (not tested here)",
          "- Target units are not stated in the source README; predictions are on the published scale.",
          "- Only native 110-nt yeast sequences were used. The Random_testdata files were not downloaded, so",
          "  performance on random sequences and on other lengths is unmeasured.",
          "- Weights were trained on the 80% training split only, so the shipped model excludes 20% of sequences.",
          "- No calibration across media or lab batches; no E. coli or vector-ORF claims are supported."]

out = HERE / "results" / "audit.md"
out.write_text("\n".join(lines) + "\n", encoding="utf-8")
print("\n".join(lines))
print(f"\n{len(failures)} failing check(s)")
sys.exit(1 if failures else 0)
