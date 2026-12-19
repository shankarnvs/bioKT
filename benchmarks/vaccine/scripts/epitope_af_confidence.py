"""Per-epitope AlphaFold pLDDT in each epitope's native source protein.

Shows how confident the native structure is at each epitope position, separately from the fused
construct model (ESMFold), where the same epitopes sit in a low-confidence chain.
Usage (repository root):
    python benchmarks/vaccine/scripts/epitope_af_confidence.py
"""
import csv
import statistics

LIB = "benchmarks/vaccine/data/structures/library"
LOC = "benchmarks/vaccine/results/epitope_locations.tsv"
OUT = "benchmarks/vaccine/results/structure/epitope_af_plddt.tsv"
ACC = {"EspA": "P9WJE1", "Mpt63": "P9WIP1", "LprA": "P9WK55", "PPE18": "L7N675", "EsxA": "P9WNK7",
       "EsxB": "P9WNK5", "LppX": "P9WK65", "EspC": "P9WJD7", "HBHA": "P9WIP9"}


def load_ca_plddt(acc):
    res = {}
    with open(f"{LIB}/AF-{acc}-F1-model_v6.pdb", encoding="utf-8") as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                res[int(line[22:26])] = float(line[60:66])
    return res


plddt = {name: load_ca_plddt(acc) for name, acc in ACC.items()}
rows = []
with open(LOC, encoding="utf-8") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        s, n, src = int(r["start_1based"]), int(r["length"]), r["source_protein"]
        vals = [plddt[src][i] for i in range(s, s + n) if i in plddt[src]]
        rows.append((r["class"], r["peptide"], src, s, n, statistics.mean(vals), min(vals)))

with open(OUT, "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["class", "peptide", "source_protein", "start", "length", "mean_plddt", "min_plddt", "confident_ge70"])
    for c, p, src, s, n, m, mn in rows:
        w.writerow([c, p, src, s, n, f"{m:.2f}", f"{mn:.2f}", int(m >= 70)])

for cls in ("CTL", "HTL", "Bcell"):
    m = [x[5] for x in rows if x[0] == cls]
    print(f"{cls}: n={len(m)} mean={statistics.mean(m):.1f} confident(>=70)={sum(v >= 70 for v in m)}")
print(f"all: n={len(rows)} confident(>=70)={sum(x[5] >= 70 for x in rows)}")
print("wrote", OUT)
