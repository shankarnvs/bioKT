"""Which construct segments drive the allergen call for MTBV8?

Builds variants of the 933-aa construct, scores them with the existing allergenicity `score` command
(k-NN on ACC descriptors, trained on data/allergen/training.tsv), and reports how far each variant moves
the full-construct score.

Variants:
  deletions (the construct minus one region):   HBHA, EAAAK, PADRE, HTL block, CTL block, B-cell block, each epitope
  single segments (the region alone):           HBHA, PADRE, HTL block, CTL block, B-cell block

Epitope positions come from data/paper_table2_epitopes.tsv, matched in build order (HTL, CTL, B-cell), taking the
first occurrence after the previous epitope. Four peptides occur twice in the construct; this rule picks the right one.

Caveat: single epitopes are 9 to 16 residues long. The allergen model was trained on full proteins, so per-epitope
scores describe the model's sensitivity to that region, not an allergen call on the peptide.

Usage (from benchmarks/vaccine):
  python scripts/allergen_construct_drivers.py
"""
import csv
import os
import subprocess

# Repository root, derived from this file's location (benchmarks/vaccine/scripts/).
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
VACCINE = f"{ROOT}/benchmarks/vaccine"
BIOKT = f"{ROOT}/biokt"
OUT = f"{VACCINE}/results/allergenicity/construct_drivers"
# Path to kotlin-stdlib-1.9.22.jar (found in the Gradle cache after a build).
STDLIB = os.environ.get("KOTLIN_STDLIB_JAR", "")
if not STDLIB:
    raise SystemExit("Set KOTLIN_STDLIB_JAR to the path of kotlin-stdlib-1.9.22.jar "
                     "(Gradle cache: ~/.gradle/caches/modules-2/files-2.1/org.jetbrains.kotlin/kotlin-stdlib/)")
CLASSPATH = os.pathsep.join([f"{BIOKT}/build/classes/kotlin/main", f"{BIOKT}/build/resources/main", STDLIB])

# Block boundaries (1-based, inclusive), from the build order in README.md.
HBHA = (1, 199)
EAAAK = (200, 204)
PADRE = (205, 217)
HTL_BLOCK = (218, 537)     # GPGPG linker + 16 HTL epitopes
LINK_HTL_CTL = (538, 549)  # HEYGAEALERAG
CTL_BLOCK = (550, 737)     # 15 CTL epitopes with linkers
LINK_CTL_B = (738, 749)    # HEYGAEALERAG
BCELL_BLOCK = (750, 927)   # 10 B-cell epitopes with KK linkers
HIS = (928, 933)


def read_construct():
    with open(f"{VACCINE}/results/MTBV8_construct.fasta") as f:
        return "".join(line.strip() for line in f if not line.startswith(">"))


def epitope_spans(seq):
    rows = list(csv.DictReader(open(f"{VACCINE}/data/paper_table2_epitopes.tsv"), delimiter="\t"))
    spans = []
    pos = PADRE[1]
    for cls in ["HTL", "CTL", "Bcell"]:
        for e in sorted([r for r in rows if r["class"] == cls], key=lambda r: int(r["paper_order"])):
            p = e["peptide"]
            j = seq.find(p, pos)
            if j < 0:
                raise RuntimeError(f"{cls} {e['paper_order']} {p} not found after position {pos}")
            spans.append((f"{cls}{e['paper_order']}_{p}", j + 1, j + len(p)))
            pos = j + len(p)
    return spans


def cut(seq, start, end):
    """Remove residues start..end (1-based, inclusive)."""
    return seq[: start - 1] + seq[end:]


def keep(seq, start, end):
    return seq[start - 1: end]


def build_variants(seq):
    spans = epitope_spans(seq)
    v = {"full_construct": seq}
    v["del_HBHA"] = cut(seq, *HBHA)
    v["del_EAAAK"] = cut(seq, *EAAAK)
    v["del_PADRE"] = cut(seq, *PADRE)
    v["del_HTL_block"] = cut(seq, *HTL_BLOCK)
    v["del_CTL_block"] = cut(seq, *CTL_BLOCK)
    v["del_Bcell_block"] = cut(seq, *BCELL_BLOCK)
    v["del_His6"] = cut(seq, *HIS)
    for name, s, e in spans:
        v[f"del_{name}"] = cut(seq, s, e)
    v["alone_HBHA"] = keep(seq, *HBHA)
    v["alone_PADRE"] = keep(seq, *PADRE)
    v["alone_HTL_epitopes"] = "".join(keep(seq, s, e) for name, s, e in spans if name.startswith("HTL"))
    v["alone_CTL_epitopes"] = "".join(keep(seq, s, e) for name, s, e in spans if name.startswith("CTL"))
    v["alone_Bcell_epitopes"] = "".join(keep(seq, s, e) for name, s, e in spans if name.startswith("Bcell"))
    return v


def write_fasta(variants, path):
    with open(path, "w") as f:
        for name, s in variants.items():
            f.write(f">{name}\n")
            for i in range(0, len(s), 60):
                f.write(s[i:i + 60] + "\n")


def score(fasta, out):
    subprocess.run(
        ["java", "-Xmx2g", "-cp", CLASSPATH, "biokt.allergenicity.AllergenicityMainKt", "score",
         f"{VACCINE}/data/allergen/training.tsv", fasta, out],
        check=True,
    )


def main():
    os.makedirs(OUT, exist_ok=True)
    seq = read_construct()
    variants = build_variants(seq)
    fasta = f"{OUT}/variants.fasta"
    scores_tsv = f"{OUT}/variant_scores.tsv"
    write_fasta(variants, fasta)
    score(fasta, scores_tsv)

    rows = list(csv.DictReader(open(scores_tsv), delimiter="\t"))
    by_name = {r["entry"]: r for r in rows}
    full = float(by_name["full_construct"]["p_allergen"])
    lines = ["variant\tlength\tp_allergen\tdelta_vs_full\tcall"]
    for name in variants:
        r = by_name[name]
        p = float(r["p_allergen"])
        lines.append(f"{name}\t{len(variants[name])}\t{p:.3f}\t{p - full:+.3f}\t{r['call']}")
    summary = "\n".join(lines) + "\n"
    open(f"{OUT}/driver_summary.tsv", "w").write(summary)
    print(summary)


if __name__ == "__main__":
    main()
