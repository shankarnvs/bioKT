"""Does ESMFold low confidence fall on the regions the design intends to be flexible?

Reads per-residue pLDDT (CA B-factor) from structure3d/construct_esmfold.pdb and assigns every residue to a
construct segment using the build order from allergen_construct_drivers.py. Reports, per segment class, the mean
pLDDT and the share of residues below 50 (low confidence) and at or above 70 (confident).

Intended design: HBHA (1-199) is the folded adjuvant domain and should be confident. Linkers (EAAAK, GPGPG,
HEYGAEALERAG, AAY, KK, His6) and the epitope blocks are short, flexible peptides and are expected to be low.

Usage (from benchmarks/vaccine):
  python scripts/esmfold_segment_check.py
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__)))
import allergen_construct_drivers as acd  # noqa: E402

PDB = "structure3d/construct_esmfold.pdb"
OUT = "results/structure/esmfold_segment_check.tsv"


def read_plddt(path):
    values = {}
    for line in open(path):
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            values[int(line[22:26])] = float(line[60:66])
    return values


def classify(seq):
    """Return {residue: segment class} for 1..len(seq)."""
    spans = acd.epitope_spans(seq)
    cls = {}
    for i in range(1, len(seq) + 1):
        cls[i] = "linker"
    for name, s, e in [("HBHA", *acd.HBHA), ("EAAAK", *acd.EAAAK), ("PADRE", *acd.PADRE), ("His6", *acd.HIS)]:
        for i in range(s, e + 1):
            cls[i] = name
    for name, s, e in spans:
        kind = name.split("_")[0]
        kind = "HTL_epitope" if kind.startswith("HTL") else "CTL_epitope" if kind.startswith("CTL") else "Bcell_epitope"
        for i in range(s, e + 1):
            cls[i] = kind
    return cls


def main():
    seq = acd.read_construct()
    plddt = read_plddt(PDB)
    assert len(plddt) == len(seq), (len(plddt), len(seq))
    cls = classify(seq)

    groups = {}
    for i in range(1, len(seq) + 1):
        groups.setdefault(cls[i], []).append(plddt[i])

    order = ["HBHA", "EAAAK", "PADRE", "HTL_epitope", "CTL_epitope", "Bcell_epitope", "linker", "His6"]
    lines = ["segment\tresidues\tmean_plddt\tfraction_below_50\tfraction_ge_70\texpected"]
    expected = {"HBHA": "confident", "EAAAK": "flexible", "PADRE": "flexible", "HTL_epitope": "flexible",
                "CTL_epitope": "flexible", "Bcell_epitope": "flexible", "linker": "flexible", "His6": "flexible"}
    for k in order:
        v = groups.get(k, [])
        if not v:
            continue
        mean = sum(v) / len(v)
        below = sum(1 for x in v if x < 50) / len(v)
        ge70 = sum(1 for x in v if x >= 70) / len(v)
        lines.append(f"{k}\t{len(v)}\t{mean:.1f}\t{below:.3f}\t{ge70:.3f}\t{expected[k]}")

    low = [i for i in range(1, len(seq) + 1) if plddt[i] < 50]
    high_outside_hbha = [i for i in range(1, len(seq) + 1) if plddt[i] >= 70 and cls[i] != "HBHA"]
    lines.append(f"residues_below_50_total\t{len(low)}\t\t\t\t")
    lines.append(f"residues_ge_70_outside_HBHA\t{len(high_outside_hbha)}\t\t\t\t")
    txt = "\n".join(lines) + "\n"
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    open(OUT, "w").write(txt)
    print(txt)


if __name__ == "__main__":
    main()
