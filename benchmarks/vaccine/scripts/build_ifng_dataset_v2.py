"""Build the v2 IFN-gamma peptide dataset from the rows written by extract_ifng_rows_v2.py.

Steps (each step's counts go to the report):
  1. Defined HLA restriction: keep rows whose restriction is an allele (e.g. HLA-A*02:01, HLA-DRB1*01:01).
     Class-only ("HLA class I") and serotype-only ("HLA-A2", "HLA-DR") restrictions are dropped.
  2. Publication and source protein, taken from the epitope record: the source molecule IRI, else the
     source molecule name, else the molecule parent (fallback). Rows with no PMID, no protein or no start
     position cannot be grouped or placed in a library, so they are dropped from the dataset (counted).
  3. Overlapping peptide libraries: within one (publication, source protein), identical peptides are
     collapsed, then peptides whose residues overlap an already-kept peptide are dropped. Peptides are
     taken in order of start position, so a 15-mer scan keeps a non-overlapping tiling.
  4. Conflicting results are resolved, not discarded. Per publication, a peptide is positive if any of its
     assays is positive. Per peptide, the label is the majority over publications. A tie is decided by the
     mean response strength of its positive publications (>= 0.5 is positive).
  5. Response strength (0-1), kept from the qualitative result:
        Negative 0.00, Positive-Low 0.25, Positive 0.50, Positive-Intermediate 0.75, Positive-High 1.00
     Per publication, the strength is the strongest positive result (0 if negative). The peptide's
     response_strength is the mean over its publications.
  6. Length-matched negatives: the positive and negative sets are matched on length, so that length alone
     cannot separate them. For each length, the larger class is subsampled to the count of the smaller one.

Outputs:
    derived/ifng_dataset_v2_assays.tsv    (git-ignored) assay rows after steps 1-3
    derived/ifng_dataset_v2_peptides.tsv  (git-ignored) one row per peptide after steps 4-6
    results/ifng/dataset_v2_report.tsv    step counts (tracked)
    results/ifng/dataset_v2_by_protein.tsv      per source protein
    results/ifng/dataset_v2_by_publication.tsv  per publication (PMID)

Options:
    --mhc-class I|II   keep only rows whose MHC class column matches (I = CD8 assays, II = CD4 assays).
                       Outputs get a suffix (_class1, _class2). Without the option, all classes are used
                       and the file names are unchanged.

Usage (repository root):
    python benchmarks/vaccine/scripts/build_ifng_dataset_v2.py
    python benchmarks/vaccine/scripts/build_ifng_dataset_v2.py --mhc-class I
"""
import argparse
import collections
import csv
import random
import re
from pathlib import Path

ROWS = Path("benchmarks/vaccine/data/iedb/derived/ifng_rows_v2.tsv")
DERIVED = Path("benchmarks/vaccine/data/iedb/derived")
RESULTS = Path("benchmarks/vaccine/results/ifng")
STRENGTH = {
    "Negative": 0.0,
    "Positive-Low": 0.25,
    "Positive": 0.5,
    "Positive-Intermediate": 0.75,
    "Positive-High": 1.0,
}
ALLELE = re.compile(r"\*\d")
SEED = 1


def protein_key(row):
    """Source protein from the epitope record: IRI, then name, then molecule parent."""
    if row["source_iri"]:
        return row["source_iri"], row["source_molecule"] or row["parent_protein"]
    if row["source_molecule"]:
        return row["source_molecule"], row["source_molecule"]
    if row["parent_protein"]:
        return row["parent_protein"], row["parent_protein"]
    return "", ""


def load_rows(report, mhc_class=None):
    with open(ROWS, encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    report.append(("0 human linear IFN-gamma assay rows (extraction output)", len(rows), len(rows)))
    if mhc_class is not None:
        before = len(rows)
        rows = [r for r in rows if r["mhc_class"].strip() == mhc_class]
        report.append((f"0 MHC class {mhc_class} restriction", before, len(rows)))

    allele_rows = [r for r in rows if ALLELE.search(r["mhc_name"])]
    report.append(("1 defined HLA restriction (allele, e.g. HLA-A*02:01)", len(rows), len(allele_rows)))

    # Publication is required: overlap is checked within a publication, and grouping is by publication.
    with_pmid = [r for r in allele_rows if r["pmid"]]
    report.append(("2 publication (PMID) present", len(allele_rows), len(with_pmid)))

    placeable, unplaced = [], []
    for r in with_pmid:
        key, name = protein_key(r)
        r["protein_key"], r["protein_name"] = key, name
        if key and r["start"].isdigit():
            placeable.append(r)
        else:
            unplaced.append(r)
    report.append(("2 source protein and start position present", len(with_pmid), len(placeable)))
    return placeable, unplaced


def remove_overlapping_libraries(rows, report):
    """Step 3: keep a non-overlapping tiling per (publication, source protein)."""
    # One entry per (pmid, protein, peptide). Keep the first start position and the strongest result.
    entries = {}
    for r in rows:
        key = (r["pmid"], r["protein_key"], r["peptide"])
        if key not in entries:
            entries[key] = {"pmid": r["pmid"], "protein_key": r["protein_key"],
                            "protein_name": r["protein_name"], "peptide": r["peptide"],
                            "start": int(r["start"]), "assays": []}
        entries[key]["assays"].append(r)
    collapsed = list(entries.values())

    groups = collections.defaultdict(list)
    for e in collapsed:
        groups[(e["pmid"], e["protein_key"])].append(e)

    kept, dropped = [], []
    for members in groups.values():
        members.sort(key=lambda e: (e["start"], -len(e["peptide"]), e["peptide"]))
        intervals = []
        for e in members:
            lo, hi = e["start"], e["start"] + len(e["peptide"]) - 1
            if any(not (hi < a or lo > b) for a, b in intervals):
                dropped.append(e)
                continue
            intervals.append((lo, hi))
            kept.append(e)
    report.append(("3 identical peptides collapsed (publication, protein, peptide)", len(rows), len(collapsed)))
    report.append(("3 overlapping library peptides removed", len(collapsed), len(kept)))
    return kept, dropped


def study_outcome(assays):
    """Publication-level result for one peptide: (is_positive, strength)."""
    pos = [STRENGTH[a["qualitative"]] for a in assays if a["qualitative"].startswith("Positive")]
    if pos:
        return 1, max(pos)
    return 0, 0.0


def resolve_peptides(assays_kept):
    """Step 4 and 5: one row per peptide, conflicts resolved by majority over publications."""
    by_peptide = collections.defaultdict(lambda: collections.defaultdict(list))
    for e in assays_kept:
        by_peptide[e["peptide"]][e["pmid"]].extend(e["assays"])

    out = []
    tie_decisions = collections.Counter()
    for peptide, studies in by_peptide.items():
        outcomes = {pmid: study_outcome(a) for pmid, a in studies.items()}
        n_pos = sum(1 for o, _ in outcomes.values() if o)
        n_neg = len(outcomes) - n_pos
        pos_strengths = [s for o, s in outcomes.values() if o]
        if n_pos > n_neg:
            label, how = 1, "majority"
        elif n_neg > n_pos:
            label, how = 0, "majority"
        else:
            mean_pos = sum(pos_strengths) / len(pos_strengths) if pos_strengths else 0.0
            label = 1 if mean_pos >= 0.5 else 0
            how = "tie: positive" if label else "tie: negative"
        if n_pos and n_neg:
            tie_decisions["conflicting peptides"] += 1
            tie_decisions[how] += 1
        strength = sum(s for _, s in outcomes.values()) / len(outcomes)
        out.append({
            "peptide": peptide,
            "length": len(peptide),
            "label": label,
            "response_strength": round(strength, 4),
            "n_pos_publications": n_pos,
            "n_neg_publications": n_neg,
            "conflict": int(n_pos > 0 and n_neg > 0),
            "resolution": how,
            "publications": ";".join(sorted(studies)),
        })
    return out, tie_decisions


def length_matched(peptides, rng):
    """Step 6: subsample the larger class per length so both classes have the same length distribution."""
    by_len = collections.defaultdict(lambda: {0: [], 1: []})
    for p in peptides:
        by_len[p["length"]][p["label"]].append(p)
    chosen = []
    for length in sorted(by_len):
        pos, neg = by_len[length][1], by_len[length][0]
        n = min(len(pos), len(neg))
        if n == 0:
            continue
        rng.shuffle(pos)
        rng.shuffle(neg)
        chosen.extend(pos[:n])
        chosen.extend(neg[:n])
    return chosen


def write_groupings(kept, peptides, out_dir, suffix=""):
    """Per source protein and per publication: peptide counts and label counts after cleaning."""
    label = {p["peptide"]: p["label"] for p in peptides}
    by_protein = collections.defaultdict(lambda: {"name": "", "peptides": set(), "pmids": set()})
    by_pmid = collections.defaultdict(lambda: {"peptides": set(), "proteins": set()})
    for e in kept:
        if e["peptide"] not in label:
            continue
        g = by_protein[e["protein_key"]]
        g["name"] = g["name"] or e["protein_name"]
        g["peptides"].add(e["peptide"])
        g["pmids"].add(e["pmid"])
        by_pmid[e["pmid"]]["peptides"].add(e["peptide"])
        by_pmid[e["pmid"]]["proteins"].add(e["protein_key"])

    prot_rows = []
    for key, g in by_protein.items():
        labels = [label[p] for p in g["peptides"]]
        prot_rows.append({"protein": g["name"], "protein_iri": key, "publications": len(g["pmids"]),
                          "peptides": len(labels), "positive": sum(labels), "negative": len(labels) - sum(labels)})
    prot_rows.sort(key=lambda r: -r["peptides"])
    write_tsv(out_dir / f"dataset_v2{suffix}_by_protein.tsv", prot_rows,
              ["protein", "protein_iri", "publications", "peptides", "positive", "negative"])

    pmid_rows = []
    for pmid, g in by_pmid.items():
        labels = [label[p] for p in g["peptides"]]
        pmid_rows.append({"pmid": pmid, "proteins": len(g["proteins"]), "peptides": len(labels),
                          "positive": sum(labels), "negative": len(labels) - sum(labels)})
    pmid_rows.sort(key=lambda r: -r["peptides"])
    write_tsv(out_dir / f"dataset_v2{suffix}_by_publication.tsv", pmid_rows,
              ["pmid", "proteins", "peptides", "positive", "negative"])


def write_tsv(path, rows, fields):
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mhc-class", choices=["I", "II"], default=None)
    args = parser.parse_args()
    suffix = "" if args.mhc_class is None else ("_class1" if args.mhc_class == "I" else "_class2")

    DERIVED.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    report = []

    placeable, unplaced = load_rows(report, args.mhc_class)
    kept, dropped = remove_overlapping_libraries(placeable, report)

    peptides, tie_decisions = resolve_peptides(kept)
    report.append(("4 peptides after conflict resolution", len(peptides), len(peptides)))
    report.append(("4 conflicting peptides resolved by majority", tie_decisions["conflicting peptides"],
                   tie_decisions["majority"]))
    report.append(("4 conflicting peptides resolved by tie rule", tie_decisions["conflicting peptides"],
                   tie_decisions["tie: positive"] + tie_decisions["tie: negative"]))

    balanced = length_matched(peptides, random.Random(SEED))
    for p in peptides:
        p["length_matched"] = 0
    matched_ids = {id(p) for p in balanced}
    for p in peptides:
        p["length_matched"] = int(id(p) in matched_ids)
    pos_before = sum(1 for p in peptides if p["label"] == 1)
    neg_before = len(peptides) - pos_before
    pos_after = sum(1 for p in balanced if p["label"] == 1)
    report.append(("6 length-matched: positives", pos_before, pos_after))
    report.append(("6 length-matched: negatives", neg_before, len(balanced) - pos_after))

    write_tsv(DERIVED / f"ifng_dataset_v2{suffix}_peptides.tsv", peptides,
              ["peptide", "length", "label", "response_strength", "n_pos_publications",
               "n_neg_publications", "conflict", "resolution", "publications", "length_matched"])
    write_tsv(DERIVED / f"ifng_dataset_v2{suffix}_assays.tsv",
              [{"pmid": e["pmid"], "protein": e["protein_key"], "protein_name": e["protein_name"],
                "peptide": e["peptide"], "start": e["start"],
                "qualitative": ";".join(sorted({a["qualitative"] for a in e["assays"]})),
                "alleles": ";".join(sorted({a["mhc_name"] for a in e["assays"]})),
                "methods": ";".join(sorted({a["method"] for a in e["assays"]}))} for e in kept],
              ["pmid", "protein", "protein_name", "peptide", "start", "qualitative", "alleles", "methods"])

    write_groupings(kept, peptides, RESULTS, suffix)

    with open(RESULTS / f"dataset_v2{suffix}_report.tsv", "w", encoding="utf-8", newline="") as f:
        f.write("step\tcount_before\tcount_after\n")
        for step, before, after in report:
            f.write(f"{step}\t{before}\t{after}\n")

    print("\n".join(f"{s}\t{b}\t{a}" for s, b, a in report))


if __name__ == "__main__":
    main()
