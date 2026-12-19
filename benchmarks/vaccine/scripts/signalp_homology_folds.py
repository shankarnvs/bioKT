"""Homology clusters and cluster-grouped 5-fold split for the signal-peptide training set.

Two proteins are linked when their pairwise identity is >= --identity and their coverage of the shorter sequence is
>= --coverage (both from signalp_homology_pairs.py). Clusters are the connected components of that graph. Whole
clusters are then assigned to 5 folds with StratifiedGroupKFold, so no cluster is split between training and test.

Usage:
  python signalp_homology_folds.py <training.tsv> <pairs.tsv> <out_folds.tsv> [--identity 0.30] [--coverage 0.5]

Output columns: accession, group (cluster id), fold. This is the format esm-cv-grouped reads.
"""
import argparse
import collections

from sklearn.model_selection import StratifiedGroupKFold


def components(n, edges):
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b in edges:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    return [find(i) for i in range(n)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("training")
    ap.add_argument("pairs")
    ap.add_argument("out")
    ap.add_argument("--identity", type=float, default=0.30)
    ap.add_argument("--coverage", type=float, default=0.5)
    args = ap.parse_args()

    rows = [line.split("\t") for line in open(args.training).read().splitlines()[1:] if line.strip()]
    accessions = [r[0] for r in rows]
    labels = [int(r[1]) for r in rows]
    pos = {acc: i for i, acc in enumerate(accessions)}

    edges = []
    lines = open(args.pairs).read().splitlines()[1:]
    for line in lines:
        a, b, ident, _, cov = line.split("\t")
        if float(ident) >= args.identity and float(cov) >= args.coverage:
            edges.append((pos[a], pos[b]))

    roots = components(len(rows), edges)
    sizes = collections.Counter(roots)
    group_ids = {root: g for g, (root, _) in enumerate(sizes.most_common())}
    groups = [group_ids[r] for r in roots]

    print(f"thresholds: identity >= {args.identity}, coverage >= {args.coverage}")
    print(f"pairs passing: {len(edges)} of {len(lines)} stored")
    print(f"clusters: {len(sizes)}; singletons: {sum(1 for c in sizes.values() if c == 1)}")
    print("largest clusters:", [c for _, c in sizes.most_common(8)])

    cv = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=42)
    fold = [0] * len(rows)
    for f, (_, test) in enumerate(cv.split(range(len(rows)), labels, groups)):
        for i in test:
            fold[i] = f

    for f in range(5):
        idx = [i for i in range(len(rows)) if fold[i] == f]
        pos_n = sum(labels[i] for i in idx)
        print(f"fold {f}: n={len(idx)} positives={pos_n} negatives={len(idx) - pos_n} clusters={len({groups[i] for i in idx})}")

    cluster_folds = collections.defaultdict(set)
    for i in range(len(rows)):
        cluster_folds[groups[i]].add(fold[i])
    split = sum(1 for s in cluster_folds.values() if len(s) > 1)
    print(f"clusters split across folds: {split} (must be 0)")

    with open(args.out, "w") as o:
        o.write("accession\tgroup\tfold\n")
        for i in range(len(rows)):
            o.write(f"{accessions[i]}\t{groups[i]}\t{fold[i]}\n")
    print("wrote", args.out)


if __name__ == "__main__":
    main()
