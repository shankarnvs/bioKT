"""Pairwise homology for the signal-peptide training set.

Candidate pairs are every pair of proteins that share at least one 5-mer (common 5-mers, found in more than 400
proteins, are ignored). Each candidate is aligned with a local Smith-Waterman alignment (BLOSUM62, gap open -11,
extend -1) using Biopython. The output keeps pairs with identity >= MIN_IDENTITY over the aligned columns.

Usage:
  python signalp_homology_pairs.py <training.tsv> <out_pairs.tsv>

Output columns: a, b, identity, aligned_len, coverage_min (aligned residues / shorter sequence length).
"""
import collections
import itertools
import sys
from multiprocessing import Pool

from Bio import Align
from Bio.Align import substitution_matrices

MIN_IDENTITY = 0.20
MAX_5MER_FREQ = 400
WORKERS = 3

_seqs = []
_aligner = None


def _init(seqs):
    global _seqs, _aligner
    _seqs = seqs
    _aligner = Align.PairwiseAligner()
    _aligner.mode = "local"
    _aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    _aligner.open_gap_score = -11
    _aligner.extend_gap_score = -1


def _align(pair):
    a, b = pair
    sa, sb = _seqs[a], _seqs[b]
    best = _aligner.align(sa, sb)[0]
    identical = 0
    aligned = 0
    for (ba, ea), (bb, eb) in zip(*best.aligned):
        for k in range(ea - ba):
            aligned += 1
            if sa[ba + k] == sb[bb + k]:
                identical += 1
    if aligned == 0:
        return None
    identity = identical / aligned
    if identity < MIN_IDENTITY:
        return None
    coverage = aligned / min(len(sa), len(sb))
    return (a, b, identity, aligned, coverage)


def main(training, out):
    rows = [line.split("\t") for line in open(training).read().splitlines()[1:] if line.strip()]
    # BLOSUM62 covers the 20 standard residues plus X. Rare letters (B, Z, U, O, ...) become X.
    standard = set("ACDEFGHIKLMNPQRSTVWYX")
    seqs = ["".join(c if c in standard else "X" for c in r[3].upper()) for r in rows]
    accessions = [r[0] for r in rows]

    index = collections.defaultdict(set)
    for i, s in enumerate(seqs):
        for k in range(len(s) - 4):
            index[s[k:k + 5]].add(i)
    candidates = set()
    for ids in index.values():
        if 1 < len(ids) <= MAX_5MER_FREQ:
            candidates.update(itertools.combinations(sorted(ids), 2))
    candidates = sorted(candidates)
    print(f"candidates: {len(candidates)}", flush=True)

    kept = 0
    with Pool(WORKERS, initializer=_init, initargs=(seqs,)) as pool, open(out, "w") as o:
        o.write("a\tb\tidentity\taligned_len\tcoverage_min\n")
        for n, hit in enumerate(pool.imap_unordered(_align, candidates, chunksize=200), 1):
            if hit is not None:
                a, b, identity, aligned, coverage = hit
                o.write(f"{accessions[a]}\t{accessions[b]}\t{identity:.4f}\t{aligned}\t{coverage:.4f}\n")
                kept += 1
            if n % 20000 == 0:
                print(f"aligned {n}/{len(candidates)}, kept {kept}", flush=True)
    print(f"done: kept {kept} pairs with identity >= {MIN_IDENTITY}", flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
