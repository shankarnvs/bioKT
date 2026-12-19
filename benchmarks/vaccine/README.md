# MTBV8 multi-epitope vaccine: BioKt benchmark

This benchmark rebuilds the MTBV8 *M. tuberculosis* multi-epitope vaccine from Andongma et al.,
*Computational and Structural Biotechnology Journal* 21 (2023) 991-1004, and compares BioKt's
outputs with the values the paper reports.

Only the steps BioKt implements are benchmarked. The rest of the paper's pipeline (MHC binding,
IFN-gamma, antigenicity, allergenicity, structure prediction, docking, molecular dynamics, immune
simulation) is not in BioKt. Those steps are listed as `not_reproduced` in `results/metrics.tsv` and
are not approximated.

## Inputs

- `data/paper_table2_epitopes.tsv`: 41 selected epitopes from Table 2 (15 CTL, 16 HTL, 10 B-cell), in paper order.
  Each one was checked against the source proteins. All 41 occur in exactly one of the eight proteins.
- `data/uniprot/*.fasta`: the nine sequences from UniProt (eight candidate proteins and the HBHA adjuvant).
  Source and licence in `data/uniprot/README.txt`.

## Run

From the repository root, after `biokt\gradlew.bat -p biokt installDist`:

```powershell
java -cp "biokt/build/install/biokt/lib/*" benchmarks/vaccine/MtbV8Benchmark.java benchmarks/vaccine
```

Outputs are written to `benchmarks/vaccine/results/`: `metrics.tsv`, `MTBV8_construct.fasta`,
`MTBV8_codon_optimized_ecoli.fasta`, `epitope_locations.tsv`, `bcell_candidates.tsv`, and `bcell_per_epitope.tsv`.

## Results

| Step | Metric | Paper | BioKt | Status |
|---|---|---|---|---|
| Epitopes | Located in source proteins | 41 | 41 of 41 | reproduced |
| Construct | Length incl. His6 (aa) | 933 | 933 | reproduced |
| ProtParam | MW (kDa) | 94.84 | 94.85 | reproduced |
| ProtParam | pI | 8.91 | 8.91 | reproduced |
| ProtParam | Instability index | 26.44 | 26.07 | reproduced (within 1.0) |
| ProtParam | GRAVY | -0.32 | -0.32 | reproduced |
| ProtParam | Aliphatic index (driver formula) | 71.91 | 71.91 | reproduced |
| Solubility | E. coli expression class | soluble | INSOLUBLE (margin +1.76) | **disagrees** |
| B-cell | Paper's 10 epitopes covered by BioKt candidates | - | 4 of 10 (40%) | **below chance** (54%) |
| Codon | GC % (E. coli) | 54.81 | 66.17 | differs |
| Codon | CAI (E. coli) | 0.99 | 0.998 | inconclusive (table unreliable) |
| Codon | NcoI / XhoI sites in CDS | 0 | 0 | reproduced |

Secondary structure was not compared. BioKt returns composition fractions (42.1/38.5 helix,
46.1/30.0 coil, 11.8/27.2 strand), not PSIPRED predictions.

## Findings

1. **The construct reproduces.** Build order (HBHA, EAAAK, PADRE, GPGPG, 16 HTL, HEYGAEALERAG, 15 CTL
   joined by AAY, HEYGAEALERAG, 10 B-cell joined by KK, His6) gives 933 aa only with the current UniProt
   HBHA sequence (199 aa), counting the His6 tag. Table 1 gives HBHA as 205 aa, and every other Table 1
   length also differs from the current UniProt entry. The paper's Table 1 lengths probably come from an
   earlier sequence release. This is a documentation discrepancy in the paper, not a BioKt error.
2. **Physicochemical descriptors reproduce** within rounding. This is the strongest part of the benchmark,
   but it tests only arithmetic on the same sequence, not the immunology.
3. **The B-cell heuristic is weak here.** BioKt's Parker-window candidates cover 4 of the paper's 10
   B-cell epitopes (50% or more of residues), while a random 16-mer in these proteins has a 54% chance
   under the same candidate set. With n = 10 the estimate is very uncertain, but there is no sign that the
   heuristic does better than chance. Expected, since BioKt's `EpitopePredictor` is documented as a
   heuristic and the paper used ABCpred and BepiPred.
4. **Solubility disagrees.** BioKt's E. coli composition model calls the construct insoluble. The paper
   reports it as soluble (proteinSol 0.54). These are different models, but they answer the same
   question, so the disagreement is reported as is.
5. **Codon optimization is not a fair test.** BioKt's only E. coli table is a 14-CDS sample, which
   BioKt flags as unreliable. The GC and CAI values are therefore inconclusive. The optimizer also leaves
   17 homopolymer runs longer than 4 bases, because it only treats that limit as soft. The paper used JCAT.

## Caveats

- The aliphatic index is not a BioKt function. The driver computes it from the standard ProtParam formula.
- Epitope protein assignments come from sequence search, not from the extracted table layout, which was
  inconsistent in places.
- Cloning into pET-28a(+) is not simulated because the vector sequence is not in the repository.
- Signal-peptide removal (SignalP, TargetP) was not applied. Those tools are not in BioKt, and the
  epitope positions were located in the full-length sequences.
- Tolerances are set in `MtbV8Benchmark.java`, next to the metric they apply to.
