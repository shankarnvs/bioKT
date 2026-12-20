# MTBV8 vaccine benchmark: case study

Written for: a student who wants a complete worked example of a BioKt project, including what did not work.

## 1. What the study is

The study rebuilds the MTBV8 multi-epitope vaccine against *Mycobacterium tuberculosis* from Andongma et al.,
*Computational and Structural Biotechnology Journal* 21 (2023) 991-1004, and compares BioKt's outputs with the
values the paper reports. The source PDF was not included in the repository.

The study answers one question for each step of the paper's pipeline: **can BioKt do this step, and does its
answer agree with the paper?** Steps that BioKt does not implement are marked "not reproduced". They are not
approximated.

It is a computational study. No vaccine was made or tested, and nothing here shows that the construct is
immunogenic, safe or protective.

## 2. Status at a glance

| Pipeline step (paper) | BioKt status | Result | Where to look |
|---|---|---|---|
| Epitope selection and location (41 epitopes) | Reproduced | 41 of 41 found in exactly one of eight proteins | Section 3.1 |
| Construct assembly (933 aa) | Reproduced | 933 aa with His6 tag, using the current UniProt HBHA (199 aa) | Section 3.2 |
| Physicochemical properties (ProtParam) | Reproduced within rounding | MW 94.85 kDa (paper 94.84); pI 8.91 (8.91); GRAVY -0.32 (-0.32); instability 26.07 (26.44) | Section 3.3 |
| Solubility in *E. coli* | **Disagrees** | Insoluble, margin +1.76 (paper: soluble, proteinSol 0.54) | Section 3.4 |
| B-cell epitope prediction | **Below chance** | 4 of 10 paper epitopes covered; background 54% | Section 3.5 |
| MHC class I (CTL) | **Near chance** | AUC 0.59 on paper CTLs against background 9-mers | Section 3.6 |
| IFN-gamma inducing epitopes | Built; **does not beat chance** | Held-out AUC about 0.53; external test 0.52 | Section 3.7 |
| Antigenicity | Proxy only | Construct probability 0.948 (VaxiJen 0.97); 7 of 8 proteins called antigenic (paper: 8) | Section 3.8 |
| Allergenicity (AllerTOP) | Implemented; cross-validated | 10-fold CV accuracy 0.806 (paper's tool reports 0.887) | Section 3.9 |
| Signal peptide removal | Benchmarked | Homology-clustered CV: sensitivity 0.956, specificity 0.981 (no cleavage-site prediction) | Section 3.10 |
| Secondary structure | Composition proxy, then a trained model | Trained MLP Q3 0.715 (majority 0.504) | Section 3.11 |
| Codon optimisation, *E. coli* | Reproduced for constraints; GC differs | GC 66.2% (paper 54.8%); NcoI/XhoI absent from CDS | Section 3.12 |
| 3D models of the construct | Built; **not validated** | Coarse Cα trace; ESMFold mean pLDDT 30.0 | Section 3.13 |
| TLR4 docking | **Not validated** | MD-2 positive control recovers the site in 1 of 3 seeds | Section 3.14 |
| HTL (class II) binding by NetMHCIIpan, IEDB class I immunogenicity, immune simulation, molecular dynamics, disorder prediction, cloning simulation, tertiary-structure refinement and validation | Not reproduced | Not implemented. BioKt has a trained class II PSSM, but the paper's HTL step used NetMHCIIpan, which BioKt does not reproduce. | [where the numbers are](#7-where-the-numbers-are) |

## 3. Results, step by step

### 3.1 Epitopes
- 41 epitopes from the paper's Table 2 (15 CTL, 16 HTL, 10 B-cell) were located by exact sequence search in the eight
  candidate proteins. Each occurs in exactly one protein. The paper's extracted table labels were inconsistent,
  so proteins were assigned by sequence.
- Input: `benchmarks/vaccine/data/paper_table2_epitopes.tsv` and `data/uniprot/*.fasta`.

### 3.2 Construct
- Build order: HBHA, EAAAK linker, PADRE, GPGPG linker, 16 HTL epitopes, HEYGAEALERAG, 15 CTL epitopes joined by AAY,
  HEYGAEALERAG, 10 B-cell epitopes joined by KK, His6 tag. This gives 933 aa only with the current UniProt HBHA
  (199 aa).
- The paper's Table 1 gives HBHA as 205 aa, and every other Table 1 length differs from the current UniProt
  entry (for example EspA 404 in the paper, 392 in UniProt). The paper's lengths probably come from an older
  sequence release. This is a documentation discrepancy in the paper, not a BioKt error.

### 3.3 Physicochemical properties
- These match within rounding. This is the strongest part of the benchmark, but it tests arithmetic on the same
  sequence, not the immunology.
- The aliphatic index is computed in the benchmark driver with the standard ProtParam formula. It is not a
  `ProteinAnalysis` function.

### 3.4 Solubility
- BioKt's *E. coli* composition model calls the construct insoluble (margin +1.76). The paper reports soluble.
- These are different models answering the same question. The disagreement is reported as it is.

### 3.5 B-cell epitopes
- BioKt's Parker-window candidates (`EpitopePrediction`) cover 4 of the paper's 10 B-cell epitopes (at least half
  of their residues). A random 16-mer in the same proteins has a 54% chance of being covered under the same
  candidate set.
- With n = 10 the estimate is very uncertain. The heuristic is documented as such, and the paper used ABCpred and
  BepiPred. The result says that this heuristic does not do better than chance on these epitopes.

### 3.6 MHC class I (CTL)
- The 5-allele PSSM scorer (`MhcIPredictor`) gives AUC 0.59 for the paper's 15 CTLs against all 9-mers in the eight
  proteins. Nine of 15 paper CTLs score above the background median.
- The paper's CTLs were chosen with NetMHCpan and immunogenicity filters. BioKt's scorer uses a different
  definition of binding. Results are biased toward longer paper peptides, which have more windows.
- See `models.md` section 2 for the per-allele held-out AUC.

### 3.7 IFN-gamma (IFNepitope-style)
- The v2 dataset came from the IEDB T-cell export: 9,872 peptides after conflict resolution, with length matching
  inside each split. Logistic regression reached AUC 0.528 on a publication holdout. Learning curves stayed at
  0.51 to 0.52.
- Neither SVM (0.537 linear, 0.545 RBF), a transformer (0.517), nor a residual CNN (0.534) beat chance meaningfully.
- The external IFNepitope set gave AUC 0.495 raw and 0.521 length-matched.
- The paper's hybrid model (motif + SVM) reports accuracy 0.821 and MCC 0.62 with random five-fold CV. Our
  reproduction reached 0.778 and MCC 0.495 at best. The gap is not explained (see section 5).
- The model that scores higher in the publication holdout (gradient boosting) was not kept, because its advantage
  did not hold across studies.
- Detail: `benchmarks/vaccine/results/ifng/RESULTS.md` (a generated results file, not in the public repository) and
  [SESSION_LOG.md](../SESSION_LOG.md) sections 8 and 10.

### 3.8 Antigenicity
- Proxy labels: positive if a protein contains a positive IEDB ligand peptide (1,581,617 unique peptides). Model:
  logistic regression on composition, length and hydropathy autocorrelation.
- Single split AUC 0.756, against 0.748 for length alone. Five-fold CV 0.742 ± 0.031.
- The paper uses VaxiJen 2.0 with a threshold of 0.4 and reports 0.97 for the construct. BioKt gives 0.948. Both
  call the construct antigenic, but the models and scales differ. BioKt calls 7 of the 8 candidate proteins
  antigenic (the paper: 8). The labels are the limit, not the model.

### 3.9 Allergenicity
- `AllerTopV2` is a k-NN classifier on ACC descriptors (E-descriptors, lag 5), following the AllerTOP v2 approach.
- 10-fold CV on 4,750 sequences: accuracy 0.806, MCC 0.612. The AllerTOP paper reports 0.887 and 0.775 on 4,854.
- Per-segment drivers (`allergen_construct_drivers.py`) show which parts of the construct move the allergen score.
  Those single epitopes are 9 to 16 residues long. The model was trained on full proteins, so the per-epitope
  scores describe sensitivity, not an allergen call on the peptide.
- The training data for this model is not in the repository. See [data guide](data-and-weights.md).

### 3.10 Signal peptide
- ESM-2 8M features with a logistic classifier, evaluated with homology-clustered five-fold CV (n = 1,898 sequences).
- Homology-clustered (40% identity) pooled result: sensitivity 0.956, specificity 0.981, accuracy 0.970, MCC 0.940.
  Random five-fold gives 0.955, 0.980, 0.969 and 0.938.
- The detector is a yes or no call. It does not predict the cleavage position. The cleavage-site counts that appear in
  earlier notes (79 of 489 exact, 209 of 489 within two residues) belong to the rule-based reference.
- Full procedure and numbers: [ML model history §3.7](ml-model-history.md).

### 3.11 Secondary structure
- Composition-only fractions (42.1 / 38.5 helix, 46.1 / 30.0 coil, 11.8 / 27.2 strand, paper / BioKt) are not
  comparable with PSIPRED 4.0.
- The trained 3-state MLP reaches Q3 0.7145 on 784 held-out proteins, against a majority-class baseline of 0.5042.
  Labels come from AlphaFold structures, not PSIPRED.

### 3.12 Codon optimisation
- *E. coli* GC: 66.2% (paper 54.8%). The paper used JCAT.
- CAI (0.998 vs paper 0.99) is inconclusive: BioKt's *E. coli* table is built from only 5,122 codons (a 14-CDS sample)
  and the code flags it as unreliable.
- NcoI and XhoI sites: zero in the CDS, as required.
- The optimiser reports 17 homopolymer runs longer than four bases. That limit is soft in the current design.

### 3.13 3D models of the construct
- **Unfolded (coarse Cα) model:** a restraint-based trace built from predicted secondary structure and contact
  numbers (`biokt.structure.ca3d`). It is not a fold.
- **Folded (ESMFold) model:** a 3B-parameter PyTorch model run on CPU. Mean pLDDT 30.0 overall; 62.0 for the HBHA
  adjuvant (residues 1 to 199). Low confidence elsewhere means the fused segments are not predicted with
  confidence. Two Cα atoms are 1.44 Å apart (residues 281 and 653), which real backbones do not allow.
- **Domain model:** AlphaFold domains (HBHA and others) placed in a whole-construct trace, so that confident
  regions keep their AlphaFold geometry. The fused construct is not predicted as one chain.
- Rebuild steps: [REBUILD.md](../benchmarks/vaccine/structure3d/REBUILD.md). The ESM-2 and ESMFold weight files are not in
  the repository. The generated structures are: `benchmarks/vaccine/structure3d/construct_esmfold.pdb` (ESMFold
  construct model), `construct_ca_model.pdb` (restraint-based Cα trace), and `domain_model/construct_domain_model.pdb`
  (AlphaFold domains in a whole-construct trace), with their summary tables and the pLDDT render
  `construct_esmfold_plddt_front.png`.

### 3.14 TLR4 docking
- Rigid-body CA-only docking (`RigidDocking`) of the construct model against human TLR4, with MD-2 from the 3FXI
  crystal complex as the positive control.
- The control: the search found the MD-2 site (best pose within 15 Å) in 1 of 3 seeds, and no pose within 5 Å RMSD
  among 13 poses. A second run found no clash-free pose for one seed.
- The docking results are therefore **not valid for any binding claim**. The paper reports a global energy of
  -40.28 with PatchDock and FireDock, which BioKt does not reproduce.

## 4. Failures and open questions

These are reported as results, not hidden.

1. **IFN-gamma does not beat chance** on the publication holdout, the external test, or with HLA features (about
   0.52 to 0.54 AUC).
2. **The hybrid IFNepitope model is not reproduced** (0.778 / 0.495 against the paper's 0.821 / 0.62). Possible
   causes that were not tested: the MERCI approximation (class tables, motif length, the 100-motif cap), the SVM
   feature set, and the paper's kernel and tuning.
3. **Antigenicity is a proxy.** VaxiJen's parameters are not available. The labels are the limit.
4. **B-cell prediction is at chance** on the paper's epitopes.
5. **Solubility and codon usage disagree** with the paper, for reasons stated in sections 3.4 and 3.12.
6. **Structure is not validated.** The folded model has low confidence outside HBHA and contains residues too far
   apart to be a real backbone.
7. **Docking fails its positive control.**

## 5. Open items recorded in the session log

From [SESSION_LOG.md](../SESSION_LOG.md) section 9:

- A hybrid reproduction gap remains (section 3.7 above).
- The class I dataset is limited by the unavailable Calis 2013 supplements. The CD8 assays from IEDB are used
  instead.
- An HLA-aware representation was tested (see `models.md`). It gives a small, consistent gain (about +0.02 AUC),
  but overall performance is still near chance.

## 6. How to rerun the parts that need no outside data

From the repository root, after building the library (see [getting started](getting-started.md)):

```bash
java -cp "biokt/build/install/biokt/lib/*" benchmarks/vaccine/MtbV8Benchmark.java benchmarks/vaccine
```

This writes `metrics.tsv`, the construct FASTA, the codon-optimised FASTA and the epitope location tables to
`benchmarks/vaccine/results/`. Those outputs are generated, so they are not committed.

Steps that need downloaded data are listed in [data guide](data-and-weights.md#4-what-each-task-needs).

**Clarification.** The datasets behind the trained models are not in this repository, and neither are the large
trained models. To rerun a model, download its data from the source in [ML model history §2](ml-model-history.md#2-datasets-what-they-are-where-they-come-from-and-where-to-put-them),
then rebuild it with the steps in [§4](ml-model-history.md#4-how-to-rebuild-each-model).

## 7. Where the numbers are

| Item | Where it lives | In the public repository |
|---|---|---|
| Benchmark table (paper vs BioKt, all steps) | `benchmarks/vaccine/results/metrics.tsv` | Generated by the driver |
| IFN-gamma model results | `benchmarks/vaccine/results/ifng/RESULTS.md` | Method described here; results not included |
| Signal peptide, allergenicity, seq2struct, structure tables | `benchmarks/vaccine/results/` | Generated by the scripts |
| Docking logs | `benchmarks/vaccine/structure3d/docking_search_control_*.log` | Not included |
| Full development log | `SESSION_LOG.md` | Included |

## 8. Limitations

- Computational only. No wet-lab validation, no immunogenicity assay, no safety data.
- The paper's Table 1 lengths and some epitope assignments are inconsistent with current UniProt. The benchmark
  documents that rather than correcting it silently.
- BioKt's epitope, B-cell, solubility and secondary-structure tools are simpler than the tools the paper used.
  The comparisons measure the gap, not the paper's method.
- Several models were built on proxy labels. A result that depends on proxy labels is a result about the labels.
