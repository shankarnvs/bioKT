# Models and modules

Written for: a student choosing a predictor for a project, and a reviewer checking what a paper can claim.

Each entry gives: what it computes, its inputs and outputs, how it was trained or validated, the evidence
available in this repository, and the limits. Numbers are copied from the result files and logs named in each
entry. Where a result file is not in the public repository, the entry says so.

**Read the status first.** The status line is the most important part of each entry.

| Status | Meaning |
|---|---|
| **Reference-tested** | Matches a reference implementation on fixed inputs (for example Biopython). |
| **Benchmarked** | Evaluated on a stated dataset with a stated baseline. Results are reported as they are. |
| **Heuristic** | A rule or scale from the literature. Not fitted to labelled data here. |
| **Experimental / not validated** | Built and run, but the evidence does not support using it for decisions. |

---

## 1. Sequence and protein properties

### ProtParam-style properties (`ProteinAnalysis`)
- **Computes:** molecular weight, isoelectric point, instability index, GRAVY (Kyte-Doolittle), aliphatic index, and amino-acid composition.
- **Status:** Reference-tested against Biopython 1.88 (`ProteinDescriptorParityTest`).
- **Evidence:** On the MTBV8 construct the values agree with the paper within rounding: MW 94.85 kDa (paper 94.84), pI 8.91 (8.91), GRAVY -0.32 (-0.32). Instability index 26.07 (paper 26.44). See [vaccine benchmark](vaccine-benchmark.md).
- **Limit:** The aliphatic index is computed in the benchmark driver, not in `ProteinAnalysis`.

### Protein descriptors (`ProteinDescriptors`)
- **Computes:** amino-acid composition (AAC), dipeptide composition (DPC), tripeptide composition (TPC), CTD, quasi-sequence-order, pseudo-amino-acid composition (PAAC), Geary and Moran autocorrelation.
- **Status:** Reference-tested (`ProteinDescriptorParityTest`).
- **Use:** Feature vectors for your own models. They are not a prediction on their own.

### Sequence tools (core package)
- **Computes:** alignment (Needleman-Wunsch, Smith-Waterman, semi-global, BLOSUM62, PAM250, MSA), a k-mer indexed BLAST-like search with E-values, six-frame translation, ORF finding, restriction enzyme sites, N50/L50, codon usage, Tajima's D, Fst, dN/dS, UPGMA and neighbour-joining trees.
- **Status:** Tested (unit tests, `CodonTable`, `Blast`, `Phylogenetics`).

### Membrane vs soluble classifier (`ProteinMLPredictor`, `membrane-model.tsv`)
- **Computes:** a membrane/soluble class and score for a standard protein sequence, from ProtParam descriptors, composition of hydrophobic, charged and aliphatic residues, and ten local candidate-region features. Uses L2 logistic regression with C = 0.1 on standardised features.
- **Training data:** reviewed human UniProt proteins. The development panel used 380 proteins, and 128 proteins were held out for evaluation. A vertebrate extension added 229 proteins. Labels are annotation proxies (transmembrane and subcellular-location annotations), not curated membrane topology.
- **Status:** Benchmarked. Procedure in [benchmarks/ml/README.md](../benchmarks/ml/README.md). The result tables are not in this repository.
- **Limit:** The original 60/19 split was exploratory. Do not cite the first version's numbers as an independent test.

### Secondary structure, 3 states (`SecondaryStructurePredictor`, `biokt/structure/ss-weights.txt`)
- **Computes:** per-residue helix, strand or coil from a small MLP on a window of residue features.
- **Training data:** AlphaFold v6 models of *M. tuberculosis* H37Rv (pLDDT ≥ 70 residues), with φ/ψ-based labels (`benchmarks/vaccine/scripts/train_ss.py`).
- **Evidence:** Q3 = 0.7145 on 784 held-out proteins (235,305 residues), against a majority-class baseline of 0.5042 (`ss_eval.tsv`). Recall: helix 0.82, strand 0.68, coil 0.40.
- **Status:** Benchmarked. Labels come from structures, not from DSSP or PSIPRED, so results are not directly comparable with PSIPRED.
- **Limit:** Coil recall is low. Do not use the 3-state output as a substitute for PSIPRED in a paper without saying so.

---

## 2. Immunology and vaccine design

### MHC class I binding (`MhcIPredictor`, `mhc/mhc1-pssm.tsv`)
- **Computes:** a 9-mer binding score for five HLA class I alleles (A\*01:01, A\*02:01, A\*03:01, A\*24:02, B\*07:02). Each allele has a log-odds position-specific scoring matrix.
- **Training data:** IEDB MHC ligand records, binder ≤ 500 nM and non-binder ≥ 5000 nM, split by PubMed ID (80/20).
- **Evidence (held-out AUC):** A\*01:01 0.58 (68 binders, 45 non-binders); A\*02:01 0.80 (202 / 40); A\*03:01 0.86 (57 / 8); A\*24:02 1.00 (10 / 6, too few to trust); B\*07:02 0.66 (34 / 6). Source: `mhc1_eval.tsv`.
- **Benchmark on the MTBV8 CTL set:** AUC 0.59 against 9-mers from the same proteins (near chance).
- **Status:** Benchmarked. Use the allele-specific AUC, not an average. The A\*24:02 value is not reliable.

### MHC class II binding (`MhcIIPredictor`, `mhc/mhc2-pssm.tsv`)
- **Computes:** 9-mer PSSM scores for HLA-DRB1 alleles.
- **Evidence:** Held-out AUC per allele in `mhc2_eval.tsv`. Alleles with no test binders or no test non-binders have no AUC (`nan` in the file), and many alleles have very few training pairs. Examples: DRB1\*01:01 0.74 (149 / 41), DRB1\*08:02 0.83 (59 / 25), DRB1\*09:01 0.84 (71 / 24). DRB1\*13:01 0.48 (14 / 27) is at chance.
- **Status:** Benchmarked. Class II binding in the paper was predicted with NetMHCIIpan, which BioKt does not reproduce.

### IFN-gamma induction (`IfnEpitopePredictor`, `immunology/ifng-weights.txt`)
- **Computes:** an IFNepitope-style logistic probability from amino-acid and dipeptide composition and length.
- **Status: Experimental, does not beat chance.** The class's own documentation says so. On a publication-held-out split the model reaches AUC about 0.47 (`ifng_eval.tsv`). Do not use its scores to rank peptides or to choose vaccine candidates.
- **What was tried:** The v2 dataset (9,872 peptides after cleaning from IEDB) gave AUC 0.528 for logistic regression, 0.545 for an RBF SVM, and 0.517 to 0.534 for neural models, all on the publication holdout. Learning curves stayed at 0.51 to 0.52. An external test on the IFNepitope set gave 0.495 raw and 0.521 length-matched. A class I (CD8) model with HLA features reached AUC 0.53 to 0.54, against 0.52 for peptide-only features. See `benchmarks/vaccine/results/ifng/RESULTS.md` (a generated results file, not in the public repository) and [SESSION_LOG.md](../SESSION_LOG.md) sections 8 and 10.
- **Paper comparison:** The IFNepitope hybrid (motif + SVM) reports accuracy 0.821 and MCC 0.62 with five-fold CV on its main set. Our reproduction reached 0.778 and MCC 0.495 at best, and the leak-free variant reached 0.765 and 0.461. The gap is not explained. Possible causes (MERCI approximation, feature set, kernel tuning) were not tested.

### Antigenicity (`AntigenicityPredictor`)
- **Computes:** a logistic proxy score for whether a protein is antigenic, from composition (20), log length and Kyte-Doolittle autocorrelation lags 1 to 5.
- **Labels:** Proxy. Positive if the protein contains a positive linear peptide in the IEDB MHC ligand export (1,581,617 unique peptides); negative otherwise. These are not curated antigen annotations, and VaxiJen's parameters are not available.
- **Evidence:** Single split test AUC 0.756, against 0.748 for length alone. Five-fold CV 0.742 ± 0.031. Random forest, SVM, gradient boosting and MLP did not beat logistic regression. Adding ESM-2 8M embeddings or dipeptides did not improve AUC (`antigenicity_v2_cv.tsv`).
- **Status:** Benchmarked. Recommended reading: the labels are the limit, not the model.
- **Limit:** Do not describe this as VaxiJen. The MTBV8 construct scores 0.948 here and 0.97 in VaxiJen, which agree on the call but use different scales.

### Allergenicity (`AllerTopV2`, `AllergenPredictor`)
- **Computes:** a k-NN allergen probability on ACC descriptors with E-descriptors and lag 5, a port of the AllerTOP v2 approach.
- **Evidence:** 10-fold CV on 4,750 sequences: accuracy 0.806, MCC 0.612. The AllerTOP paper reports accuracy 0.887 and MCC 0.775 on 4,854 sequences. The gap is not explained.
- **Status:** Benchmarked (cross-validation). The allergenicity training data is not in this repository and must be obtained separately (see [data guide](data-and-weights.md)).
- **Limit:** The per-epitope drivers (`allergen_construct_drivers.py`) score short peptides, which the model was not trained on.

### Signal peptide (`SignalPeptidePredictor`, `EsmSignalPredictor`)
- **Computes:** whether a sequence has an N-terminal signal peptide, and the cleavage site, using ESM-2 features and a classifier.
- **Evidence (grouped 5-fold CV, homology-aware folds):** n = 1,898 sequences; sensitivity 0.592, specificity 0.955, accuracy 0.797, MCC 0.602. Among correct positive calls the exact cleavage site was right for 79 of 489, and within two residues for 209 of 489.
- **Status:** Benchmarked. Homology-grouped folds are used so that close relatives do not appear in both training and test.
- **Limit:** Cleavage-site accuracy is low. Use the call, not the exact position, unless you verify it.

### Epitope location heuristic (`EpitopePrediction`, `EpitopeFilter`)
- **Computes:** sliding-window B-cell candidates from the Parker hydrophilicity scale, with length, score, membrane overlap, N-glycosylation sequon and overlap filters.
- **Status:** Heuristic. In the MTBV8 benchmark it covered 4 of 10 paper B-cell epitopes, against a 54% chance background.
- **Use:** Exploratory only. Use a dedicated B-cell predictor and cite it.

### Solubility (`ExpressionSolubility`)
- **Computes:** a soluble or insoluble call for recombinant expression in *E. coli* at 37 °C, from a composition discriminant.
- **Status:** Benchmarked on one case only. On MTBV8 it called the construct insoluble (margin +1.76). The paper reports soluble (proteinSol 0.54). The two models answer the same question and disagree.

### Codon optimisation and cloning (`CodonOptimizer`, `CloningPlanner`)
- **Computes:** codon optimisation for a host with hard restriction-site constraints (NcoI and XhoI were absent from the CDS in the MTBV8 test), and cloning planning.
- **Status:** Tested for the constraints. The *E. coli* codon table is built from a 14-CDS sample (5,122 codons) and the code reports that the frequencies are unreliable. Do not use the CAI from this table as evidence.
- **Limit:** Homopolymer runs longer than four bases are reported but not removed.

---

## 3. Structure and dynamics

### PDB parsing and backbone geometry (`PdbStructure`, `BackboneGeometry`, `BackboneValidation`)
- **Computes:** chains, residues, backbone atoms, Cα atoms, pLDDT from the B-factor column, φ, ψ, ω, bond lengths and deviations.
- **Status:** Tested (`PdbStructureTest`, `BackboneGeometryTest`, `CrambinGeometryTest`).

### Elastic network normal modes (`ElasticNetwork`, `Trajectory`)
- **Computes:** Cα normal modes and relative mean-square fluctuations; per-site RMSF after aligning frames.
- **Status:** Checked against an independent Python implementation (`check_enm_spectra.py`).

### Sequence-to-structure network (`Seq2StructNetwork`, `Esm2Encoder`)
- **Computes:** per-residue secondary-structure probabilities and contact number from sequence, using ESM-2 (6 layers, 8M parameters) embeddings and a CNN-BiLSTM head. Weights are in `structure/weights/` and are **not in the public repository**.
- **Evidence:** On 365 held-out proteins, Q3 = 0.553 against 0.544 for a residue-identity baseline, and contact-number correlation 0.41. On the 9 MTBV8 proteins: Q3 0.704 against 0.638. Source: `seq2struct_eval.tsv`.
- **Status:** Benchmarked. The gain over the baseline is small. Treat the output as a rough coarse model, not a fold.

### 3D models of the MTBV8 construct (`biokt.structure.ca3d`, `benchmarks/vaccine/structure3d/`)
- **Computes:** a restraint-based Cα trace of the 933-residue construct, and an ESMFold model (Python, PyTorch) rendered by pLDDT.
- **Status:** Not validated against a reference structure. The ESMFold model has mean pLDDT 30.0 overall and 62.0 for the HBHA adjuvant (residues 1-199). Two Cα atoms are 1.44 Å apart (residues 281 and 653), which real backbones do not allow.
- **Limit:** Do not use the construct model for docking or molecular dynamics without restraining or excluding those residues first. See [REBUILD.md](../benchmarks/vaccine/structure3d/REBUILD.md).

### Docking (`RigidDocking`, `PoseEvaluation`)
- **Computes:** a rigid-body search of ligand poses around given centres, with a geometric contact score, and RMSD between poses.
- **Status: Not validated.** The positive control used MD-2 (from the 3FXI crystal complex) as the ligand against TLR4. With the same search, the best pose was within 15 Å of the true site in 1 of 3 seeds, and no pose was within 5 Å RMSD among 13 poses. A second run (`docking_search_control_run.log`) found no clash-free pose for seed 1 and best-pose centroid errors of about 57 to 61 Å for the other seeds. Logs are in `benchmarks/vaccine/structure3d/`.
- **Use:** Not for ranking or for any claim about binding in a paper.

---

## 4. Promoters and genomics

### Yeast promoter strength (`PromoterStrength`, `biokt/promoter/`, `promoter/`)
- **Computes:** a predicted expression level for a yeast promoter sequence, in the "defined" or "complex" medium. Ridge regression with an intercept on k-mer frequencies (k = 1 to 4, 340 features), penalty chosen by 5-fold CV on the training split. Weights in `weights-defined.tsv` and `weights-complex.tsv`, generated by `promoter/build_model.py`.
- **Scope:** Trained on 110-nt sequences in *S. cerevisiae*. Lengths other than 110 are extrapolations and are flagged by `isWithinTrainingLength`. It says nothing about *E. coli* or vector ORFs. Output units are those of the source data.
- **Training data:** Vaishnav et al. 2022 (Zenodo 4436477), 3,985 sequences (3,188 train, 797 test).
- **Evidence:** In-distribution test Pearson 0.895 and Spearman 0.897 for the defined medium (n = 796), against a mean-prediction baseline of RMSE 3.06. Out-of-distribution on 5,327 random sequences (defined medium): Pearson 0.551, RMSE 3.03, with a bias of +1.02 that is partly removed after bias correction (RMSE 2.85). Complex medium: Pearson 0.521 out-of-distribution (n = 3,331). Sources: `promoter/results/summary.json`, `benchmark_random.json`.
- **Status:** Benchmarked. In-distribution numbers are much higher than out-of-distribution numbers. Cite the out-of-distribution result when you claim generalisation.

### Rice genomics (`biokt.rice`)
- **Computes:** VCF parsing, GFF3 annotation with coding-SNP effects, SSR and cis-element scans, transposable-element classes, R-gene patterns, expression normalisation (TPM, FPKM, DESeq2-style), differential expression, haplotype blocks, selection sweeps.
- **Status:** Regression-tested (`RiceGenomicsRegressionTest`, `CodingSnpAnnotationTest`). The rice-annotation benchmark reports 13 of 13 matched, and the diploid C/T check 6 of 6, on the current code. At the earlier commit `9e1124a` the first benchmark had 5 matches and 2 mismatches; those are described in [benchmarks/rice-annotation/README.md](../benchmarks/rice-annotation/README.md).
- **Data:** Rice reference and variant data are not in this repository.

---

## 5. Other modules

The classes below are in the source files named. Their status is the one stated in the README or the class's
own documentation. Check the tests and [API reference](../BioKt_v2_API_Docs.html) before relying on a method.

| Module | Source | What it is | Status |
|---|---|---|---|
| Molecules and descriptors | `Molecule.kt`, `MolDescriptors.kt` | SMILES parser, molecular graph, MW, Crippen LogP, TPSA, Lipinski, Veber, Ghose, Egan, Muegge rules | Descriptor tests in the suite |
| Molecular fingerprints | `MolDescriptors.kt` (see API reference) | Morgan (ECFP), MACCS, topological fingerprints; Tanimoto, Dice, cosine | As stated in the README; check the API reference |
| DNA interactions | `SequenceInteraction.kt` (`DNAInteraction`) | SantaLucia 1998 nearest-neighbour hybridisation thermodynamics, primer design | `DnaInteractionTest` |
| RNA interactions | `SequenceInteraction.kt` (`RNAInteraction`) | Nussinov folding, dot-bracket notation, miRNA seed matching | As stated in the README |
| Drug-protein scoring | `MoleculeInteraction.kt` (`DrugProteinBinding`) | Empirical binding score, calibrated against measured affinities. It is not a docking method. | `DrugProteinCalibrationTest` |
| Custom ML models | `MLPredictor.kt` (`CustomModelLoader`, `FeatureExtractor`, `MLPrediction`) | Load scikit-learn, R or Weka models exported as JSON; Naive Bayes, kNN, decision tree, random forest, logistic regression | Iris parity in `benchmarks/ml` |
| LLM clients | `GPTClient.kt` | HTTP client for OpenAI, Anthropic, Gemini and Ollama | Needs your own key. LLM output is not validated by this library. |
| Reports and viewers | `ReportGenerator.kt`, `Viewer3D.kt` | HTML reports with the viewer resources | `ReportGeneratorTest` |
| Phylogenetics, BLAST, alignment | `Phylogenetics.kt`, `Blast.kt`, `Alignment.kt` | See section 1 | Tests in the suite |

---

## 6. Choosing a predictor for a project

1. Check the status above. If it says experimental or not validated, do not use it as a result.
2. Check whether its evidence was measured on data like yours (species, peptide length, assay type).
3. Always report the baseline next to the predictor. For a classifier, that is at least the majority class and
   a length or composition baseline. See the [research guide](research-guide.md).
4. Cite the source paper for the method, and cite this repository and its commit for the implementation.
