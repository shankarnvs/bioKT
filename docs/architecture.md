# Architecture

Written for: a student who needs to find the code for a task, or add a new module.

## 1. Overview

BioKt has three layers:

1. **The Kotlin library** (`biokt/`). Sequences, I/O, alignment, descriptors, interactions, and the predictors
   that run without a machine-learning framework. One Gradle module, package root `biokt`. Zero runtime
   dependencies beyond the Kotlin standard library.
2. **Training and evaluation scripts** (Python, plus some Java). They fit the models, write the parameter
   files that the Kotlin library loads, and produce the benchmark tables. They use scikit-learn, PyTorch,
   Biopython and others. None of this is needed to *use* the library.
3. **Benchmarks and case studies** (`benchmarks/`, `promoter/`, `results/`). Each has a README that says
   what it measures. The vaccine benchmark is the largest. See [vaccine benchmark](vaccine-benchmark.md).

The guiding rule is parity: every Kotlin predictor that was ported from a Python model has a test that checks
its outputs against the Python reference on fixed inputs. A new predictor should follow the same pattern.

## 2. Repository layout

```
.
├── README.md                    Overview and quick start
├── SESSION_LOG.md               Development log of the MTBV8 benchmark (with negative results)
├── BioKt_v2_*.docx / .html/.zip Tutorials and API reference
├── LICENSE                      MIT
├── CONTRIBUTING.md              How to contribute
├── requirements.txt             Python packages for the scripts
├── docs/                        This documentation
├── .github/workflows/           Continuous integration (build, tests, rice benchmark)
├── benchmarks/
│   ├── ml/                      Machine-learning parity and membrane-panel benchmark (Java + Python)
│   ├── performance/             JMH and paired-timing benchmarks (JVM)
│   ├── rice-annotation/         Rice variant annotation correctness benchmark
│   └── vaccine/                 MTBV8 vaccine benchmark, IFN-gamma/MHC/antigenicity/allergenicity/
│                                signal-peptide/structure scripts and 3D modelling
├── promoter/                    Yeast promoter-strength model build and audit (Python)
└── biokt/                       The Kotlin library (Gradle project)
    ├── build.gradle.kts         Build, JVM target, resources packaged into the JAR
    ├── settings.gradle.kts
    ├── gradlew, gradlew.bat, gradle/wrapper/
    ├── *.kt                     Core package biokt
    ├── rice/ allergenicity/ antigenicity/ cloning/ docking/ dynamics/ epitope/
    │   immunology/ mhc/ modeling/ promoter/ screening/ signalpeptide/ solubility/
    │   structure/ (incl. structure/ca3d/)
    ├── src/test/kotlin/         JUnit tests
    ├── src/test/resources/      Small parity fixtures for the tests
    ├── src/jmh/                 JMH benchmark sources
    └── *.tsv, *.txt, *_viewer.html   Runtime resources (see section 5)
```

## 3. Packages

The status column comes from each module's own source comments and from the benchmark evidence. "Parity" means
a test compares its output with a reference implementation on fixed inputs. "Heuristic" means a published-style
rule set, not a fitted or validated model.

| Package | Main classes | What it does | Status |
|---|---|---|---|
| `biokt` (core) | `DNASequence`, `RNASequence`, `ProteinSequence`, `Sequence`, `SeqIO`, `Alignment`, `Blast`, `CodonTable`, `Phylogenetics` | Sequences, FASTA/FASTQ/GenBank/Stockholm I/O, Needleman-Wunsch, Smith-Waterman, BLOSUM62/PAM250, k-mer BLAST-like search, UPGMA and neighbour-joining | Tested |
| `biokt` (ProtParam) | `ProteinAnalysis`, `ProteinAnalysisData` | Molecular weight, pI, instability index, GRAVY, aliphatic index | Parity with Biopython 1.88 |
| `biokt` (descriptors) | `ProteinDescriptors`, `MolDescriptors`, `Molecule` | Protein descriptor families (AAC, DPC, CTD, PAAC, autocorrelation); molecular descriptors (MW, Crippen LogP, TPSA, Lipinski) from a SMILES parser | Tested; descriptor parity tests |
| `biokt` (interactions) | `MoleculeInteraction`, `SequenceInteraction`, `Analysis`, `Viewer3D` | Drug-protein and DNA interaction scores, virtual screening helpers, HTML report generation | Experimental scores; see [models](models.md) |
| `biokt` (membrane) | `MLPredictor` (`ProteinMLPredictor`), `MembraneInputs`, `LocalMembraneFeaturesTest` | Membrane/soluble classifier using `membrane-model.tsv` | Benchmarked; see [models](models.md) |
| `biokt` (LLM) | `GPTClient` | HTTP client for OpenAI, Anthropic, Gemini and Ollama APIs | Needs your own API key; not benchmarked |
| `biokt.rice` | `RiceVariants`, `GenomeAnnotation`, `RiceExpression`, `HaplotypeAnalysis`, `RiceGenomics` | VCF parsing, GFF3 annotation, SSR and cis-element scans, TPM/FPKM/DESeq2-style normalisation, haplotype blocks, selection sweeps | Regression and rice-annotation benchmarks |
| `biokt.structure` | `PdbStructure`, `BackboneGeometry`, `BackboneValidation`, `ModelAnalysis`, `SecondaryStructurePredictor`, `Esm2Encoder`, `Seq2StructNetwork`, `TensorArchive` | PDB parsing, φ/ψ/ω, bond validation, normal-mode summaries, a 3-state secondary-structure MLP, and an ESM-2 based sequence-to-structure network | Tested; predictors are benchmarked (section 4 of [models](models.md)) |
| `biokt.structure.ca3d` | `CaTraceBuilder`, `EsmfoldValidation`, `StructureRender`, `Structure3dMain` | C-alpha trace construction, ESMFold model validation, PNG rendering | Used by the MTBV8 3D models |
| `biokt.modeling` | `BackboneModeling`, `TemplateModeling`, `TemplateModelingCli` | Place an atom from internal coordinates; template-based modelling search | Tested; limited scope |
| `biokt.dynamics` | `ElasticNetwork`, `SymmetricEigen`, `Trajectory` | Cα elastic-network normal modes; RMSF over trajectory frames | Checked against an independent Python implementation |
| `biokt.docking` | `RigidDocking`, `PoseEvaluation` | Rigid-body search with a geometric contact score; RMSD | **Not validated.** The MD-2 positive control recovers the site in only 1 of 3 seeds. See [models](models.md#docking). |
| `biokt.epitope` | `EpitopePrediction`, `EpitopeFilter` | Parker hydrophilicity window scoring and filters | Heuristic; weak on the benchmark |
| `biokt.mhc` | `MhcIPredictor`, `MhcIIPredictor` | 9-mer PSSM scorers for HLA class I (5 alleles) and class II (HLA-DRB1) | Trained; held-out AUC varies by allele |
| `biokt.immunology` | `IfnEpitopePredictor`, `CellHomeostasis` | IFN-gamma logistic model; educational single-population model | IFN-gamma model **does not beat chance** on a publication holdout |
| `biokt.antigenicity` | `AntigenicityPredictor` | Logistic proxy model on composition, length and hydropathy autocorrelation | Proxy labels; not VaxiJen |
| `biokt.allergenicity` | `AllerTopV2`, `AllergenPredictor`, `AllergenicityMain` | k-NN allergen scorer on ACC descriptors (AllerTOP v2 style), cross-validation | Cross-validated; needs training data (see [data guide](data-and-weights.md)) |
| `biokt.signalpeptide` | `SignalPeptidePredictor`, `EsmSignalPredictor`, `SignalPeptideMain` | Signal-peptide detection and cleavage site from ESM-2 features | Benchmarked |
| `biokt.solubility` | `ExpressionSolubility` | E. coli soluble/insoluble discriminant at 37 °C | Composition model; disagreed with the paper on MTBV8 |
| `biokt.cloning` | `CodonOptimizer`, `CodonUsage`, `CloningPlanner`, `EnzymeGeometry` | Codon optimisation with hard restriction-site constraints; restriction-site planning | Tested; codon tables are host-dependent (see warnings) |
| `biokt.promoter` | `PromoterStrength` | Yeast promoter-strength ridge model (defined and complex media) | Benchmarked in-distribution and out-of-distribution |
| `biokt.screening` | `ProteinScreen` | Membrane/soluble class and composition fractions | Composition-based; see [models](models.md) |

## 4. Data flow: a typical sequence analysis

```
FASTA file ──SeqIO──▶ ProteinSequence ──ProteinAnalysis──▶ MW, pI, GRAVY, instability
                             │
                             ├──ProteinDescriptors──▶ feature vector
                             │
                             ├──ProteinMLPredictor (membrane-model.tsv)──▶ membrane score
                             │
                             └──MhcIPredictor / AntigenicityPredictor / ...──▶ per-predictor score
                                                                      │
                                              ReportGenerator ◀───────┘──▶ HTML report
```

Every predictor returns a number and a documented scale. Read the KDoc on the class before you interpret the number.

## 5. Resources loaded at runtime

These files are packaged into the JAR by `build.gradle.kts` and loaded with `getResourceAsStream`. If a file
is missing, the predictor that loads it fails.

| Resource (classpath path) | Source in repository | Loaded by |
|---|---|---|
| `/membrane-model.tsv` | `biokt/membrane-model.tsv` | `ProteinMLPredictor` |
| `/mhc/mhc1-pssm.tsv`, `/mhc/mhc2-pssm.tsv` | `biokt/mhc/` | `MhcIPredictor`, `MhcIIPredictor` |
| `/antigenicity/antigenicity-model.tsv`, `/antigenicity/aa-kyte-doolittle.tsv` | `biokt/antigenicity/` | `AntigenicityPredictor` |
| `/immunology/ifng-weights.txt` | `biokt/immunology/` | `IfnEpitopePredictor` |
| `/promoter/weights-defined.tsv`, `/promoter/weights-complex.tsv` | `biokt/promoter/` | `PromoterStrength` |
| `/structure/ss-weights.txt` | `biokt/structure/` | `SecondaryStructurePredictor` |
| `/structure/weights/esm2_t6_8m.bin`, `/structure/weights/seq2struct_esm_cnn_bilstm.bin` | `biokt/structure/weights/` (**not in this repository**) | `Esm2Encoder`, `Seq2StructNetwork` |
| `/*_viewer.html` | `biokt/*_viewer.html` | `ReportGenerator`, `Viewer3D` |
| `/BIOPYTHON-LICENSE` | `biokt/BIOPYTHON-LICENSE` | Attribution for the Biopython-derived tables |

The two `structure/weights/*.bin` files are the large ESM-2 and sequence-to-structure weights. They are not in
this repository because of their size. The export and training scripts can rebuild them; see
[data guide](data-and-weights.md#model-weights-not-in-the-repository).

## 6. Build and test

- JVM target 17 (`jvmToolchain(17)`), Kotlin 1.9.22, Gradle wrapper 9.7.1.
- `main` source set: the production packages listed in `build.gradle.kts`. `BioKtTest.kt` is excluded from main.
- `test` source set: `BioKtTest.kt` and `src/test/kotlin/**`.
- `jmh` source set: `src/jmh/java/**` for JMH benchmarks, run with `gradlew jmh`.
- Extra verification tasks: `molecularBindingCheck`, `interactionChecks` (see `build.gradle.kts`).
- Continuous integration: `.github/workflows/biokt-ci.yml` builds, runs both test suites and the rice benchmark.

## 7. Conventions for new code

- Put a new predictor in its own package, with a short KDoc that states the input, the output scale, the
  training data, and the status (heuristic, trained, validated).
- If the predictor was trained in Python, export the parameters to a text file in the package folder, add the
  file to the resource list in `build.gradle.kts`, and write a parity test that compares against the Python
  output on a fixed fixture.
- Keep fixtures small (under about 50 KB) so the tests stay in the repository.
- Do not commit datasets, model weights over 1 MB, or generated results. Put download and rebuild steps in the
  benchmark's README instead.
- Report negative results. A model that does not beat its baseline stays in the repository with a warning in
  its KDoc, as `IfnEpitopePredictor` does.
