# BioKt v2.0

**A comprehensive bioinformatics library for Kotlin/JVM**

[![Kotlin](https://img.shields.io/badge/Kotlin-1.3%2B-blue?logo=kotlin)](https://kotlinlang.org)
[![JVM](https://img.shields.io/badge/JVM-8%2B-orange?logo=java)](https://openjdk.org)
[![Tests](https://img.shields.io/badge/Tests-39%2F39%20passing-brightgreen)](#testing)
[![License](https://img.shields.io/badge/License-MIT-lightgrey)](#-license--disclaimer)
[![AI-assisted development](https://img.shields.io/badge/AI%20assistance-Claude%20and%20Codex-blueviolet)](#-ai-collaboration)

> BioKt began with the goal of running sequence analysis, including homology searches, inside Kotlin Android applications. The developer defined the use case and directed development. Claude generated the initial architecture, code, and documentation. Later revisions used OpenAI Codex for corrections, tests, benchmarks, and membrane classifier development. See [AI Collaboration](#-ai-collaboration).

---

BioKt mirrors and extends [BioPython](https://biopython.org/) and [pyBioMed](https://github.com/gadsbyfly/PyBioMed) on the JVM — providing everything from classic sequence analysis to drug discovery descriptors, molecular fingerprints, and molecule-sequence interaction scoring, all in idiomatic Kotlin with zero external dependencies.

```kotlin
// Five lines to go from gene to drug candidate
val gene   = DNASequence("ATGGCCATTGTAATGGGCCGCTGA")
val prot   = gene.translate()                            // MAIVMGR
val drug   = Molecule("CC(=O)Oc1ccccc1C(=O)O", name="Aspirin")
val desc   = MolDescriptors.calculate(drug)             // MW, LogP, ADMET…
val score  = DrugProteinBinding.score(drug, prot)       // heuristic ranking result
```

---

## Table of Contents

- [Features](#-features)
- [Quick Start](#-quick-start)
- [Module Overview](#-module-overview)
- [Usage Examples](#-usage-examples)
- [Project Structure](#-project-structure)
- [Building from Source](#-building-from-source)
- [Android Integration](#-android-integration)
- [Testing](#-testing)
- [Documentation](#-documentation)
- [AI Collaboration](#-ai-collaboration)
- [Comparison with BioPython](#-comparison-with-biopython)
- [License & Disclaimer](#-license--disclaimer)

---

## ✨ Features

| Area | Capabilities |
|---|---|
| **Sequences** | DNA / RNA / Protein, IUPAC codes, ORF detection, six-frame translation, GC skew |
| **I/O** | FASTA, FASTQ, GenBank, Stockholm — parse & write |
| **Alignment** | Needleman-Wunsch, Smith-Waterman, semi-global, BLOSUM62, PAM250, MSA |
| **BLAST** | In-memory k-mer indexed BLASTn & BLASTp with E-value scoring |
| **Phylogenetics** | UPGMA, Neighbour-Joining, Newick I/O |
| **Analysis** | 25+ restriction enzymes, N50/L50, codon usage, Tajima's D, Fst, dN/dS |
| **Molecules** | Full SMILES parser → atom-bond graph, ring detection, implicit H |
| **Descriptors** | MW, LogP (Crippen), TPSA (Ertl), Lipinski Ro5, Veber, Ghose, Egan, Muegge |
| **ADMET** | 18-property ADMET profile (absorption, BBB, CYP, hERG, Ames, toxicity class) |
| **Fingerprints** | Morgan/ECFP, MACCS 166-bit, topological; Tanimoto, Dice, Cosine similarity |
| **Virtual Screening** | Library screening with Lipinski filter, MaxMin diversity picking |
| **Protein Descriptors** | AAC, DPC, TPC, CTD, QSO, PAAC, Geary/Moran autocorrelation, GRAVY, pI, extinction coefficient |
| **PPI** | Protein-protein interaction scoring, interface residue prediction, coiled-coil, TM helix |
| **DNA Interactions** | SantaLucia 1998 hybridisation thermodynamics, primer design, FRET |
| **RNA Interactions** | Nussinov folding, dot-bracket, miRNA seed-match prediction, kissing loops |
| **Drug-DNA** | Intercalation scoring, minor groove binding, covalent risk profiling |
| **Drug-Protein** | Empirical binding score, pharmacophore generation & matching, linear QSAR |
| **CRISPR** | SpCas9 guide efficiency, R-loop propensity, transcription bubble stability |
| **ML Prediction** | Built-in rule-based classifiers with literature-derived parameters for sequence, protein, and molecule properties |
| **Custom Models** | Load any scikit-learn / R / Weka model from JSON weight files — Naive Bayes, kNN, Decision Tree, Random Forest, Logistic Regression |
| **LLM Integration** | OpenAI GPT-4o, Anthropic Claude, Google Gemini, Ollama (local) — biological interpretation of sequences, proteins, and drug molecules |
| **Rice Genomics** | `biokt.rice` subpackage — VCF parsing, GFF3 annotation, SSR detection, cis-element scanning, TE classification, R-gene patterns, expression normalisation (TPM/FPKM/DESeq2), DE analysis, haplotype blocks, selection sweeps |
| **Metal-Ligand** | Metal detection, coordination scoring, metal-binding residue prediction |


---

## 🚀 Quick Start

### Option 1 — Build and run the demo

```bash
cd biokt
sh ./gradlew installDist
sh ./build/install/biokt/bin/biokt        # Windows: build\install\biokt\bin\biokt.bat
```

This runs the demo sections and the 39 standalone checks. See [docs/getting-started.md](docs/getting-started.md).

### Option 2 — Use as a dependency (Gradle Kotlin DSL)

```kotlin
// build.gradle.kts
dependencies {
    implementation(files("libs/biokt-2.0.0.jar"))
}
```

### Option 3 — Use the source directly (recommended for Android)

Copy the production Kotlin files from `biokt/` and its production package directories (see [Module Overview](#-module-overview)) into your source set. Include `membrane-model.tsv` at the classpath root for membrane screening. Include the three `*_viewer.html` files as classpath resources if you use report generation.

---

## 📦 Module Overview

BioKt builds as one Gradle JVM module. The core APIs use the `biokt` package. The directories below organize the domain-specific Kotlin packages.

| Package | Entry points and capabilities |
| --- | --- |
| [biokt](biokt/) | DNA, RNA and protein sequences, sequence I/O, alignment, homology search, phylogenetics, molecular descriptors, interaction scores and reports. `ProteinAnalysis` computes sequence properties; `ProteinMLPredictor` exposes the trained membrane classifier. |
| [biokt.rice](biokt/rice/) | Rice variant and genome annotation, expression analysis, haplotypes and population statistics. |
| [biokt.structure](biokt/structure/) | `BackboneGeometry` calculates φ, ψ and ω. `BackboneValidation` reports missing backbone atoms, bond lengths and deviations from generic peptide references. |
| [biokt.screening](biokt/screening/) | `ProteinScreen` returns a membrane/soluble classification, candidate membrane spans and composition-based helix, turn and sheet fractions. |
| [biokt.docking](biokt/docking/) | `RigidDocking` searches rigid ligand poses around supplied centers using a geometric contact score. `PoseEvaluation` measures RMSD for corresponding atoms in a common coordinate frame. |
| [biokt.epitope](biokt/epitope/) | `EpitopePredictor` reports sliding-window B-cell epitope candidates from the Parker hydrophilicity scale (heuristic, not validated). `EpitopeFilter` applies length, score, membrane-overlap, sequon and overlap rules. |
| [biokt.modeling](biokt/modeling/) | `BackboneModeling` places an atom from internal coordinates and idealizes bond lengths along an existing, continuous backbone. |
| [biokt.dynamics](biokt/dynamics/) | `ElasticNetwork` calculates Cα normal modes and relative mean-square fluctuations. `Trajectory` calculates per-site RMSF after aligning successive frames. |
| [biokt.immunology](biokt/immunology/) | `CellHomeostasis` models one resting immune-cell population with constant supply and loss rates for educational use. |
| [biokt.solubility](biokt/solubility/) | `ExpressionSolubility` predicts soluble or insoluble recombinant expression in *E. coli* at 37 °C using a composition-based discriminant. |

Each module's status, inputs, outputs and evidence are in [docs/models.md](docs/models.md). Some modules are experimental. Those entries say so, and the reasons are given. The [MTBV8 vaccine benchmark](docs/vaccine-benchmark.md) is a worked example that also reports where the methods failed.

---

## 💡 Usage Examples

### DNA sequences

```kotlin
val dna = DNASequence("ATGGCCATTGTAATGGGCCGCTGA", id = "gene1")

println(dna.gcContent())           // 52.08
println(dna.reverseComplement())   // TCAGCGGCCCATTACAATGGCCAT
println(dna.translate())           // MAIVMGR
println(dna.meltingTemperature())  // 70.8 °C

val orfs = dna.findOrfs(minLength = 9)
orfs.forEach { println(it) }
```

### Pairwise alignment with BLOSUM62

```kotlin
val aligner = PairwiseAligner(
    mode               = PairwiseAligner.Mode.GLOBAL,
    substitutionMatrix = ScoringMatrices.BLOSUM62,
    gapOpen            = -11.0,
    gapExtend          = -1.0
)
val aln = aligner.align("MAEGEITTFT", "MAEGEITTFA")
println(aln.identity)      // 0.9
println(aln.prettyPrint())
```

### Molecular descriptors & ADMET

```kotlin
val mol = Molecule("CC(C)Cc1ccc(cc1)C(C)C(=O)O", name = "Ibuprofen")
val d   = MolDescriptors.calculate(mol)

println(d.molecularWeight)                  // 206.28
println(d.logP)                             // 3.51
println(d.lipinskiPasses)                   // true
println(d.admet.oralBioavailability)        // "High"
println(d.admet.bbbPenetration)             // true
println(d.admet.hergInhibition)             // false
```

### Virtual screening

```kotlin
val library = listOf(aspirin, ibuprofen, caffeine, paracetamol /*, … */)
val hits = VirtualScreening.screenLibrary(
    query             = aspirin,
    library           = library,
    fingerprintType   = "morgan",
    tanimotoThreshold = 0.3,
    applyLipinski     = true,
    topN              = 10
)
hits.forEach { println("#${it.rank} ${it.molecule.name}  Tc=${it.tanimoto}") }
```

### Protein descriptors (ML-ready)

```kotlin
val prot     = ProteinSequence("MKALVLLYLLFSSAYSRGVFRRDTHKPPVYK")
val allDesc  = ProteinDescriptors.calculateAll(prot)
val features = allDesc.toFlatMap()   // 500+ numerical features

println("GRAVY: ${ProteinDescriptors.gravyIndex(prot)}")
println("pI:    ${prot.isoelectricPoint()}")
```

### DNA hybridisation thermodynamics (SantaLucia 1998)

```kotlin
val hyb = DNAInteraction.hybridize(
    seq1     = DNASequence("ATCGATCGATCGATCG"),
    seq2     = DNASequence("CGATCGATCGATCGAT"),
    saltConc = 0.05   // 50 mM NaCl
)
println("Tm:   ${hyb.tm} °C")       // 49.5 °C
println("ΔG37: ${hyb.deltaG37}")    // –14.16 kcal/mol
```

### RNA secondary structure & miRNA targeting

```kotlin
val fold = RNAInteraction.fold(RNASequence("GGGGCCCCCAUGGUGCAAAUAG"))
println(fold.dotBracket)     // ((((..))))((((..))))..
println(fold.numBasePairs)   // 8

val targets = RNAInteraction.predictMiRNATargets(miRNA, mRNA)
targets.forEach { println("pos=${it.seedMatchPosition}  type=${it.siteType}") }
```

### Drug–protein binding

```kotlin
val result = DrugProteinBinding.score(drug, proteinSeq)
println(result.bindingScore)    // lower suggests stronger binding
println(result.estimatedKd)     // 141.9 µM
println(result.isLikelyBinder)  // true

result.interactions.forEach { i ->
    println("[${i.type}] score contribution ${i.strength} — ${i.description}")
}
```

For a Kd estimate in micromolar, fit a calibration with measured affinities
from a comparable assay on the same protein sequence. Supply separate
measurements to evaluate the fitted model.

```kotlin
val calibration = DrugProteinBinding.fitAffinityCalibration(proteinSeq, measuredAffinities)
val prediction = DrugProteinBinding.score(drug, proteinSeq, calibration)
println(prediction.kdMicromolar)
println(prediction.isExtrapolation)
```

Construct each calibration input as a `DrugProteinBinding.MeasuredAffinity` with
the molecule and measured Kd in micromolar. Two distinct scores are sufficient
to fit the curve, while a larger panel is needed to evaluate it. The original
two-argument method exposes its historical `estimatedKd` as an uncalibrated proxy.

### Rice genomics (biokt.rice subpackage)

```kotlin
import biokt.*
import biokt.rice.*

// Parse a VCF file — SNPs only, MAF ≥ 5%, chr01
val vcf = VcfParser.parse("3krg.vcf", snpsOnly=true, minMaf=0.05, regionChrom="chr01")
println(vcf.summarise().print())

// Parse a GFF3 annotation
val db = AnnotationParser.parseGff3("IRGSP-1.0.gff3")
val hd1 = db.getByRapId("Os06g0275000")       // Heading date 1
println(hd1?.summary())

// Resolve coding SNPs with the matching genomic reference FASTA
val reference = SeqIO.parse("IRGSP-1.0.fa", "fasta")
    .associate { it.id to it.sequence.sequence }
val annotations = AnnotationOverlap.annotateVariants(vcf, db, reference)
for (effect in annotations.flatMap { it.codingSnpEffects }) {
    println("${effect.consequence}: ${effect.referenceAminoAcid}" +
        "${effect.aminoAcidPosition ?: "?"}${effect.alternateAminoAcid}")
}

// SSR detection in a promoter
val ssrs = myPromoterSeq.detectSSRs()
println("${ssrs.size} SSRs found")

// Scan for cis-elements (W-box, ABRE, DRE/CRT, etc.)
val elements = myPromoterSeq.scanRicePromoter()
println("W-box count: ${elements["W-box"]}")

// Check if protein is an R-gene (NBS-LRR, RLK, etc.)
val (isR, evidence) = myProtein.isRGene()
println("Is R-gene: $isR")

// Differential expression — drought vs control
val de = DifferentialExpression.analyse(log2matrix, droughtSamples, ctrlSamples)
val degs = de.filter { it.isSignificant }
val enrichment = RiceStressGeneSets.enrichment(degs.map { it.geneId })

// Haplotype blocks and diversity
val blocks  = HaplotypeBlocks.defineBlocks(vcf, "chr06")
val windows = WindowedDiversity.compute(vcf, "chr06", windowSize=100_000)
val sweeps  = WindowedDiversity.selectionWindows(windows)

// Selection sweeps between Indica and Japonica
val scores = SelectionSweepDetector.detect(indica, japonica, "chr04")
SelectionSweepDetector.topSweeps(scores, 10).forEach { println(it) }

// Flowering gene catalogue
FloweringGenes.getBySymbol("Hd1")?.let { println("${it.symbol}: ${it.function}") }
println(RiceChromosomes.position("chr06", 2_886_607))  // short arm (p)
```

Reference FASTA IDs must match the VCF and GFF3 contig names. Coding SNP
effects are reported per alternate allele for the primary transcript using
the standard nuclear genetic code. BioKt uses CDS phase and strand to
reconstruct the codon. With insufficient reference or phase information, the
coding SNP retains the generic label. Amino acid positions are 1-based and
are omitted when the first CDS phase indicates a partial initial codon.

### ML prediction with built-in classifiers

```kotlin
// DNA — coding, promoter, splice site
val mlDNA = SequenceMLPredictor.fullAnalysis(dna)
mlDNA.forEach { (task, pred) ->
    println("$task: ${pred.label}  confidence=${pred.confidence}")
}
// coding:      coding      (83.2%)
// promoter:    non-promoter (91.4%)
// splice_site: non-splice  (76.8%)

// Protein — enzyme vs non-enzyme, membrane vs soluble
val mlProt = ProteinMLPredictor.fullAnalysis(prot)

// Drug — activity, toxicity class, hERG risk
val mlDrug = DrugMLPredictor.fullAnalysis(mol)
mlDrug.forEach { (task, pred) ->
    println("$task: ${pred.label}  (${pred.confidence})")
}
// activity:  active        (72%)
// toxicity:  class_I_low   (81%)
// herg_risk: non-inhibitor (84%)
```

### LLM biological interpretation

```kotlin
// OpenAI GPT-4o
val gpt = GPTClient.openai(apiKey = System.getenv("OPENAI_API_KEY"))

// Anthropic Claude — no API key needed for Ollama
val local = GPTClient.ollama(model = "llama3")

// Interpret DNA with ML context
val resp = gpt.interpretDNA(dna, SequenceMLPredictor.fullAnalysis(dna))
println(resp.text)

// Interpret drug with full ADMET + ML predictions
val drugResp = gpt.interpretDrug(aspirin, DrugMLPredictor.fullAnalysis(aspirin))
println(drugResp.text)

// Extension function style
val interp = aspirin.interpretWith(gpt)

// Fluent config builder
val claude = GPTConfig.create {
    provider  = LLMProvider.ANTHROPIC
    model     = LLMModels.Anthropic.CLAUDE_35_SONNET
    apiKey    = System.getenv("ANTHROPIC_API_KEY")
    maxTokens = 800
}
```

---

## 📁 Project Structure

```
bioKT/
├── README.md                 # This file
├── docs/                     # Full documentation (start at docs/README.md)
├── CONTRIBUTING.md, LICENSE, requirements.txt
├── benchmarks/               # ML, performance, rice-annotation and MTBV8 vaccine benchmarks
├── promoter/                 # Yeast promoter-strength model (Python)
└── biokt/
    ├── *.kt                  # Core sources and BioKtTest.kt
    ├── rice/, structure/, screening/, docking/, modeling/
    ├── dynamics/, immunology/, solubility/, mhc/, antigenicity/, ...
    ├── membrane-model.tsv    # Trained membrane classifier resource
    ├── src/test/kotlin/      # JUnit tests
    ├── src/test/resources/   # Small parity fixtures
    ├── *_viewer.html         # Report viewer resources
    ├── build.gradle.kts
    ├── settings.gradle.kts
    └── gradlew, gradlew.bat
```

Large datasets, model weights and generated results are not in the repository. The MTBV8 3D structure files are
included. Datasets and trained models must be downloaded and built: see
[docs/data-and-weights.md](docs/data-and-weights.md) for what is missing, and
[docs/ml-model-history.md](docs/ml-model-history.md) for the data sources and rebuild steps for each model.

---

## 🔨 Building from Source

### With Gradle (recommended)

```bash
git clone https://github.com/shankarnvs/bioKT.git
cd bioKT/biokt
sh ./gradlew test installDist
sh ./build/install/biokt/bin/biokt
```

On Windows, use `gradlew.bat test installDist` and
`build\install\biokt\bin\biokt.bat`. The installed distribution includes the
runtime dependencies. The library JAR is `build/libs/biokt-2.0.0.jar`.

### Requirements

- JDK 17
- The Gradle wrapper pins Gradle 9.7.1. The build uses Kotlin 1.9.22.

---

## 📱 Android Integration

Copy the production Kotlin files from `biokt/` and its production package directories (see [Module Overview](#-module-overview)) into your Android project's source set. Bundle `membrane-model.tsv` at the classpath root for membrane screening and the viewer resources for report generation.

```kotlin
// build.gradle.kts (app)
// No extra dependencies — just add the .kt files to your source set
```

For file I/O, use `SeqIO.parseString()` instead of `SeqIO.parse()`:

```kotlin
// Reading a FASTA file from Android file picker
val text = contentResolver
    .openInputStream(uri)
    ?.bufferedReader()
    ?.readText() ?: return

val records = SeqIO.parseString(text, "fasta")
```

Run heavy operations (alignment, BLAST, folding) on a background thread:

```kotlin
viewModelScope.launch(Dispatchers.Default) {
    val desc   = MolDescriptors.calculate(mol)
    val fold   = RNAInteraction.fold(rnaSeq)
    val result = DrugProteinBinding.score(drug, prot)
    withContext(Dispatchers.Main) { updateUI(desc, fold, result) }
}
```

---

## 🧪 Testing

Run the JUnit suite with `sh ./gradlew test` (`gradlew.bat test` on Windows).
The demo also runs 39 standalone checks and exits with an error if a check fails.

GitHub Actions runs the build, both test suites, and the rice annotation
correctness benchmark on pushes and pull requests. The workflow publishes the
JUnit reports and benchmark TSV as artifacts. See the
[rice benchmark instructions](benchmarks/rice-annotation/README.md) for the
fixtures and local reproduction commands.

The [JVM performance benchmarks](benchmarks/performance/README.md) measure VCF
parsing and annotation separately with JMH.

```bash
sh ./gradlew run
# ...
# Results: 39 passed, 0 failed out of 39 tests
```

| Test area | Count |
|---|---|
| DNA Sequence operations | 12 |
| RNA Sequence operations | 4 |
| Protein Sequence operations | 3 |
| Codon tables | 4 |
| Alignment (NW/SW/BLOSUM) | 4 |
| SeqIO (FASTA/FASTQ) | 4 |
| Restriction enzymes | 3 |
| Phylogenetics | 2 |
| IUPAC codes | 3 |
| **Total** | **39** |

---

## 📚 Documentation

Written documentation for students and researchers is in [docs/README.md](docs/README.md): getting started, architecture, a status and evidence entry for every model, the data guide, a research guide for papers, and a worked case study. Three document formats are also included:

| Format | File | Description |
|---|---|---|
| **Tutorial (core)** | `BioKt_v2_Tutorial.docx` | 18-chapter tutorial: sequences, alignment, BLAST, phylogenetics, molecules, descriptors, interactions, and reports. |
| **Tutorial (ML & GPT)** | `BioKt_v2_Tutorial_ML_GPT.docx` | Chapters 19–20: pretrained ML classifiers, custom model loading, ensemble predictions, GPT/Claude/Gemini/Ollama integration. |
| **Tutorial (Rice)** | `BioKt_v2_Tutorial_Rice.docx` | Chapter 21: VCF parsing, GFF3 annotation, SSR/cis-elements, expression analysis, haplotype blocks, selection sweeps. Appendix E: reference tables. |
| **API Docs (Interactive)** | `BioKt_v2_API_Docs.html` | Single-file interactive API reference. Click any module or class in the sidebar to navigate. |
| **API Docs (Frames)** | `BioKt_v2_API_Docs.zip` | Classic Javadoc-style three-frame documentation: package list · class list · detail view. 65 HTML files. |

Open `BioKt_v2_API_Docs.html` directly in any browser — no server needed.

---

## 🤖 AI Collaboration

The developer directed the original implementation with Anthropic Claude and the subsequent audit and evaluation with OpenAI Codex. Reuse of the library in JVM server applications became a second design goal.

### Original implementation with Claude

- **Library architecture** — module decomposition, class hierarchy, API design decisions
- **Initial Kotlin implementation** — 14 `.kt` files (~4,650 lines), including the SMILES parser, nearest-neighbour thermodynamics, Nussinov RNA folding, Wildman-Crippen LogP, Ertl TPSA, SantaLucia 1998 NN parameters, and empirical ADMET rules
- **Debugging** — systematic resolution of ~80 Kotlin 1.3 compatibility errors caused by a broken `sumOf{}` → `map{}.sum()` regex replacement (the most painful session involved tracking brace-depth mismatches across six files simultaneously)
- **API documentation** — the 65-file Javadoc-style HTML reference with a 3-frame layout, all 140+ method entries, and syntax-highlighted code examples
- **Tutorial document** — the 18-chapter, 100+ page BioPython-style tutorial with formatted code blocks, output blocks, and callout boxes, generated as `.docx`
- **Rice genomics subpackage** — `biokt.rice/`: 6 files, 2,970 lines covering VCF parsing, GFF3 annotation, SSR detection, 30 cis-elements, TE classification, R-gene patterns, 18 flowering genes, 6 stress gene sets, DESeq2 normalisation, Welch DE analysis, Gabriel haplotype blocks, windowed Tajima's D, and cross-population selection sweep scoring
- **ML inference engine** — `MLPredictor.kt`: built-in classifiers with literature-derived parameters, custom model JSON loader, and ensemble voting
- **LLM integration layer** — `GPTClient.kt`: multi-provider HTTP client (OpenAI, Anthropic, Google, Ollama), structured biological prompt builders, extension functions
- **Initial README**

### How the original collaboration worked

The session proceeded roughly as:

1. Human specified the goal: *"BioPython equivalent in Kotlin"*
2. Claude designed the module structure and wrote BioKt v1 (sequence, alignment, BLAST, phylogenetics)
3. Human requested expansion: *"add molecular interactions mimicking pyBioMed"*
4. Claude added five new modules (Molecule, MolDescriptors, ProteinDescriptors, SequenceInteraction, MoleculeInteraction)
5. A Python regex bug broke ~30 lambdas across all new files — Claude debugged this systematically over multiple turns
6. Human requested Javadoc-style API docs → Claude generated 65 HTML files
7. Human requested a BioPython-style tutorial → Claude wrote the 18-chapter document
8. Human requested this README

### Audit and evaluation with OpenAI Codex

The developer selected the workflows and requested comparisons against reference implementations and measured data. Codex assisted with build reproducibility, variant annotation and duplex corrections, regression tests, benchmark implementation and execution, and the pooled vertebrate membrane classifier. The [machine-learning benchmark](benchmarks/ml/README.md) documents the model inputs, training procedure and evaluation split.

#### How the membrane protein classifier evolved

The developer identified missed membrane proteins as a concern, requested comparisons with UniProt annotations and Biopython, and directed the expansion of the training panel. Codex implemented feature extractors, training scripts and the Kotlin prediction path, ran the comparisons, and helped interpret the errors.

- **Diagnosing missed proteins.** The original six-input Naive Bayes classifier detected 7 of 30 transmembrane positives and correctly rejected all 30 selected negatives on the initial human panel. Lowering its decision threshold recovered additional positives at the cost of false positives. Comparing predicted stretches with annotated coordinates helped distinguish missed regions from negative protein calls despite a localized region.
- **Testing candidate regions and descriptors.** Variable-length segmentation was combined with hydropathy windows. On a repeatedly inspected 19-protein comparison set, the combination increased the number of annotated segments at least half covered from 37 to 39 of 74. Both approaches detected the same 5 of 10 positive proteins. A separate Biopython comparison identified differences in aromaticity and isoelectric point; after correction, both inputs matched Biopython on all 79 sequences tested.
- **Changing the training procedure.** The prediction path for standard sequences moved to L2-regularized logistic regression with 116 inputs. A six-input logistic regression was refitted on the same training data to distinguish the contribution of additional descriptors from the effect of refitting. The evaluation progressed from the exploratory 60/19 split to a 508-protein human panel and finally to 737 proteins from 16 vertebrate species.
- **Selecting the pooled model.** The final fit used 545 development proteins. On the 192 evaluation proteins, the six-input refit missed 10 positives and produced 9 false positives; the pooled 116-input fit missed 7 and produced 2 false positives. Training the same 116-input model on human data alone had yielded 7 misses and 3 false positives on those cases. The evaluation included 128 previously examined human proteins and 64 newly reserved vertebrate proteins, with disjoint recorded Pfam identifiers across training and evaluation. [Training and split details](benchmarks/ml/README.md)

### Disclaimer

The scientific models implemented (ADMET rules, empirical binding scores, drug-likeness filters, etc.) are **in silico estimates** derived from published literature rules. They are suitable for educational use and early-stage computational triage, **not** for clinical or regulatory decision-making. Always validate predictions with experimental data.

---

## 🔄 Comparison with BioPython

| BioPython | BioKt |
|---|---|
| `Bio.Seq.Seq("ATCG", IUPAC.unambiguous_dna)` | `DNASequence("ATCG")` |
| `seq.complement()` | `seq.complement()` |
| `seq.reverse_complement()` | `seq.reverseComplement()` |
| `seq.transcribe()` | `seq.transcribe()` |
| `seq.translate()` | `seq.translate()` |
| `SeqIO.parse("f.fasta","fasta")` | `SeqIO.parse("f.fasta","fasta")` |
| `pairwise2.align.globalms(a, b, 2, -1, -2, -0.5)` | `PairwiseAligner(mode=GLOBAL).align(a, b)` |
| `NCBIWWW.qblast("blastn", "nt", seq)` | `db.blastn(query, eValueCutoff=1e-5)` |
| `Phylo.read("tree.nwk", "newick")` | `PhyloTree.fromNewick(text)` |
| `ProteinAnalysis(seq).gravy()` | `ProteinDescriptors.gravyIndex(seq)` |
| `ProteinAnalysis(seq).isoelectric_point()` | `seq.isoelectricPoint()` |
| `Chem.MolFromSmiles(smiles)` *(RDKit)* | `Molecule(smiles)` |
| `Descriptors.MolWt(mol)` *(RDKit)* | `MolDescriptors.molecularWeight(mol)` |
| `Descriptors.MolLogP(mol)` *(RDKit)* | `MolDescriptors.wilmanCrippenLogP(mol)` |
| `AllChem.GetMorganFingerprintAsBitVect(mol, 2)` | `Fingerprints.morgan(mol, radius=2)` |
| `DataStructs.TanimotoSimilarity(fp1, fp2)` | `Fingerprints.tanimoto(fp1, fp2)` |
| `PyPro.GetProDes(seq)` *(pyBioMed)* | `ProteinDescriptors.calculateAll(seq).toFlatMap()` |

---

## 📄 License & Disclaimer

### MIT License

```
MIT License

Copyright (c) 2026 BioKt Contributors

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

#### What this means in plain English

**What you CAN do** (no permission needed, no fee, no conditions):

- ✅ Use BioKt in your own projects — personal, academic, or commercial
- ✅ Copy, modify, and adapt the source code however you like
- ✅ Distribute it — share it with colleagues, publish it, include it in another library
- ✅ Sell a product that includes BioKt
- ✅ Sub-license it under different terms inside your own project

**The one condition:**

- 📎 If you distribute the code or include it in another project, keep the copyright notice and this license text attached. You do not have to credit the author publicly — you just keep the `LICENSE` file in the repository.

**What the author does NOT guarantee:**

- ❌ That the software works correctly for your specific use case
- ❌ That the scientific results (descriptors, ADMET values, binding scores) are accurate
- ❌ That the code is free of bugs or errors
- ❌ Any liability if something goes wrong as a result of using this software

---

### ⚠️ Scientific Accuracy Disclaimer

The original release documented an experiment in AI-assisted Kotlin development. Subsequent evaluations cover specific datasets and workflows. The [benchmark scripts](benchmarks/) and [pooled membrane classifier revision](https://github.com/shankarnvs/bioKT/commit/d8111097e9a57256ac0b1d392090cc22c3a89ab4) identify the scope of that evidence.

**Use at your own discretion. The author is not responsible for the accuracy or inaccuracy of any result produced by this library.**

Specific limitations to be aware of:

| Module | Limitation |
|---|---|
| `MolDescriptors` — LogP, TPSA, MW | Simplified atom-contribution estimates. Less accurate than RDKit or Schrödinger. |
| `MolDescriptors` — ADMET profile | Rule-based heuristics from published literature. Not validated clinical predictions. Do not use for drug safety decisions. |
| `DrugProteinBinding` — binding score | Empirical scoring function, not physics-based docking. Kd estimates are approximate. |
| `RNAInteraction` — folding | Simplified Nussinov algorithm (max base pairs). Not the full Turner energy model used by RNAfold or Mfold. |
| `SequenceDatabase` — BLAST | Educational-grade k-mer search. Not suitable as a replacement for NCBI BLAST at genome scale. |
| `PopGen` — Tajima's D, Fst, dN/dS | Standard implementations, but results should be verified with dedicated tools (e.g. DnaSP, PopGenome) for publication. |

**The right workflow:** Use BioKt for exploration, learning, and rapid prototyping. Confirm any result that matters with a validated, peer-reviewed tool before drawing scientific conclusions or making decisions based on it.

---

<div align="center">

**BioKt** · Developer-directed work with Claude and OpenAI Codex.

*Kotlin bioinformatics for the JVM — from sequences to drug discovery*

</div>
