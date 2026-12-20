# BioKt documentation

Written for: students and researchers who want to use BioKt in a project, extend it, or reproduce its
benchmarks for a publication.

BioKt is a Kotlin/JVM bioinformatics library with a set of Python training scripts and benchmark drivers
beside it. Some parts are mature and tested against reference implementations. Others are experimental and
were evaluated, found to be weak, and kept for transparency. These documents say which is which.

## Start here

| If you want to... | Read |
|---|---|
| Build the library, run the tests, and try the demo | [Getting started](getting-started.md) |
| Understand the code layout and what each package does | [Architecture](architecture.md) |
| Look up a specific predictor: inputs, outputs, evidence, limits | [Models and modules](models.md) |
| Know what is *not* in the repository and where to get it | [Data, weights and external resources](data-and-weights.md) |
| See how each ML model was built, what data it used, and how to rebuild it | [ML model history](ml-model-history.md) |
| Plan a student project or a paper using BioKt | [Research guide](research-guide.md) |
| See a full worked example and its results, including failures | [MTBV8 vaccine benchmark](vaccine-benchmark.md) |
| Understand how the project got to its current state | [Development history](development-history.md) |

## Other documents in the repository

| Document | Purpose |
|---|---|
| [README.md](../README.md) | Overview, quick start, API examples |
| [BioKt_v2_Tutorial.docx](../BioKt_v2_Tutorial.docx) | 18-chapter tutorial: sequences, alignment, BLAST, phylogenetics, molecules, descriptors, interactions, reports |
| [BioKt_v2_Tutorial_ML_GPT.docx](../BioKt_v2_Tutorial_ML_GPT.docx) | Chapters 19-20: ML classifiers, custom model loading, LLM integration |
| [BioKt_v2_Tutorial_Rice.docx](../BioKt_v2_Tutorial_Rice.docx) | Chapter 21: rice genomics (VCF, GFF3, expression, haplotypes) |
| [BioKt_v2_API_Docs.html](../BioKt_v2_API_Docs.html) | Single-file interactive API reference (open in a browser) |
| [SESSION_LOG.md](../SESSION_LOG.md) | Condensed log of the MTBV8 benchmark work, with every negative result |
| [CONTRIBUTING.md](../CONTRIBUTING.md) | How to propose and submit changes |
| `benchmarks/*/README.md` | Per-benchmark instructions (ML, performance, rice annotation, vaccine) |

## Reading order for a new student

1. [Getting started](getting-started.md): get the tests passing first.
2. [Architecture](architecture.md): find the package you need.
3. [Research guide](research-guide.md): before you use any predictor in a paper, read its evidence and the
   evaluation rules.
4. [Models and modules](models.md): check the status of the predictor you plan to use.
