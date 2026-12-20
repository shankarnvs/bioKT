# Development history

Written for: a student who wants to know how the current code came about, and which parts are recent.

Commit hashes are from the research repository's branch `private/native-research`, which extends the public
`main` branch. Dates in the session log are the dates of the work.

## 1. Library history (git)

| Period | Commits (short hash) | What changed |
|---|---|---|
| Early | `380c1e8`, `8e934a3`, `4875fb6`, `f840dfd`, `ee8dc84` | Interaction scores; API documentation and tutorial; README; report generation; ML and report packages |
| Rice genomics | `7c7f028`, `3f12866` | Rice genomics package added; folder renamed |
| Build and CI | `9e1124a`, `992902c`, `e8d29b1`, `e45e2f1`, `c20883f` | Reproducible builds, a rice variant annotation fix, a correctness benchmark, GitHub Actions, JVM performance benchmarks |
| Interactions | `99fc4db`, `b96b2ec`, `8dfa00b` | Interaction benchmark and drug-protein calibration; a fix for terminal duplex mismatch counting; diploid C/T genotype parsing |
| Membrane classifier | `d811109`, `68ecd20`, `6b24e89`, `d5c8f65` | Pooled vertebrate model for membrane predictions; development goals and AI contributions by revision; merge of the evaluated library; iterative classifier development |
| Native research packages | `69ca07f`, `5eab383`, `e20fa8e` | Native packages with benchmark evidence (backbone, screening, docking, dynamics); Gradle 9.7.1 wrapper pinned |
| Epitope and cloning | `537e545` | Epitope, codon optimisation, cloning and promoter-strength modules |
| MHC, antigenicity, structure | `4bc9edf`, `dc7536f` | MHC class I and II models, the IFN-gamma models, sequence-to-structure heads, session log |
| 3D models | `81fcfcf`, `c9b3d2b` | MTBV8 3D models: unfolded Cα trace, ESMFold fold, and a Kotlin pipeline for the coarse model |
| Signal peptide, allergenicity | `6954b12` | ESM-based signal-peptide model; homology and organism cross-validation; allergen and ESMFold construct checks |
| Whole-construct model | `9e68b0a` | Whole-construct 3D model (ESMFold for HBHA), allergenicity and structure checks |

The public `main` branch of the same project ends at `d5c8f65`. The commits after it on the research branch add
the research packages, the vaccine benchmark and the documentation described here. Dates in the table are
approximate: they come from the session log and the file modification times.

## 2. Vaccine benchmark history (session log)

The MTBV8 benchmark was developed in sessions from 27 November to 19 December 2026. The full log is in
[SESSION_LOG.md](../SESSION_LOG.md). The model-by-model history, with datasets and rebuild steps, is in
[ML model history](ml-model-history.md). The main phases:

| Phase | Dates | Outcome |
|---|---|---|
| Benchmark of existing BioKt features against the paper | 27 to 28 Nov | Physicochemical properties reproduced; solubility, B-cell and codon results disagree or are not comparable |
| MHC class I PSSM, antigenicity proxy | 27 to 28 Nov | MHC class I: held-out AUC 0.58 to 1.00 by allele; antigenicity: 0.756 test AUC, at length baseline 0.748 |
| Structure: PDB parsing, AlphaFold models of the nine proteins | 27 to 28 Nov | Parser added; dataset moved out of the library tree during cleanup |
| IFN-gamma v2 dataset and models | 30 Nov to 1 Dec | Dataset cleaned (9,872 peptides); all model classes at or near chance on the publication holdout |
| Paper review and hybrid reproduction | 1 Dec | IFNepitope hybrid not reproduced (0.778 vs 0.821 accuracy) |
| Structure runtime fix and class I HLA features | 2 Dec | `ss-weights.txt` restored; HLA-aware class I models add about 0.02 AUC, still near chance |
| Signal peptide, allergenicity, antigenicity v2 | 2 to 10 Dec | Signal peptide model with homology-grouped CV; AllerTOP v2 port (accuracy 0.806); per-segment drivers |
| Sequence-to-structure and 3D models | 4 to 12 Dec | Sequence-to-structure network on ESM-2 embeddings: Q3 0.767 on held-out proteins (0.544 baseline); ESMFold model; domain-based construct model; docking control fails |
| Documentation and public release | 19 Dec | This documentation; public code-only repository |

## 3. What was decided along the way

- **Negative results stayed in.** The IFN-gamma model and the docking code were kept with warnings, because
  removing them would hide what was tried.
- **Datasets stayed out of git.** The IEDB exports, Zenodo data, AlphaFold archive and ESMFold weights are
  downloaded by documented steps. The large ones are never committed.
- **Parity is required for ported models.** Each Kotlin port of a Python model is tested against the Python output.
- **Benchmarks state what they do not measure.** The MTBV8 table lists steps as "not reproduced" rather than
  approximating them.

## 4. Known open issues

- The IFNepitope hybrid reproduction gap is not explained.
- The allergenicity training data is not in the repository and its provenance is not recorded there.
- The ESM and seq2struct weight files are not in the public repository and must be regenerated.
- Two Cα atoms in the ESMFold construct model are 1.44 Å apart; the construct model needs restraints before any
  docking or dynamics.
- The E. coli codon table is built from a 14-CDS sample and should not be used for CAI claims.
