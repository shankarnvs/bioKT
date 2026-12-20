# Research guide: using BioKt for a student project or paper

Written for: a student or supervisor planning a project, a thesis chapter or a paper with BioKt.

The MTBV8 work in this repository was mostly a set of checks that failed. Several predictors that looked
reasonable turned out to be at chance once the evaluation was made stricter. This guide turns those lessons
into a procedure. Follow it and your results will survive review.

## 1. Before you write any code

Write down, in one paragraph:

1. **The question.** For example: "Does a composition-based classifier separate membrane from soluble human
   proteins better than protein length?" A question that names a baseline is better than one that asks whether
   a tool "works".
2. **The claim you would make if it works**, and the claim you would make if it does not. Both must be
   publishable. If only success is publishable, the study is underpowered or the question is wrong.
3. **The data**, with source, version, download date and licence (see [data guide](data-and-weights.md)). The
   datasets and the large trained models are not in this repository. Download the data, then rebuild the model
   before you use it (see [ML model history §4](ml-model-history.md#4-how-to-rebuild-each-model)).
4. **The baseline.** What is the simplest method that answers the same question? Common baselines:
   majority class, length only, composition only, GC content only, the published tool you are comparing with.
5. **The evaluation.** How you split the data, which metric, and what counts as a meaningful improvement.

Decide the evaluation before you look at test results. Write it in a file in your project, with a date.

## 2. Evaluation rules learned from this project

Each rule below comes from a result in [models](models.md) or the [MTBV8 benchmark](vaccine-benchmark.md).

### Rule 1: check for length and composition confounds

- **What happened:** The first IFN-gamma model had a length-only baseline of AUC 0.31 on its old split. That
  split was length-confounded, so the model's apparent signal came from length. After length matching was added
  inside each split, the length baseline fell to 0.500 and the test AUC for the logistic model was 0.528.
- **Do this:** Always report a length-only baseline. Match positives and negatives on length (inside each
  split, not only across the full dataset: matching only the full set left the test split length-separable,
  AUC 0.37).

### Rule 2: split by source, not by row

- **What happened:** Peptides from the same paper are correlated. A random split lets the model learn the
  paper's assay style. The IFN-gamma holdout was split by publication. The FASTA files of the IFNepitope set
  carry no publication IDs, so its random-fold results are probably inflated.
- **Do this:** Split by publication, protein family (Pfam), homology cluster, or organism, depending on what
  makes your samples dependent. The signal peptide model used homology-grouped folds; the promoter model split
  by sequence identity because the same sequences appear in both media.

### Rule 3: remove sequence overlap between train and test

- **What happened:** The publication holdout removed training peptides that shared a 9-mer with test peptides,
  and the count was reported. In the hybrid reproduction, the paper-style variant (motifs mined on the full set,
  so test peptides can shape the motifs) gained about one accuracy point over the leak-free variant. That fits
  test-to-training leakage, but it was inferred, not tested.
- **Do this:** Remove test-overlapping training items, say how many you removed, and run a leak-free variant
  next to any variant that uses the full dataset.

### Rule 4: use an external test set if you can

- **What happened:** The internal publication holdout was already near chance (AUC 0.528). The external
  IFNepitope set confirmed it (0.495 raw, 0.521 length-matched). An internal split alone would not have shown
  how weak the model was, and an external set is the stronger check.
- **Do this:** If an independent dataset exists, hold it out from the start. Say clearly if you have none.

### Rule 5: report the baseline next to the model, every time

- **What happened:** The antigenicity model (AUC 0.756) looked better than the length baseline (0.748) only by
  a little. Reporting the baseline made that obvious.
- **Do this:** Put the baseline in the same table, with the same metric and split.

### Rule 6: report negative results

- **What happened:** The IFN-gamma model does not beat chance. It is kept in the repository with a warning in its
  own documentation. Neither the failure nor the warning was removed to make the project look better.
- **Do this:** Report every model you tried, including those that failed, in a table. A reviewer who sees
  only the winning model will ask what else you tried. A reviewer who sees the full table will trust the result.

### Rule 7: do not reuse the paper's numbers as your own

- **What happened:** The MTBV8 paper reports numbers from tools (NetMHCpan, IFNepitope, VaxiJen, AllerTOP, PSIPRED)
  that BioKt does not implement. The benchmark marks those rows as "not reproduced" instead of approximating them.
- **Do this:** Mark each row of a comparison table as reproduced, differs, disagrees, or not reproduced. Never
  fill a cell with a value from another tool.

### Rule 8: compare with the right tool

- **What happened:** The B-cell epitope heuristic was compared with paper epitopes chosen by ABCpred and BepiPred.
  The comparison is not fair, so the result is stated as "below chance" and no more.
- **Do this:** Compare each method with the tool its authors used, or state clearly that the comparison is a
  different question.

### Rule 9: check that the parts you use agree with a reference

- **What happened:** BioKt's ProtParam functions agree with Biopython 1.88 within rounding, and the Python
  models agree with their Kotlin ports on fixed fixtures (parity tests).
- **Do this:** Before you use a Kotlin predictor in a paper, run its parity test and check that the reference
  output matches.

### Rule 10: keep an audit trail

- **What happened:** The session log records each request, the outcome, and what was left open. The
  benchmark drivers write their outputs and per-run reports.
- **Do this:** Keep a log with the date, the commit hash, the data version and checksum, the command you ran, and
  the output file. Keep it in the repository (a short text file is enough).

## 3. Reproducibility checklist

Tick each item before you submit.

- [ ] The repository commit (full hash) is in the paper.
- [ ] JDK version, Gradle version (9.7.1 with the wrapper), Kotlin version (1.9.22) are stated.
- [ ] Python version and package versions are stated (`requirements.txt` gives the list; pin exact versions in
      your own `requirements.lock` when you finish).
- [ ] Each dataset has source, version, download date, licence and checksum.
- [ ] The random seeds are fixed and reported. The MTBV8 scripts use seed 42 for the stratified split.
- [ ] Every table reports the baseline, the metric, the split and the number of samples.
- [ ] Confidence intervals or standard deviations across seeds are reported where the test set is small (the
      class I HLA models used five split seeds because the test sets had only 450 to 860 peptides).
- [ ] The commands needed to reproduce each table are in a README in the folder that produced it.
- [ ] Large files are not in git; the README says how to rebuild them.
- [ ] The limits section says what the method does not do.

## 4. Writing the methods and results

### Methods: what to name

- Name the BioKt package and the class (for example `biokt.structure.SecondaryStructurePredictor`), and the
  repository URL and commit.
- Name the training data and say which subset you used.
- If you changed a method, say how, and why.

### Results: what to avoid

- Do not describe a result as "validated" unless you compared it with an independent external dataset or
  with experimental data.
- Do not describe a heuristic as a prediction. The epitope and CRISPR rules are heuristics.
- Do not describe an in-distribution score as a generalisation result. The promoter model's in-distribution
  Pearson is 0.895; out of distribution it is 0.551.
- Do not claim binding, immunogenicity or efficacy from a computational score alone. Vaccine candidates need
  wet-lab testing. The docking and structure outputs in this repository are not validated for any binding claim.

### Citing BioKt

Cite the repository with its commit hash, and cite the original method papers for each predictor you use (see
the references in each model's KDoc, and in [models](models.md)). The repository's README describes the AI
assistance used to write parts of the code; disclose AI assistance in your paper in the way your venue requires.

## 5. Example project outlines

| Project | Question | Data | Baseline | Evaluation |
|---|---|---|---|---|
| Promoter strength across media | Does the defined-medium model transfer to the complex medium? | Vaishnav 2022, both media | Mean prediction; GC-content linear model | Train on defined, test on complex; report both |
| Signal peptide cleavage | Can ESM-2 features locate the cleavage site within 2 residues? | UniProt signal peptides, homology folds | Existing `SignalPeptidePredictor` | Grouped CV; report exact and within-2 accuracy |
| HLA-aware binding | Do HLA features add to peptide features for class I? | IEDB MHC ligands, split by PubMed ID | Peptide-only model | Five split seeds; report the gain and its spread |
| Membrane classifier on a new species | Does the human-trained classifier transfer to another organism? | UniProt reviewed proteins from a new taxon | Length-only; majority class | Same procedure as the repository's ML benchmark, with the new taxon as the test set |

## 6. Working with the repository as a student group

1. Fork the repository on GitHub. Work on a branch named after your project.
2. Add your data under `data/` and add that folder to `.gitignore`.
3. Put your scripts in `projects/<your-project>/` (or the benchmark folder for your topic).
4. Write a README in that folder with the question, the data, the commands, and the results table.
5. Open a pull request to the main repository only for changes to shared code. Keep project results in your fork.
6. Read [CONTRIBUTING.md](../CONTRIBUTING.md) before you open a pull request.
