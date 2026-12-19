# Session log: MTBV8 vaccine benchmark with BioKt

Date range: 2026-11-27 to 2026-11-28.
This is a condensed log of the conversation, not a verbatim transcript. It records each request, what was done, the results, and what is still open.

## 1. Starting point

- Request: redo everything in `insilico vaccine.pdf` (Andongma et al., 2023, MTBV8 multi-epitope TB vaccine) with BioKt, to benchmark it.
- The PDF could not be read by the Read tool, so it was extracted with `pdftotext`.
- BioKt repo: `BioKt-private-research/`. Built offline with Gradle (JDK 17).

## 2. Benchmark of what BioKt already implements

Driver: `benchmarks/vaccine/MtbV8Benchmark.java`. README: `benchmarks/vaccine/README.md`.

- All 41 selected epitopes (15 CTL, 16 HTL, 10 B-cell) found in exactly one candidate protein, by sequence search.
- Construct: 933 aa, matches the paper only with the current UniProt HBHA (199 aa) and the His6 tag counted. The paper's Table 1 gives HBHA as 205 aa, and every Table 1 length differs from current UniProt.
- ProtParam-style properties match the paper within rounding: MW 94.85 kDa (paper 94.84), pI 8.91, GRAVY -0.32, aliphatic index 71.91. Instability index 26.07 (paper 26.44).
- Solubility (BioKt E. coli composition model): INSOLUBLE, margin +1.76. The paper reports soluble. Disagrees.
- B-cell heuristic (Parker window): 4 of 10 paper B-cell epitopes covered, below the 54% background rate.
- Codon optimization, E. coli: GC 66.2% (paper 54.8%). CAI not comparable (BioKt's E. coli table is a 14-CDS sample, flagged unreliable).
- Secondary structure: composition proxy only, not comparable to PSIPRED.

Report: `benchmarks/vaccine/results/MTBV8_BioKt_Benchmark_Report.docx` (built by a docx-js script kept in the session scratchpad).

## 3. MHC class I predictor (built)

- Data: IEDB MHC ligand full export (`mhc_ligand_full_single_file.zip`, 331 MB; inner CSV 10.3 GB). Stored in `benchmarks/vaccine/data/iedb/` (git-ignored).
- Extraction: `benchmarks/vaccine/scripts/extract_iedb_mhc1.py` streams the CSV from the zip. Kept 34,062 class I binding records for A*01:01, A*02:01, A*03:01, A*24:02 and B*07:02.
- Bug found and fixed: first filter matched only the literal word "binding", and IEDB uses IC50, KD and EC50 labels. The stale process was stopped at your request (PID 1739) and the extraction rerun.
- Training: `benchmarks/vaccine/scripts/train_mhc1_pssm.py`. 9-mer log-odds PSSM per allele. Labels: binder at or below 500 nM, non-binder at or above 5000 nM. Split by PubMed ID (80/20).
- Held-out AUC: A*01:01 0.58, A*02:01 0.80, A*03:01 0.86, A*24:02 1.00 (10 binders, 6 non-binders, not reliable), B*07:02 0.66.
- BioKt Kotlin scorer: `biokt/mhc/MhcIPredictor.kt`, weights `biokt/mhc/mhc1-pssm.tsv`, tests `biokt/src/test/kotlin/MhcIPredictorTest.kt` (4 pass, including parity with Python).
- Benchmark on paper CTLs: AUC 0.59 against background 9-mers from the same proteins. Near chance. Biased toward longer paper peptides (more windows).

## 4. Antigenicity (built as a proxy, weak)

- No labelled antigen set, and VaxiJen's parameters are unavailable. You asked me to choose proxy labels and train.
- Labels: positive if the protein contains a positive linear peptide from IEDB's MHC ligand export (1,581,617 unique peptides; extracted by `benchmarks/vaccine/scripts/extract_iedb_positive_peptides.py`). Negative otherwise. Training pool: 3,997 reviewed *M. tuberculosis* H37Rv proteins (UP000001584). Candidates and HBHA held out.
- Base model: composition (20), log10 length, Kyte-Doolittle autocorrelation lags 1-5. Logistic regression, class-balanced. Script: `benchmarks/vaccine/scripts/train_antigenicity.py`.
- Kotlin: `biokt/antigenicity/AntigenicityPredictor.kt`, weights `antigenicity-model.tsv`, scale `aa-kyte-doolittle.tsv`, tests pass (parity with Python).
- Single 80/20 split: test AUC 0.756; length-only baseline 0.748.
- Other classifiers on the same split (none better): random forest 0.754, SVM RBF 0.748, HistGradientBoosting 0.733, MLP 0.733, LightGBM 0.746 / 0.753.
- Stratified CV, 5-fold: logistic 0.742 +- 0.031, LightGBM 0.737 +- 0.027, length 0.723 +- 0.021.
- Stratified CV, 10-fold: logistic 0.742 +- 0.036, LightGBM 0.738 +- 0.035, length 0.723 +- 0.024.
- k-fold gives a more reliable estimate and spread, but does not raise AUC. The labels are the limit.

### Antigenicity v2 (steps 2, 4, 5)

Script: `benchmarks/vaccine/scripts/antigenicity_v2.py`. Results: `benchmarks/vaccine/results/antigenicity_v2_cv.tsv`, `antigenicity_v2_folds.tsv`. Log: `benchmarks/vaccine/data/antigen/v2.log`.

- Step 2: epitope-level model (LightGBM on one-hot 9-mers), with held-out windows removed from training, and out-of-fold features.
- Step 4: dipeptide features.
- Step 5: ESM-2 8M embeddings (`facebook/esm2_t6_8M_UR50D`, stored in `benchmarks/vaccine/data/esm/`, git-ignored).

5-fold AUC (accuracy in brackets):

| Feature set | Logistic | LightGBM |
|---|---|---|
| base | 0.742 (0.671) | 0.737 (0.699) |
| + dipeptides | 0.671 (0.635) | 0.733 (0.714) |
| + ESM | 0.696 (0.664) | 0.739 (0.724) |
| + epitope model | 0.741 (0.676) | 0.737 (0.701) |
| all | 0.641 (0.638) | 0.734 (0.724) |

- No feature set improves AUC. LightGBM with ESM or all features gains about 0.02 accuracy.
- Logistic regression overfits when features are added (default regularization, not tuned).
- Recommendation given: keep the base logistic model in BioKt. Fix the labels before adding model complexity (length-matched or study-matched negatives).
- Not yet done: length-matched or study-matched negatives.

## 5. Structure (in progress)

- Request: fix the structure package with 3D modelling.
- Existing `biokt/structure/`: backbone angle calculation, bond validation, bond idealization. No file reader and no structure predictor.
- Added `biokt/structure/PdbStructure.kt`: PDB ATOM parser (chains, residues, backbone, C-alpha, pLDDT from the B-factor column, first alternate location only, HETATM ignored). Test file `biokt/src/test/kotlin/PdbStructureTest.kt`, fixture `biokt/src/test/resources/1CRN.pdb`. Code written; tests not yet run successfully.
- Not done: structure prediction from sequence. BioKt has none, and this was not built. Parsing only.
- AlphaFold files: the nine `AF-*.pdb` placeholders were my earlier 403 error pages and were deleted. Real models are still needed. Option found: `https://ftp.ebi.ac.uk/pub/databases/alphafold/v6/UP000001584_83332_MYCTU_v6.tar` (449 MB, whole *M. tuberculosis* proteome). Not downloaded.
- Test run status: failing. Gradle's daemon disappears on this PC, even with a fresh daemon. Earlier, a Kotlin compiler error appeared when the daemon used a different JDK (JVM version string 25.0.4.1). Changes made: `~/.gradle/gradle.properties` now has `org.gradle.jvmargs=-Xmx2g -Dfile.encoding=UTF-8`. Logs: `benchmarks/vaccine/data/structure-test.log`.

## 6. Rules followed

- Datasets kept out of git: `benchmarks/vaccine/.gitignore` ignores `data/iedb/`, `data/antigen/`, `data/esm/`.
- Nothing committed. `biokt/bin/` was untracked before this work and is left alone.
- Killing PID 1739 was denied by the permission check; you then asked for it to be stopped, and it had already exited on its own.
- The docx report was rebuilt with the antigenicity section, but its status table still lists structure and docking as not built.

## 7. What to do next (after the PC restart) — SUPERSEDED, see section 8

The steps below are out of date: commit `4bc9edf` already holds the structure and SS work, and the structure datasets were later moved to `scrap/` (section 8.1).


1. Check Gradle works. From `BioKt-private-research/biokt`:
   ```
   ./gradlew --offline test --tests 'biokt.structure.*'
   ```
   - If it passes: the six `PdbStructure` tests are verified. Go to step 2.
   - If it still fails with "daemon disappeared": run `./gradlew --stop`, then retry with `./gradlew --offline --no-daemon test --tests 'biokt.structure.*'`. If that also fails, send me `benchmarks/vaccine/data/structure-test.log`.
2. Download the AlphaFold archive (449 MB, whole *M. tuberculosis* proteome). Run from `BioKt-private-research/`:
   ```
   mkdir -p benchmarks/vaccine/data/structures/archive
   wget -O benchmarks/vaccine/data/structures/archive/UP000001584_83332_MYCTU_v6.tar \
     https://ftp.ebi.ac.uk/pub/databases/alphafold/v6/UP000001584_83332_MYCTU_v6.tar
   ```
   If `wget` is not installed on Windows, use `curl -L -o <same path> <same URL>` instead. Scripted downloads from `alphafold.ebi.ac.uk/files/` return 403, so use the FTP URL above.
3. List the archive contents to see the exact file names, then extract only the nine proteins:
   ```
   tar -tf benchmarks/vaccine/data/structures/archive/UP000001584_83332_MYCTU_v6.tar | grep -E "P9WIP9|P9WJE1|P9WIP1|P9WK55|L7N675|P9WNK7|P9WNK5|P9WK65|P9WJD7"
   tar -xf benchmarks/vaccine/data/structures/archive/UP000001584_83332_MYCTU_v6.tar -C benchmarks/vaccine/data/structures/archive \
     $(tar -tf benchmarks/vaccine/data/structures/archive/UP000001584_83332_MYCTU_v6.tar | grep -E "P9WIP9|P9WJE1|P9WIP1|P9WK55|L7N675|P9WNK7|P9WNK5|P9WK65|P9WJD7")
   ```
   If the extracted files end in `.gz`, decompress them into the structures folder with the expected names:
   ```
   for id in P9WIP9 P9WJE1 P9WIP1 P9WK55 L7N675 P9WNK7 P9WNK5 P9WK65 P9WJD7; do
     f=$(find benchmarks/vaccine/data/structures/archive -name "*${id}*" | head -1)
     case "$f" in
       *.gz) gunzip -c "$f" > benchmarks/vaccine/data/structures/AF-${id}-F1-model_v6.pdb ;;
       *)    cp "$f" benchmarks/vaccine/data/structures/AF-${id}-F1-model_v6.pdb ;;
     esac
   done
   ```
   The file is `.pdb` or `.cif` inside the tar. If it is `.cif`, tell me and I'll adapt the parser (the current parser reads PDB format only).
   Afterwards, delete the archive folder to free 449 MB: `rm -rf benchmarks/vaccine/data/structures/archive`.
4. Check each file is more than a few KB and has ATOM records:
   ```
   for f in benchmarks/vaccine/data/structures/AF-*.pdb; do echo "$f $(wc -c < "$f") bytes, $(grep -c '^ATOM' "$f") ATOM lines"; done
   ```
   You should see nine lines. Each should have roughly 8 ATOM lines per residue (for example, about 1,600 for HBHA's 199 residues).
   The nine proteins are: P9WIP9 (HBHA), P9WJE1 (EspA), P9WIP1 (Mpt63), P9WK55 (LprA), L7N675 (PPE18), P9WNK7 (EsxA), P9WNK5 (EsxB), P9WK65 (LppX), P9WJD7 (EspC).
5. Ask me to run the structure analysis: parse each component, compute pLDDT per residue, and run the elastic-network mode analysis on the C-alpha trace. Report the results in the docx.
6. Antigenicity: decide whether to try length-matched or study-matched negatives. This is the step most likely to show whether the model learns anything beyond length and study bias.
7. Still not built: structure prediction from sequence, and docking to TLR4. BioKt has no model for either, and the 933-aa construct has no reliable 3D model.
8. Commit only when you ask. Nothing has been committed.


## 8. Session 2026-11-30 to 2026-12-01

Requests are listed in the order they were made. Nothing has been committed in this session.

### 8.1 Cleanup for a clean build

- Structure-prediction datasets moved to `scrap/` (same relative paths): `benchmarks/vaccine/data/reference/3FXI.pdb`, `benchmarks/vaccine/data/structure-test-run2.log`, `biokt/src/test/resources/ss_parity.tsv`, `biokt/src/test/resources/ss_parity_sequence.txt`, `biokt/src/test/kotlin/SecondaryStructurePredictorTest.kt`.
- `scrap/` added to a shared `.gitignore` (it was excluded only by the local `.git/info/exclude`). 29 tracked files that moved out are staged as deletions (`git rm --cached`).
- `gradlew test` after cleanup: BUILD SUCCESSFUL (log `benchmarks/vaccine/data/build-clean-test.log`).
- Known issue, fixed 2026-12-02 (section 10.1): `ss-weights.txt` was restored to `biokt/structure/` from HEAD.

### 8.2 IFN-gamma dataset v2 (from IEDB `tcell_full_v3.zip`)

Scripts: `extract_ifng_rows_v2.py`, `build_ifng_dataset_v2.py`. Outputs: `data/iedb/derived/ifng_dataset_v2_*.tsv` (git-ignored), `results/ifng/dataset_v2_*.tsv` (tracked).

| Step | Before | After |
|---|---|---|
| Human linear IFN-gamma rows | 218,866 | 218,866 |
| 1. Allele-level HLA restriction | 218,866 | 56,127 |
| 2. PMID, source protein, start present | 56,127 | 27,193 |
| 3. Identical peptides collapsed, overlapping library peptides removed | 27,193 | 12,764 |
| 4. Peptides after conflict resolution | 12,764 rows | 9,872 peptides |

- Source protein comes from the epitope record (`Epitope | Source Molecule`), not `Molecule Parent` as in v1.
- Conflicts resolved by majority over publications; ties decided by mean response strength (412 conflicting peptides: 167 majority, 245 tie).
- Response strength on 0–1: Negative 0, Positive-Low 0.25, Positive 0.5, Positive-Intermediate 0.75, Positive-High 1.0. This ordinal mapping is an assumption.
- Length matching is done inside each split. Matching only the full dataset left the test split length-separable (AUC 0.37).

### 8.3 Models on the v2 data

Split: publication holdout (about 20% of peptides in test), training peptides sharing a 9-mer with test removed. Not an external test.

- Logistic (v2): test AUC 0.528 (1,246 test peptides). Length-only baseline 0.500.
- Learning curve, 25%–100% of training: AUC 0.51–0.52 (`learning_curve.tsv`).
- SVM linear / RBF: AUC 0.537 / 0.545 (`svm_check.tsv`).
- Attention transformer, 3 seeds: mean AUC 0.517. Residual 1D CNN, 3 seeds: mean 0.534 (`nn_check.tsv`).
- Conclusion: no model class tested reaches a usable AUC on this split.

### 8.4 External data

- IFNepitope IFN-gamma main set (3,705 positive, 6,728 negative, MHC class II, about 2013 IEDB snapshot): `data/external/ifnepitope/` (git-ignored). Source: webs.iiitd.edu.in/raghava/ifnepitope/dataset.php.
- External test with the v2 logistic model: AUC 0.495 raw, 0.521 length-matched (`external_ifnepitope_eval.tsv`). 587 peptides shared with v2 removed from training.
- IEDB `tcell_full_v3.zip`: the current release is byte-identical to the local copy, so no second IEDB export is available.
- Calis 2013 class I immunogenicity supplements: not obtained. PLoS and PMC return HTML instead of the spreadsheets. Class I counterpart in IEDB (CD8 IFN-gamma assays) is already inside the v2 extraction but not yet modelled separately.

### 8.5 Paper review: `insilico vaccine.pdf` (MTBV8)

- The 15-mer IFN-gamma step uses the IFNepitope server (Dhanda, Vir & Raghava 2013, PMC4235049), trained on the main set above.
- IFNepitope evaluation (full text): five-fold CV on the complete main set, random folds, no independent test. Hybrid (motif + SVM) reports 82.10% accuracy and MCC 0.62; SVM alone MCC 0.33 (residue composition) to 0.54 (dipeptide + length).
- Our SVM on the same data (random 5-fold, `svm_check.tsv`): linear MCC 0.35, RBF MCC 0.47. Close to the paper's SVM-only range.

### 8.6 Hybrid reproduction (in progress)

Script `reproduce_ifnepitope_hybrid.py`. MERCI is approximated: Koolman-Rohm and Betts-Russell class schemes are approximations, motifs are length 4–5 with at most one class-generalised position, and the top 100 exclusive motifs per scheme and class are kept. Variant A mines motifs inside training folds only (leak-free). Variant B mines them from the full dataset (paper-style). Output: `results/ifng/hybrid_reproduction.tsv`. Result (`hybrid_reproduction.tsv`, IFNepitope main set, 10,328 peptides, 5-fold CV):

| Variant | Accuracy | MCC | Sensitivity | Specificity | Motif-covered peptides |
|---|---|---|---|---|---|
| SVM only | 0.770 | 0.473 | 0.445 | 0.945 | 0 |
| Hybrid, leak-free (A) | 0.765 | 0.461 | 0.435 | 0.943 | 2,146 |
| Hybrid, paper-style (B) | 0.778 | 0.495 | 0.460 | 0.950 | 2,163 |
| Paper (reported) | 0.821 | 0.620 | — | — | — |

- The paper's 0.821 / 0.62 is not reproduced. The best variant reaches 0.778 / 0.495.
- Motifs add nothing in the leak-free variant. In the paper-style variant they add about one accuracy point, which fits test peptides feeding the motifs.
- Likely causes of the gap, not yet tested: the MERCI approximation (class tables, motif length, the 100-motif cap), the SVM feature set (we used amino acid + dipeptide + length), and the paper's SVM kernel and parameter tuning, which we did not reproduce.

## 9. Current state

- v2 dataset built; no model tested beats chance on the publication holdout or the external IFNepitope test.
- Open: hybrid reproduction gap (8.6, not reproduced); class I dataset (Calis supplements unavailable, IEDB CD8 assays available); whether to pursue an HLA-aware representation.
- Not committed. Working tree changes are listed by `git status`.

## 10. Session 2026-12-02

Requests are listed in the order they were made. Nothing has been committed in this session.

### 10.1 ss-weights.txt runtime path

- Cause: `biokt/structure/ss-weights.txt` is tracked in HEAD, and the cleanup in 8.1 staged it as a deletion. The resource is packaged from `structure/*.txt` (`build.gradle.kts`).
- Fix: restored from HEAD with `git checkout HEAD -- biokt/structure/ss-weights.txt` and unstaged the deletion.
- Check: HEAD has two different weight files (`biokt/structure/ss-weights.txt` and `benchmarks/vaccine/results/ss/ss_weights.txt`). Both reproduce the Python parity reference (`ss_parity.tsv`) to within 1e-7, so the choice does not change predictions. The HEAD copy is used because the predictor loads that path.
- Runtime: `gradlew --offline classes` builds, and `build/resources/main/structure/ss-weights.txt` is present. A Java harness calling `SecondaryStructurePredictor.predict` on `ss_parity_sequence.txt` returns the same 60 states as the Python reference.
- `scrap/biokt/structure/ss-weights.txt` is a leftover copy from the cleanup. It was left in place.

### 10.2 Class I IFN-gamma dataset

- `build_ifng_dataset_v2.py` gained `--mhc-class I|II`. Without it the output is unchanged; the default run was checked byte for byte against the previous v2 outputs.
- Class I restriction is the IEDB `MHC class` column value `I` (CD8 assays). Outputs: `data/iedb/derived/ifng_dataset_v2_class1_{peptides,assays}.tsv` (git-ignored), `results/ifng/dataset_v2_class1_{report,by_protein,by_publication}.tsv` (tracked).
- Class II is built the same way (`--mhc-class II`, `dataset_v2_class2_*`) as a check. The class I and II peptide sets sum to about the mixed v2 set.

| Step | Class I | Class II |
|---|---|---|
| Human linear IFN-gamma rows, by class | 67,966 | 61,076 |
| Defined allele restriction | 44,450 | 11,557 |
| PMID, protein and start present | 16,703 | 10,378 |
| After overlap removal (assay rows) | 8,768 | 4,010 |
| Peptides after conflict resolution | 6,466 (4,100 pos) | 3,409 |
| Length-matched per class | 2,070 + 2,070 | 1,018 + 1,018 |

### 10.3 HLA-aware representation (class I)

Script `scripts/train_ifng_class1_hla.py`. Same peptide features, publication holdout and length matching as the v2 model. Repeated for five split seeds because the test set has 450–860 peptides. Output `results/ifng/class1_hla/hla_eval.tsv`.

| Feature set | Mean test AUC | SD across seeds |
|---|---|---|
| A peptide only (baseline) | 0.519 | 0.017 |
| B + allele group one-hot (locus and 2-digit family, 60 groups) | 0.541 | 0.020 |
| C + MHC class I PSSM score for the restricting allele | 0.517 | 0.018 |

- Length-only baseline: 0.500.
- B beats A on all five seeds (paired gains +0.003 to +0.033). The gain is small, and it may be partly allele-frequency bias in the positive publications rather than binding information.
- C does not help. Its PSSM covers only about half of the test peptides (170–412 per seed).
- Caveat: the PSSM was fitted on IEDB MHC binding data, which may share peptides with the test publications. A C result would be optimistic, and it still does not help.
- The full per-allele one-hot, pseudo-sequence and interaction models were run next (10.5).

### 10.4 Current state

- Class I dataset built. Allele-group features give a small, consistent AUC gain (about +0.02). Overall performance is still near chance.
- Not committed. Working tree changes are listed by `git status`.

### 10.5 Full allele one-hot, pseudo-sequence and interaction models

Script `scripts/train_ifng_class1_hla2.py --hla-fasta <hla_prot.fasta>`. Same data, split, length matching and five seeds as 10.3. Output `results/ifng/class1_hla2/hla2_eval.tsv`.

- HLA sequences: IPD-IMGT/HLA `hla_prot.fasta` (ANHIG/IMGTHLA, Latest), downloaded 2026-12-02 and kept outside the repo. 120 of 121 dataset alleles have a sequence. `HLA-B*44:01` has none and gets zero vectors.
- Pseudo-sequence: each allele is aligned to HLA-A*02:01 by semi-global alignment (own implementation, match +2, mismatch -1, gap -2). Columns are reference positions 25-205 (alpha-1 and alpha-2). The 77 columns that vary across alleles are kept, one-hot over 21 symbols (1,617 features). The alignment is not checked against the IMGT alignment.
- Interaction models: I-LR is logistic regression on peptide features, 8 PCA components of the pseudo-sequence, and peptide composition x PCA products. I-GB is gradient-boosted trees on peptide features and PCA components.

| Set | Mean test AUC | SD | Mean gain over A | Seeds better than A |
|---|---|---|---|---|
| A peptide only | 0.519 | 0.017 | — | — |
| B1 full allele one-hot (121) | 0.535 | 0.030 | +0.016 | 4/5 |
| B2 pseudo-sequence one-hot | 0.537 | 0.022 | +0.018 | 4/5 |
| I-LR interaction, logistic | 0.528 | 0.014 | +0.009 | 5/5 |
| I-GB interaction, boosted trees | 0.536 | 0.039 | +0.016 | 3/5 |

- All HLA representations sit about 0.01–0.02 AUC above the peptide-only baseline. None is clearly better than the simpler allele-group one-hot of 10.3 (+0.021 over five seeds).
- I-GB has the highest variance (one seed at 0.48, one at 0.58). Its MCC is the lowest of the HLA sets.
- Overall performance is still near chance. The HLA information does not move the class I model out of that range.

