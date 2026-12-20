# Data, weights and external resources

Written for: a student who wants to run a benchmark, retrain a model, or cite the origin of a dataset.

## Policy: what this repository contains

The repository holds **code, scripts, documentation, small parameter files that the library loads, and small
fixtures that the tests and benchmarks need**. Each file is under 1 MB, and most are far smaller.

It does **not** hold:

- Downloaded datasets (IEDB exports, Zenodo, UniProt bulk downloads, AlphaFold archives).
- Model weights over 1 MB, including the ESM-2 and sequence-to-structure weights and all ESMFold weights.
- Generated results, figures, reports and logs. The exception is the 3D structures from the MTBV8 structure work
  (each under 1 MB). They are in `benchmarks/vaccine/structure3d/` so that the structure model can be inspected
  without running ESMFold. Docking outputs are included as logs only.
- Build output (`build/`, `biokt/bin/`).

**Clarification: models and datasets are built, not supplied.** The datasets and the large trained models are not in
the repository. You download each dataset from its source, then run the script that builds the model. Section 3
and [ML model history §4](ml-model-history.md#4-how-to-rebuild-each-model) list the steps. The small parameter files in
section 1 are included because the library loads them at run time. Retraining regenerates them, and the parity tests
must pass after you do.

Everything listed below can be obtained or regenerated. The instructions name the script that uses each item.

## 1. Files that are in the repository

| Item | Location | Used by |
|---|---|---|
| Runtime parameters: membrane model, MHC PSSMs, antigenicity model, IFN-gamma weights, promoter weights, SS weights | `biokt/membrane-model.tsv`, `biokt/mhc/`, `biokt/antigenicity/`, `biokt/immunology/`, `biokt/promoter/`, `biokt/structure/ss-weights.txt` | Loaded by the library at runtime |
| Biopython licence for derived tables | `biokt/BIOPYTHON-LICENSE` | Attribution |
| Test fixtures (under 50 KB each) | `biokt/src/test/resources/` | Unit and parity tests |
| Rice annotation fixtures (synthetic VCF, GFF3, expected labels) | `benchmarks/rice-annotation/` | Rice benchmark |
| Vaccine benchmark inputs: 41 epitopes from the paper, nine UniProt FASTA sequences (CC BY 4.0) | `benchmarks/vaccine/data/paper_table2_epitopes.tsv`, `benchmarks/vaccine/data/uniprot/` | MTBV8 benchmark |
| AllerTOP E-descriptor table | `benchmarks/vaccine/data/allergen/e_descriptors_allertop.tsv` | Allergenicity |
| Gradle wrapper JAR | `biokt/gradle/wrapper/gradle-wrapper.jar` | `gradlew` |
| MTBV8 3D structures: ESMFold construct model, Cα trace, AlphaFold domain model, with summary tables and renders | `benchmarks/vaccine/structure3d/construct_esmfold.pdb`, `construct_ca_model.pdb`, `domain_model/`, `construct_esmfold_summary.tsv`, `construct_esmfold_plddt_front.png` | Structure review. These are outputs, not inputs, and they are not validated (see [vaccine benchmark §3.13](vaccine-benchmark.md)). |

## 2. External datasets (not in the repository)

| Dataset | What it is | Where to get it | Used by | Size | Licence / terms |
|---|---|---|---|---|---|
| IEDB MHC ligand full export | MHC binding and elution records | IEDB (iedb.org), "MHC ligand" full export. The file is a zip containing a very large CSV. | `extract_iedb_mhc1.py`, `extract_iedb_mhc2.py`, `extract_iedb_positive_peptides.py`, `train_mhc1_pssm.py`, `train_mhc2_pssm.py`, `train_antigenicity.py` | About 331 MB zip; the inner CSV is over 10 GB. The scripts stream from the zip and never unpack it. | IEDB terms; cite the IEDB paper |
| IEDB T-cell full export (`tcell_full_v3.zip`) | T-cell assays including IFN-gamma | IEDB, T-cell full export | `extract_iedb_ifng.py`, `extract_ifng_rows_v2.py`, `clean_ifng_library.py`, `build_ifng_dataset_v2.py` | Several GB; streamed | IEDB terms |
| IFNepitope main set | IFN-gamma peptide sets (about 2013 snapshot) | Raghava lab, https://webs.iiitd.edu.in/raghava/ifnepitope/dataset.php | `external_test_ifnepitope.py`, `reproduce_ifnepitope_hybrid.py`, `svm_ifnepitope_check.py` | Small | Check the site's terms |
| Calis 2013 class I supplements | Immunogenicity data | Not obtained. PLoS and PMC returned HTML, not the spreadsheets. | Not used | - | - |
| Vaishnav et al. 2022, yeast promoter expression | Measured expression of 110-nt yeast promoters, defined and complex media | Zenodo record 4436477 | `promoter/build_model.py`, `promoter/audit.py`, `promoter/benchmark_random.py` | Several MB (CSV) | CC BY 4.0 |
| UniProt (reviewed entries) | Protein sequences and annotations | rest.uniprot.org, query strings in `benchmarks/ml/README.md` | `benchmarks/ml/*`, `benchmarks/vaccine/*` | Varies | CC BY 4.0 |
| UniProt proteome UP000001584 (*M. tuberculosis* H37Rv) | Whole proteome | UniProt | Antigenicity training pool | Small FASTA | CC BY 4.0 |
| AlphaFold DB, v6 archive for H37Rv | Predicted structures | `https://ftp.ebi.ac.uk/pub/databases/alphafold/v6/UP000001584_83332_MYCTU_v6.tar` (449 MB). Scripted downloads from `alphafold.ebi.ac.uk/files/` return HTTP 403, so use the FTP URL. | `prepare_structure_dataset.py`, `build_structure_library.py`, `train_ss.py`, `epitope_af_confidence.py` | 449 MB tar | CC BY 4.0 |
| AlphaFold human TLR4 (O00206) | Predicted receptor structure | AlphaFold DB | `dock_v4_tlr4.py` | Small | CC BY 4.0 |
| PDB 3FXI (MD-2 / TLR4 crystal complex) | Experimental structure | RCSB PDB, https://files.rcsb.org/view/3FXI.pdb | `dock_control_md2.py`, `dock_v4_tlr4.py` | About 1.1 MB | PDB data is CC0 |
| PDB 1CRN (crambin) | Test structure | RCSB PDB | Tests (a copy is included in `src/test/resources/`) | 50 KB | CC0 |
| IPD-IMGT/HLA `hla_prot.fasta` | HLA protein sequences (the "Latest" release, downloaded 2026-12-02) | IPD-IMGT/HLA database, ANHIG/IMGTHLA | `train_ifng_class1_hla2.py --hla-fasta` | Small | Check IPD-IMGT/HLA terms |
| Allergen training data (`data/allergen/training.tsv` and the negative FASTA sets) | Allergen and non-allergen proteins for AllerTOP-style k-NN | **Not in the repository, and its provenance is not recorded in it.** Find the original AllerTOP v2 training data and cite it before use. | `allergenicity` package, `allergen_construct_drivers.py` | Tens of MB | Check the original source |
| Rice references and variant data | Genome, annotation, VCF | Rice Genome Annotation Project (rice.uga.edu), RAP-DB (rapdb.dna.affrc.go.jp), IRRI (www.irri.org) | Rice tutorial and performance benchmark | Large | Check each source's terms |

## 3. Model weights not in the repository

| File | Size | How to regenerate or obtain | Notes |
|---|---|---|---|
| `biokt/structure/weights/esm2_t6_8m.bin` | about 30 MB | `benchmarks/vaccine/scripts/export_esm_to_biokt.py`, from `facebook/esm2_t6_8M_UR50D` on Hugging Face | Needed by `Esm2Encoder`, `Seq2StructNetwork`, signal-peptide and structure code |
| `biokt/structure/weights/seq2struct_esm_cnn_bilstm.bin` | about 4 MB | Train with `train_sequence_to_structure_esm.py` (needs the AlphaFold archive and `compute_esm_residue_embeddings.py`), then export with `export_esm_to_biokt.py` | Needed by `Seq2StructNetwork` |
| ESMFold weights (`esmfold_3B_v1.pt`, `esm2_t36_3B_UR50D.pt`, contact regression) | about 8.45 GB total | Downloads from `dl.fbaipublicfiles.com/fair-esm/` using the steps in [ESMFOLD_DOWNLOAD.md](../benchmarks/vaccine/structure3d/ESMFOLD_DOWNLOAD.md) | Used only by `predict_esmfold.py`. Never commit them. |
| Trained IFN-gamma, MHC and antigenicity models at full size | Small | Already in the repository as text | Retrain with the scripts if you change the data |

The library code can run without the two `.bin` files only if you do not call the ESM or seq2struct predictors.

## 4. What each task needs

| Task | Needs from outside the repository |
|---|---|
| Build the library and run its tests | Nothing beyond JDK 17 and the Gradle wrapper (internet for the first build) |
| Use the membrane, MHC, antigenicity, IFN-gamma or promoter predictors | Nothing (weights are in the repository) |
| Use the ESM signal-peptide or seq2struct predictors | `esm2_t6_8m.bin` and `seq2struct_esm_cnn_bilstm.bin` (section 3) |
| Rerun the rice annotation benchmark | Nothing (fixtures are in the repository) |
| Rerun the promoter model | Vaishnav 2022 data (Zenodo) |
| Rerun the MHC or IFN-gamma training | IEDB exports |
| Rerun the MTBV8 benchmark driver | Nothing beyond the repository for the core metrics; epitope and UniProt inputs are included |
| Rerun the MTBV8 structure work | AlphaFold v6 archive, ESMFold weights (optional), PDB 3FXI |
| Rerun allergenicity | The AllerTOP training data (see the table: not in the repository) |

## 5. Keeping your own data out of git

- Put datasets in a folder named `data/` in your fork and add it to `.gitignore`.
- Record the download date, URL, and file checksum in a README beside the data.
- Do not commit files over about 1 MB. If a result must be shared, commit its summary table, not the raw output.
- Before sharing a project, check the history for large files (`git rev-list --objects --all`).
