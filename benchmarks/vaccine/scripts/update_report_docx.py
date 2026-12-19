"""Update results/MTBV8_BioKt_Benchmark_Report.docx in place with the IFN-gamma v2, hybrid reproduction and
sequence-to-structure sections. Existing tables and styles are kept; new blocks copy the paragraph formats
of the existing headings, body text and bullets.

Usage (repository root):
    python benchmarks/vaccine/scripts/update_report_docx.py
"""
import copy
import docx
from docx.oxml.ns import qn
from docx.text.paragraph import Paragraph

PATH = "benchmarks/vaccine/results/MTBV8_BioKt_Benchmark_Report.docx"
doc = docx.Document(PATH)


def find_para(prefix):
    for p in doc.paragraphs:
        if p.text.startswith(prefix):
            return p
    raise SystemExit(f"paragraph not found: {prefix}")


def set_para(p, text):
    runs = p.runs
    if not runs:
        p.add_run(text)
        return
    runs[0].text = text
    for r in runs[1:]:
        r.text = ""


def set_cell(cell, text):
    set_para(cell.paragraphs[0], text)


def clone_para(ref, text):
    el = copy.deepcopy(ref._p)
    for child in list(el):
        if child.tag != qn("w:pPr"):
            el.remove(child)
    newp = Paragraph(el, ref._parent)
    newp.add_run(text)
    return el


REF = {
    "h2": find_para("4.13 IFN-gamma"),
    "body": find_para("On peptides from publications held out of training"),
    "bullet": find_para("Antigenicity: a BioKt proxy model"),
    "h5": find_para("5. Remaining steps"),
    "file": find_para("benchmarks/vaccine/results/structure/: summary.tsv"),
    "caveat": find_para("The B-cell result rests on 10 epitopes"),
}
TABLE_STYLE = doc.tables[3].style

# 1. Date line
set_para(find_para("Date: 2026-11-27"),
         "Date: 2026-11-27; sections 4.11 to 4.15 added 2026-11-28; sections 4.16 to 4.19 and the summary bullets "
         "on IFN-gamma, the hybrid reproduction and the structure predictor added 2026-12-01. Source paper: "
         "Computational and Structural Biotechnology Journal 21 (2023) 991-1004.")

# 2. Summary bullets
set_para(find_para("IFNepitope-style model: a negative result."),
         "IFN-gamma model (v1): a negative result. Length confounded the v1 labels (length-only AUC 0.31). The v2 "
         "rebuild (Sections 4.16 and 4.17) is also at chance: best publication-holdout AUC 0.545 (RBF SVM), external "
         "IFNepitope AUC 0.495 raw and 0.521 length-matched.")
anchor = find_para("MHC class II (HLA-DRB1): held-out AUC")
for text in [
    "Hybrid IFNepitope reproduction (Section 4.18): the paper's accuracy of 82.10% and MCC of 0.62 are not "
    "reproduced. The best reproduction reaches 77.8% and MCC 0.50. Motifs mined inside training folds add nothing.",
    "Sequence-to-structure predictor (Section 4.19): trained on the AlphaFold proteome models; results pending.",
]:
    el = clone_para(REF["bullet"], text)
    anchor._p.addnext(el)
    anchor = Paragraph(el, anchor._parent)

# 3. Section 4.13 heading and body
set_para(REF["h2"], "4.13 IFN-gamma epitope model, v1 (superseded by Sections 4.16 and 4.17)")
set_para(find_para("On peptides from publications held out of training"),
         "On peptides from publications held out of training, the v1 logistic model is at chance (AUC 0.4678), and "
         "length alone gives AUC 0.3115, below chance. The v1 labels had length confounding, so this result does not "
         "stand on its own; Section 4.17 gives the length-matched rebuild.")

# 4. New sections before "5. Remaining steps"
h5 = REF["h5"]


def add_block(kind, text=None, rows=None):
    if kind == "table":
        tbl = doc.add_table(rows=len(rows), cols=len(rows[0]))
        tbl.style = TABLE_STYLE
        for i, row in enumerate(rows):
            for j, val in enumerate(row):
                tbl.rows[i].cells[j].text = str(val)
        h5._p.addprevious(tbl._tbl)
        return
    ref = {"h2": REF["h2"], "body": REF["body"], "bullet": REF["bullet"]}[kind]
    h5._p.addprevious(clone_para(ref, text))


add_block("h2", text="4.16 IFN-gamma dataset v2 (rebuilt from IEDB)")
add_block("body", text=(
    "Source: IEDB T-cell export tcell_full_v3 (current release), human IFN-gamma assays with linear peptides. The "
    "rebuild keeps allele-level HLA restrictions only, takes the source protein from the epitope record, collapses "
    "identical peptides per publication, removes overlapping library peptides, and resolves conflicting labels by "
    "majority over publications. Ties go to the mean response strength of the positive publications. Response "
    "strength is kept on a 0 to 1 scale: Negative 0, Positive-Low 0.25, Positive 0.5, Positive-Intermediate 0.75, "
    "Positive-High 1.0 (an assumed mapping)."))
add_block("table", rows=[
    ["Step", "Before", "After"],
    ["Human linear IFN-gamma rows", "218,866", "218,866"],
    ["1. Allele-level HLA restriction", "218,866", "56,127"],
    ["2. PMID, source protein and start present", "56,127", "27,193"],
    ["3. Identical peptides collapsed, overlapping library peptides removed", "27,193", "12,764"],
    ["4. Peptides after conflict resolution", "12,764 rows", "9,872 peptides"],
])
add_block("body", text=(
    "Result: 9,872 peptides, 6,464 positive and 3,408 negative before length matching. 412 peptides had conflicting "
    "labels (167 resolved by majority, 245 by the tie rule). Length is matched within each split of the models "
    "(Section 4.17), because matching only the full set left the test split separable by length (AUC 0.37)."))

add_block("h2", text="4.17 Models on the v2 data")
add_block("body", text=(
    "Split: publication holdout, with about 20% of peptides in test. Training peptides that share a 9-mer with a test "
    "peptide are removed. This is an internal test. The external test on the IFNepitope set is the last group of rows "
    "in the table."))
add_block("table", rows=[
    ["Model", "Test AUC", "Accuracy", "MCC", "Note"],
    ["Logistic regression", "0.528", "0.509", "0.018", "1,246 test peptides"],
    ["Logistic regression, learning curve", "0.51 to 0.52", "—", "—", "25% to 100% of training, 5 seeds"],
    ["SVM, linear", "0.537", "0.523", "0.045", "5,984 peptides in total"],
    ["SVM, RBF", "0.545", "0.527", "0.055", "5,984 peptides in total"],
    ["Attention transformer", "0.517 (mean)", "~0.52", "~0.03", "3 seeds, range 0.497 to 0.538"],
    ["Residual 1D CNN", "0.534 (mean)", "~0.52", "~0.04", "3 seeds, range 0.515 to 0.547"],
    ["Length-only baseline", "0.500", "—", "—", "after length matching"],
    ["Logistic, external IFNepitope (raw)", "0.495", "0.502", "−0.01", "10,328 peptides; 587 shared with v2 removed"],
    ["Logistic, external IFNepitope (length-matched)", "0.521", "0.512", "0.02", "4,366 peptides"],
])
add_block("body", text=(
    "No model reaches a usable AUC on either test. The external test uses the IFNepitope main set (MHC class II, about "
    "a 2013 IEDB snapshot), a different curation of IEDB rather than an independent assay set."))

add_block("h2", text="4.18 IFNepitope hybrid model: reproduction")
add_block("body", text=(
    "The paper's 15-mer IFN-gamma step uses the IFNepitope server, a hybrid of MERCI motifs and an SVM. Its evaluation "
    "is five-fold cross-validation on the main dataset with random folds, and there is no independent test set. We "
    "reran the SVM (RBF, amino-acid and dipeptide composition with length) and a MERCI-style motif step on the same "
    "data and folds. MERCI itself was not available, so the class schemes, motif length and 100-motif cap are "
    "approximations."))
add_block("table", rows=[
    ["Variant", "Accuracy", "MCC", "Sensitivity", "Specificity", "Peptides covered by motifs"],
    ["SVM only", "0.770", "0.473", "0.445", "0.945", "0"],
    ["Hybrid, leak-free (motifs mined in training folds)", "0.765", "0.461", "0.435", "0.943", "2,146"],
    ["Hybrid, paper-style (motifs mined on full set)", "0.778", "0.495", "0.460", "0.950", "2,163"],
    ["Paper (reported)", "0.821", "0.620", "—", "—", "—"],
])
add_block("body", text=(
    "The paper's headline accuracy and MCC are not reproduced. Motifs add nothing when mined inside the training folds. "
    "When mined on the full set they add about one point, which fits test peptides feeding the motifs. The paper also "
    "reports the SVM alone at MCC 0.33 (residue composition) to 0.54 (dipeptide with length); our SVM on random folds "
    "gave MCC 0.35 (linear) and 0.47 (RBF), close to that range. The gap to 0.62 is probably the motif approximation "
    "and the SVM kernel and feature choices, neither tested separately. The paper counts the 667 peptides with both "
    "labels as positive; Section 4.16 resolves them by majority instead."))

add_block("h2", text="4.19 Sequence-to-structure predictor (in progress)")
add_block("body", text=(
    "Built from the AlphaFold v6 models of the M. tuberculosis H37Rv proteome (3,991 models, extracted from the "
    "archive). The training set has 2,915 proteins, validation 364 and test 365. The nine vaccine components are a "
    "separate test set of 9 proteins and 1,916 residues, never used in training. Proteins over 600 residues (335) or "
    "under 30 (3) were skipped. Targets are per-residue secondary structure (helix, strand, coil) from Cα "
    "pseudo-torsions, an approximation of DSSP, and per-residue contact number. Residues with pLDDT below 70 are "
    "masked. Results are pending the training run; they will appear in results/structure/seq2struct_eval.tsv and "
    "here. The AlphaFold models are predictions, so the predictor learns to reproduce their geometry; it is not "
    "validated against experimental structures."))

# 5. Remaining-steps paragraph
set_para(find_para("Antigenicity as VaxiJen, the construct"),
         "Antigenicity as VaxiJen, the construct's 3D structure and docking were not built in the form the paper uses. "
         "The AlphaFold archive is now extracted (Section 4.19), so a sequence-to-structure predictor is in training. It "
         "is not yet validated, and docking to TLR4 is still not built.")

# 6. Status tables
t17 = [t for t in doc.tables if t.rows[0].cells[0].text.startswith("Step (paper tool)") and len(t.columns) == 4][0]
for row in t17.rows[1:]:
    if row.cells[0].text.startswith("Structure of the 933"):
        set_cell(row.cells[1], "Partly built: component models analysed (Section 4.11); sequence-to-structure predictor "
                               "in training (Section 4.19)")
t18 = [t for t in doc.tables if t.rows[0].cells[0].text.startswith("Step (paper tool)") and len(t.columns) == 2][0]
for row in t18.rows[1:]:
    if row.cells[0].text.startswith("IFN-gamma"):
        set_cell(row.cells[1], "82.10% accuracy, MCC 0.62 (paper). BioKt reproduction: 77.8%, MCC 0.50 (Section 4.18)")

# 7. Caveat and files
anchor = find_para("The B-cell result rests on 10 epitopes")
el = clone_para(REF["caveat"], "The IFN-gamma tests are internal (publication holdout), plus one external set (IFNepitope, "
                               "MHC class II, about a 2013 snapshot). A newer IEDB export was not available: the current "
                               "release is byte-identical to the local copy. The hybrid model is an approximate "
                               "reproduction (Section 4.18).")
anchor._p.addnext(el)

anchor = find_para("benchmarks/vaccine/results/structure/: summary.tsv")
for text in [
    "benchmarks/vaccine/scripts/extract_ifng_rows_v2.py, build_ifng_dataset_v2.py, train_ifng_v2.py, "
    "learning_curve_ifng_v2.py, external_test_ifnepitope.py, svm_ifnepitope_check.py, nn_ifng_check.py, "
    "reproduce_ifnepitope_hybrid.py: IFN-gamma v2 pipeline and checks (Sections 4.16 to 4.18)",
    "benchmarks/vaccine/results/ifng/RESULTS.md: summary table of all IFN-gamma models; ifng/v2/, svm_check.tsv, "
    "nn_check.tsv, hybrid_reproduction.tsv, external_ifnepitope_eval.tsv",
    "benchmarks/vaccine/data/external/ifnepitope/: IFNepitope main set (downloaded, git-ignored)",
    "benchmarks/vaccine/scripts/prepare_structure_dataset.py, train_sequence_to_structure.py: sequence-to-structure "
    "pipeline (Section 4.19); results/structure/dataset_summary.tsv, seq2struct_eval.tsv (pending)",
]:
    el = clone_para(REF["file"], text)
    anchor._p.addnext(el)
    anchor = Paragraph(el, anchor._parent)

doc.save(PATH)
print("saved", PATH)
