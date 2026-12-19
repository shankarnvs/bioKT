"""Update results/MTBV8_BioKt_Benchmark_Report.docx with the signal-peptide filter, allergenicity and
antigenicity results (2026-12-10). Existing tables and styles are kept; new blocks copy the paragraph
formats of the existing headings, body text and bullets.

Usage (repository root):
    python benchmarks/vaccine/scripts/update_report_signal_allergen_2026_12_10.py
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


def clone_el(ref, text):
    """Deep copy of a paragraph's formatting (pPr and first run formatting) carrying new text."""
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
    "h1": find_para("5. Remaining steps"),
    "file": find_para("benchmarks/vaccine/results/structure/: summary.tsv"),
}
TABLE_STYLE = doc.tables[3].style
# Capture existing tables by index before new tables are inserted, so the indices stay valid.
T23, T24, T25 = doc.tables[23], doc.tables[24], doc.tables[25]
h5_anchor = REF["h1"]


def add_block(elements):
    """Insert the given XML elements in order, just before the '5. Remaining steps' heading."""
    for el in elements:
        h5_anchor._p.addprevious(el)


def make_table(rows):
    t = doc.add_table(rows=len(rows), cols=len(rows[0]))
    t.style = TABLE_STYLE
    for i, row in enumerate(rows):
        for j, val in enumerate(row):
            cell = t.rows[i].cells[j]
            set_para(cell.paragraphs[0], val)
    return t._tbl


def set_row(table, match_col1_prefix, values):
    """Overwrite the cells of the first row whose column 1 starts with match_col1_prefix."""
    for row in table.rows:
        cells = row.cells
        if cells[0].text.strip().startswith(match_col1_prefix) or (
            len(cells) > 1 and cells[1].text.strip().startswith(match_col1_prefix)
        ):
            for cell, val in zip(cells, values):
                if val is not None:
                    set_para(cell.paragraphs[0], val)
            return
    raise SystemExit(f"table row not found: {match_col1_prefix}")


# ---------------------------------------------------------------- 1. Date line
set_para(
    find_para("Date: 2026-11-27"),
    "Date: 2026-11-27; sections 4.11 to 4.15 added 2026-11-28; sections 4.16 to 4.19 and the summary bullets "
    "on IFN-gamma, the hybrid reproduction and the structure predictor added 2026-12-01; antigenicity moved "
    "into scope, and sections 4.20 to 4.22 (3D models, signal-peptide filter, allergenicity) added 2026-12-10. "
    "Source paper: Computational and Structural Biotechnology Journal 21 (2023) 991-1004.",
)

# ---------------------------------------------------------------- 2. Summary bullets
ag_bullet = find_para("Antigenicity: a BioKt proxy model")
set_para(
    ag_bullet,
    "Antigenicity (in scope): the BioKt proxy model has test AUC 0.7563, against 0.7483 for a length-only "
    "baseline, so it adds little as a classifier. It calls 7 of 8 candidates and the construct antigenic "
    "(construct probability 0.9476; paper VaxiJen 0.97). The proxy is not VaxiJen, so the comparison is "
    "qualitative. EspC is the one candidate called non-antigen (0.31). See Section 4.10.",
)
sp_bullet = clone_el(
    ag_bullet,
    "Signal-peptide filter (Section 4.21): an ESM-2 embedding with logistic regression reaches MCC 0.940 "
    "under homology-clustered cross-validation, against 0.602 for the rule-based baseline. The MTBV8 construct "
    "scores p = 0.152, so it has no signal peptide and the filter passes. Of the nine source proteins, LprA, "
    "LppX and Mpt63 are signal-positive, and EspA is negative, which corrects the rule-based false positive.",
)
al_bullet = clone_el(
    ag_bullet,
    "Allergenicity (Section 4.22): the AllerTOP v2 method reproduces at accuracy 0.840 and MCC 0.680 "
    "(paper 0.887 and 0.775). The construct is called non-allergen by that method under both pair orderings. "
    "The BioKt 7-nearest-neighbour model calls it allergen (0.714). Removing the CTL block lowers that score to "
    "0.429 (non-allergen), while removing any single epitope leaves it unchanged.",
)
ag_bullet._p.addnext(sp_bullet)
sp_bullet.addnext(al_bullet)

# ---------------------------------------------------------------- 3. Section 4.10 antigenicity: add construct comparison
ag_body = find_para("Candidate proteins and the construct are scored")
ag_body._p.addnext(
    clone_el(
        ag_body,
        "The construct scores 0.9476 on BioKt's scale (threshold 0.5), against the paper's VaxiJen score of 0.97 "
        "(threshold 0.4). Both call it antigenic. The scales and thresholds differ, so this is a qualitative "
        "agreement, not a numerical match.",
    )
)

# ---------------------------------------------------------------- 4. New sections 4.21 and 4.22 before section 5
new = []

new.append(clone_el(REF["h2"], "4.21 Signal-peptide filter (ESM-2 model)"))
new.append(clone_el(
    REF["body"],
    "The paper removes signal peptides with SignalP 5.0 and TargetP 2.0 before the construct is built. BioKt "
    "has no SignalP. It has a learned detector instead: ESM-2 8M embeddings (mean-pooled over residues 1-35 and "
    "36-70), with L2-regularised logistic regression, trained on 1,898 UniProt reviewed proteins labelled by "
    "annotated signal peptide. The embedding step is a Kotlin port. The model detects signal peptides only; it "
    "does not predict cleavage positions.",
))
new.append(make_table([
    ["Validation", "Sensitivity", "Specificity", "Accuracy", "MCC"],
    ["Random 5-fold, 1,898 proteins", "0.955", "0.980", "0.969", "0.938"],
    ["Organism held out, pooled", "-", "-", "0.970", "0.940"],
    ["Homology-clustered (40% identity), pooled", "0.956", "0.981", "0.970", "0.940"],
    ["Homology-clustered, M. tuberculosis only (150 positives)", "0.833", "0.968", "0.917", "0.823"],
    ["Rule-based von Heijne baseline (reference)", "0.592", "0.955", "0.797", "0.602"],
]))
new.append(clone_el(
    REF["body"],
    "The homology-clustered split is the stricter test. Its pooled result matches the random split, so the model "
    "does not depend on near-identical proteins sitting in both training and test folds. The M. tuberculosis "
    "proteins are the weakest group: 25 of 150 signal peptides are missed. Those 25 are the open item in Section 5.",
))
new.append(make_table([
    ["Protein (UniProt)", "Length", "p(signal)", "Call", "Check"],
    ["EspA (P9WJE1)", "392", "0.007", "no", "Rule-based baseline called it positive; corrected"],
    ["EspC (P9WJD7)", "103", "0.201", "no", "-"],
    ["EsxA (P9WNK7)", "95", "0.051", "no", "-"],
    ["EsxB (P9WNK5)", "100", "0.072", "no", "-"],
    ["HBHA (P9WIP9)", "199", "0.152", "no", "-"],
    ["LppX (P9WK65)", "233", "1.000", "yes", "Annotated signal peptide"],
    ["LprA (P9WK55)", "244", "1.000", "yes", "Annotated signal peptide"],
    ["Mpt63 (P9WIP1)", "159", "1.000", "yes", "Annotated signal peptide"],
    ["PPE18 (L7N675)", "391", "0.731", "yes", "Not yet checked against an annotation"],
    ["MTBV8 construct", "933", "0.152", "no", "Filter passes. Equals HBHA's score, since the construct starts with HBHA"],
]))
new.append(clone_el(
    REF["body"],
    "The filter was run on the 933-residue construct, which passes. The source-protein rows are reference checks "
    "only. The construct contains epitope fragments of these proteins, not the full sequences.",
))

new.append(clone_el(REF["h2"], "4.22 Allergenicity (AllerTOP 2.0 method and BioKt models)"))
new.append(clone_el(
    REF["body"],
    "The paper uses AllerTOP 2.0: E-descriptors, auto-cross-covariance with lag 5, and a 1-nearest-neighbour rule. "
    "BioKt has two models. (a) A UniProt-trained model with autocorrelation features and a 7-nearest-neighbour "
    "vote, with 5-fold cross-validated AUC 0.926 on 983 proteins. (b) A reimplementation of the AllerTOP 2.0 method, "
    "trained on the paper's dataset: 2,389 allergens and 2,361 non-allergens after two label conflicts were removed. "
    "The reimplementation is not validated against AllerTOP itself.",
))
new.append(make_table([
    ["Variant (10-fold CV, paper's dataset)", "Accuracy", "Sensitivity", "Specificity", "MCC"],
    ["Paper (Table 2)", "0.887", "0.867", "0.907", "0.775"],
    ["BioKt, unordered cross-pairs, raw", "0.806", "0.826", "0.785", "0.612"],
    ["BioKt, unordered cross-pairs, z-scored", "0.802", "0.830", "0.773", "0.605"],
    ["BioKt, ordered cross-pairs, raw", "0.840", "0.851", "0.828", "0.680"],
    ["BioKt, ordered cross-pairs, z-scored", "0.835", "0.843", "0.828", "0.671"],
]))
new.append(clone_el(
    REF["body"],
    "Five fold seeds give accuracy 0.836 to 0.840, so the fold split does not explain the gap to the paper. Training "
    "size partly does: 50%, 75% and 100% of the data give 0.806, 0.820 and 0.840. The paper's extra data cannot "
    "close a 4.7-point gap on its own, so the remaining difference is unexplained.",
))
new.append(make_table([
    ["Protein", "UniProt 7-NN p(allergen)", "AllerTOP method, unordered", "AllerTOP method, ordered"],
    ["EspC", "0.714 (allergen)", "allergen", "non-allergen"],
    ["LprA", "0.571 (allergen)", "non-allergen", "allergen"],
    ["MTBV8 construct", "0.714 (allergen)", "non-allergen", "non-allergen"],
]))
new.append(clone_el(
    REF["body"],
    "The paper calls EspC and LprA allergens. Each AllerTOP variant matches one of them and misses the other, so "
    "neither variant reproduces both calls. The construct is non-allergen under both variants of the method, and "
    "allergen under the UniProt 7-NN model. The models disagree, so the construct's allergenicity is not settled "
    "by this analysis.",
))
new.append(clone_el(
    REF["body"],
    "Construct driver check (7-NN model). The score is a 7-neighbour vote, so it moves in steps of 1/7. Deleting "
    "any single one of the 41 epitopes leaves the call unchanged. Deleting the HTL block raises the score to 0.857. "
    "Deleting the CTL block lowers it to 0.429 (non-allergen). The CTL block alone scores 0.286 (non-allergen), the "
    "HTL block alone 0.857 (allergen), and the B-cell block alone 0.571 (allergen). The CTL block therefore drives "
    "the call at block level. This corrects the earlier status wording that no single segment drives it. "
    "The EspC and LprA epitope hypothesis is not supported by this check.",
))
new.append(clone_el(
    REF["body"],
    "Caveat: these are neighbour-vote scores from a model trained on UniProt labels. Neither the 7-NN model nor the "
    "AllerTOP reimplementation has been checked against wet-lab allergen data or against AllerTOP's own output.",
))

add_block(new)

# ---------------------------------------------------------------- 5. Section 5 status paragraph
set_para(
    find_para("Antigenicity as VaxiJen, the construct's 3D structure"),
    "Antigenicity is in scope: the BioKt proxy agrees qualitatively with the paper, with the construct called "
    "antigenic (Section 4.10). The VaxiJen score itself was not built. The signal-peptide filter has been run and "
    "passes the construct (Section 4.21). Allergenicity is partly reproduced: the AllerTOP method reaches 0.840 "
    "accuracy against the paper's 0.887, and the construct's call depends on the model (Section 4.22). The "
    "construct has an ESMFold model only, which is low confidence for most of its length (Section 4.20). Docking to "
    "TLR4 is still not built.",
)

# ---------------------------------------------------------------- 6. Tables that list the status
# Table 23: remaining steps (antigenicity row)
t23 = T23
set_row(
    t23,
    "Antigenicity (VaxiJen 2.0",
    [
        "Antigenicity (VaxiJen 2.0; paper 0.97)",
        "Proxy model built and in scope; qualitatively agrees (Section 4.10). VaxiJen not built",
        "VaxiJen's trained parameters are not available offline. The proxy uses IEDB-derived labels",
        "None for this report. A VaxiJen-equivalent model would need a labelled antigen set",
    ],
)

# Table 24: steps not reproduced
t24 = T24
set_row(
    t24,
    "Antigenicity as VaxiJen 2.0",
    [
        "Antigenicity as VaxiJen 2.0 (paper reports 0.97 for MTBV8)",
        "Not built. Proxy in Section 4.10: construct 0.9476 (BioKt scale)",
    ],
)
set_row(
    t24,
    "Allergenicity (AllerTOP 2.0)",
    [
        "Allergenicity (AllerTOP 2.0)",
        "Partly reproduced: method accuracy 0.840 vs paper 0.887 (Section 4.22)",
    ],
)
set_row(
    t24,
    "Signal peptide removal (SignalP",
    [
        "Signal-peptide filter (SignalP 5.0, TargetP 2.0)",
        "ESM-2 model, MCC 0.940 homology CV; construct passes (Section 4.21). SignalP not reproduced",
    ],
)

# Table 25: full metrics table, out-of-scope rows that are now in scope
t25 = T25
set_row(
    t25,
    "Allergenicity (AllerTOP 2.0)",
    [
        "3.5 allergenicity",
        "Allergenicity (AllerTOP 2.0)",
        "reported",
        "method accuracy 0.840 (MCC 0.680); 7-NN construct p 0.714",
        "partial",
        "Section 4.22. The construct call depends on the model",
    ],
)
set_row(
    t25,
    "Signal peptide removal (SignalP",
    [
        "3.1 signal peptide",
        "Signal-peptide filter (SignalP 5.0, TargetP 2.0)",
        "reported",
        "ESM-2 model, homology CV MCC 0.940; construct p 0.152 (no signal)",
        "partial",
        "Section 4.21. Learned detector, not SignalP; no cleavage prediction",
    ],
)
set_row(
    t25,
    "Antigenicity as VaxiJen 2.0 defines it",
    [
        "3.4 antigenicity (VaxiJen)",
        "MTBV8 construct, VaxiJen 2.0 scale",
        "0.97 (threshold 0.4)",
        "not built; proxy construct 0.9476 (threshold 0.5)",
        "not_reproduced",
        "VaxiJen parameters unavailable offline; proxy comparison in the 3.4 row above",
    ],
)

# ---------------------------------------------------------------- 7. Files list
file_ref = REF["file"]
last_file = find_para("biokt/modeling/TemplateModeling.kt")
last_file._p.addnext(clone_el(
    file_ref,
    "benchmarks/vaccine/scripts/update_report_signal_allergen_2026_12_10.py: this update script; "
    "results/signalpeptide/homology40/ and vaccine_esm_signal_scores.tsv (Section 4.21); "
    "results/allergenicity/allertop_cv_metrics.tsv, allertop_variants.tsv, allergenicity_scores.tsv, "
    "construct_drivers/driver_summary.tsv (Section 4.22)",
))

doc.save(PATH)
print("saved", PATH)
