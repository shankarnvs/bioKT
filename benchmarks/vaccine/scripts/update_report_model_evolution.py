"""Add section 4.23 (development of the whole-construct model, v1 to v3) to the benchmark report.

Reads the three model folders under benchmarks/vaccine/structure3d and writes the comparison table and
front views into results/MTBV8_BioKt_Benchmark_Report.docx. The section sits before "5. Remaining steps".

Usage (repository root):
    python benchmarks/vaccine/scripts/update_report_model_evolution.py
"""
import copy

import docx
from docx.oxml.ns import qn
from docx.shared import Inches
from docx.text.paragraph import Paragraph

PATH = "benchmarks/vaccine/results/MTBV8_BioKt_Benchmark_Report.docx"
S3 = "benchmarks/vaccine/structure3d"
doc = docx.Document(PATH)


def find_para(prefix):
    for p in doc.paragraphs:
        if p.text.startswith(prefix):
            return p
    raise SystemExit(f"paragraph not found: {prefix}")


def clone_el(ref, text):
    el = copy.deepcopy(ref._p)
    for child in list(el):
        if child.tag != qn("w:pPr"):
            el.remove(child)
    Paragraph(el, ref._parent).add_run(text)
    return el


REF = {
    "h2": find_para("4.13 IFN-gamma"),
    "body": find_para("On peptides from publications held out of training"),
    "h1": find_para("5. Remaining steps"),
}
TABLE_STYLE = doc.tables[3].style

# Remove any earlier version of section 4.23 so that re-running the script does not duplicate it.
_start = next((p for p in doc.paragraphs if p.text.startswith("4.23 Whole-construct")), None)
if _start is not None:
    _el, _end = _start._p, REF["h1"]._p
    while _el is not _end:
        _nxt = _el.getnext()
        _el.getparent().remove(_el)
        _el = _nxt

anchor = REF["h1"]
new = []


def add(el):
    new.append(el)


def make_table(rows):
    t = doc.add_table(rows=len(rows), cols=len(rows[0]))
    t.style = TABLE_STYLE
    for i, row in enumerate(rows):
        for j, val in enumerate(row):
            t.rows[i].cells[j].paragraphs[0].add_run(val)
    return t._tbl


def add_picture(path, caption):
    p = doc.add_paragraph()
    p.add_run().add_picture(path, width=Inches(3.0))
    new.append(p._p)
    add(clone_el(REF["body"], caption))


add(clone_el(REF["h2"], "4.23 Whole-construct model: development from v1 to v3"))
add(clone_el(
    REF["body"],
    "The whole 933-residue construct was modelled as a C-alpha trace. HBHA and each epitope are placed from "
    "native coordinates. Within each run of residues with pLDDT of 70 or more, all pairwise distances are "
    "restrained. Linkers, PADRE, the His6 tag and low-confidence residues are free, with bond and clash terms only. "
    "Three builds were compared. v1 uses the AlphaFold HBHA (mean pLDDT 69.3). v2 is v1 with the clash weight raised "
    "to 100. v3 uses ESMFold on HBHA alone as the adjuvant domain (mean pLDDT 80.4, against 62.0 for HBHA inside the "
    "full construct). Each build used three random seeds and the best was kept. The model is a C-alpha trace, not a "
    "fold. It shows the layout of confident runs, and the placement of the runs relative to each other is set by the "
    "optimiser, not by data.",
))
add(make_table([
    ["Metric", "v1 (AF HBHA, clash 10, rigid 3)", "v2 (AF HBHA, clash 100, rigid 3)", "v3 (ESMFold HBHA, clash 10, rigid 3)"],
    ["Confident residues (pLDDT >= 70 runs)", "519 (55.6%)", "519 (55.6%)", "581 (62.3%)"],
    ["Non-neighbour CA pairs under 3.8 A", "4 (closest 3.70 A)", "0", "0"],
    ["Run RMSD to native shape, mean / max", "0.071 / 0.743 A", "0.32 / 3.40 A", "0.05 / 0.185 A"],
    ["CA-CA bond, max deviation from 3.8 A", "0.039 A", "0.052 A", "0.036 A"],
    ["Radius of gyration", "51.6 A", "89.4 A", "53.8 A"],
    ["Virtual helix / strand fraction (CA only)", "0.292 / 0.091", "0.288 / 0.091", "0.328 / 0.102"],
    ["Final loss", "20.06", "n/a (refined from a different start)", "17.66"],
]))
add(clone_el(
    REF["body"],
    "v1 reproduces the first build (final loss 20.06 against 19.95), so the procedure is repeatable. v2 removes the four "
    "close contacts, which were between the CTL epitope RVQGDNISVK and the B-cell epitope GQVWEATATVNAIRGS. It does so "
    "by distorting confident runs, and the chain expands to a radius of gyration of 89 A. v3 keeps v2's freedom from "
    "close contacts without that distortion: its runs fit their native shape to 0.05 A on average, and the adjuvant "
    "domain carries the higher ESMFold confidence. The three models are not directly comparable on confidence, because "
    "the adjuvant source differs between v1/v2 and v3.",
))
add(clone_el(
    REF["body"],
    "Two earlier steps are not part of this table. The refinement of v2 with clash and rigid weights both at 100 did not "
    "converge (clash term 382). A from-scratch build with clash and rigid both at 100 also did not converge. The "
    "earlier 6.1 A figure for v2 was a superposition error and is superseded by the 0.32 / 3.40 A value above.",
))
add_picture(f"{S3}/domain_model_v1_af_hbha/construct_domain_model_front.png",
            "Figure 4.23a. v1, AlphaFold HBHA. Blue: HBHA adjuvant; green: epitope in a confident run; grey: free residue.")
add_picture(f"{S3}/domain_model_v2_clash100/construct_domain_model_front.png",
            "Figure 4.23b. v2, clash weight 100. Same colours. Runs are distorted and the chain is expanded.")
add_picture(f"{S3}/domain_model_esmfold_hbha/construct_domain_model_front.png",
            "Figure 4.23c. v3, ESMFold HBHA domain. Same colours. Confident runs keep their native shape.")
add_picture(f"{S3}/domain_model_v1_af_hbha/construct_domain_confidence_front.png",
            "Figure 4.23d. v1 coloured by source pLDDT: blue high, red low; grey has no source value (linker, PADRE, tag).")
add_picture(f"{S3}/domain_model_v2_clash100/construct_domain_confidence_front.png",
            "Figure 4.23e. v2 coloured by source pLDDT. Same scale. The AlphaFold HBHA values are unchanged from v1.")
add_picture(f"{S3}/domain_model_esmfold_hbha/construct_domain_confidence_front.png",
            "Figure 4.23f. v3 coloured by source pLDDT. The HBHA adjuvant uses the ESMFold HBHA values (mean 80.4).")
add(clone_el(
    REF["body"],
    "Figures 4.23a–c show the structures coloured by domain type. Figures 4.23d–f show the same models coloured by "
    "confidence. Blue is high and red is low source pLDDT. The epitope regions in v1 and v2 are mostly blue, with red "
    "regions at the low-confidence epitopes. The HBHA adjuvant is paler in v1 and v2 (mean pLDDT 69) than in v3 (mean 80), so v3 is bluer along the adjuvant. Figure axes are in angstroms. The origin (red cross) is the centroid of each model, so the coordinates are relative, "
    "not absolute. Caveats. The colours show what each residue is in the model, not a prediction confidence. The pLDDT values "
    "are the source values of the native domains. Epitopes are assumed to keep their native conformation when fused, "
    "which is a hypothesis. None of the three models has been validated against experimental structures.",
))

for el in new:
    anchor._p.addprevious(el)

doc.save(PATH)
print("saved", PATH)
