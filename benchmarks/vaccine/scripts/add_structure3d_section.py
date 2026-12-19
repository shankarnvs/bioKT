"""Add Section 4.20 (3D models of the construct) to results/MTBV8_BioKt_Benchmark_Report.docx.

Inserts, before "5. Remaining steps": a heading, the unfolded (coarse Cα) model image, the folded (ESMFold)
model image, a metrics table, and caveats. Skips if Section 4.20 already exists, so it is safe to rerun.

Usage (repository root):
    python benchmarks/vaccine/scripts/add_structure3d_section.py
"""
import copy
from pathlib import Path

import docx
from docx.oxml.ns import qn
from docx.shared import Inches
from docx.text.paragraph import Paragraph

PATH = "benchmarks/vaccine/results/MTBV8_BioKt_Benchmark_Report.docx"
FIG = Path("benchmarks/vaccine/structure3d")
doc = docx.Document(PATH)


def find_para(prefix):
    for p in doc.paragraphs:
        if p.text.startswith(prefix):
            return p
    raise SystemExit(f"paragraph not found: {prefix}")


if any(p.text.startswith("4.20 ") for p in doc.paragraphs):
    raise SystemExit("Section 4.20 already present; nothing changed.")

REF = {
    "h2": find_para("4.19 Sequence-to-structure predictor"),
    "body": find_para("On peptides from publications held out of training"),
    "h5": find_para("5. Remaining steps"),
}
TABLE_STYLE = doc.tables[3].style
h5 = REF["h5"]


def clone_para(ref, text):
    el = copy.deepcopy(ref._p)
    for child in list(el):
        if child.tag != qn("w:pPr"):
            el.remove(child)
    newp = Paragraph(el, ref._parent)
    newp.add_run(text)
    return el


def add_text(kind, text):
    h5._p.addprevious(clone_para(REF[kind], text))


def add_image(path, caption):
    p = doc.add_paragraph()
    p.add_run().add_picture(str(path), width=Inches(6.2))
    h5._p.addprevious(p._p)
    add_text("body", caption)


def add_table(rows):
    tbl = doc.add_table(rows=len(rows), cols=len(rows[0]))
    tbl.style = TABLE_STYLE
    for i, row in enumerate(rows):
        for j, val in enumerate(row):
            tbl.rows[i].cells[j].text = str(val)
    h5._p.addprevious(tbl._tbl)


add_text("h2", "4.20 3D models of the MTBV8 construct")
add_text("body", (
    "Two 3D models of the 933-residue construct. Neither is validated against a reference structure. "
    "Both are built from the MTBV8 FASTA (benchmarks/vaccine/results/MTBV8_construct.fasta)."))

add_text("body", "Unfolded model (coarse Cα trace, BioKt restraints). Figure 4.20a:")
add_image(FIG / "construct_ca_model.png", (
    "Figure 4.20a. Coarse Cα model built from the BioKt seq2struct predictions (secondary structure and contact "
    "number) by gradient descent on bond, clash, helix, strand and contact restraints. Colours show the predicted "
    "secondary structure: red helix, blue strand, grey coil. Green triangle: N-terminus; black square: C-terminus. "
    "This is not a fold."))

add_text("body", "Folded model (ESMFold, CPU). Figure 4.20b:")
add_image(FIG / "construct_esmfold_plddt.png", (
    "Figure 4.20b. ESMFold model of the full construct, coloured by pLDDT: dark and light blue at 70 or above, "
    "yellow 50 to 70, orange below 50. Only the HBHA adjuvant region is moderately confident."))

add_table([
    ["Measure", "Unfolded (coarse Cα)", "Folded (ESMFold)"],
    ["Residues / Cα atoms", "933 / 933", "933 / 933"],
    ["Mean confidence or fit", "SS agreement with prediction 61.5%", "Mean pLDDT 30.0"],
    ["HBHA adjuvant, residues 1-199", "—", "Mean pLDDT 62.0; 25% at 70 or above"],
    ["Linker, PADRE and epitope regions, 200-933", "—", "Mean pLDDT 21-22; none at 70 or above"],
    ["Cα-Cα bond length", "3.80 Å mean, 0.036 Å max deviation", "—"],
    ["Close non-neighbour Cα pairs (under 3.8 Å)", "14", "—"],
    ["Radius of gyration", "58 Å", "—"],
    ["Runtime", "seconds (optimizer, 3 seeds)", "load 183 s; prediction 29,358 s on CPU"],
])
add_text("body", (
    "Caveats. The unfolded model is a restraint-based trace, not a fold. The folded model has low confidence for "
    "most of the construct, which fits a chain of short epitopes joined by GPGPG and similar linkers. Neither model "
    "supports the paper's docking, molecular dynamics or validation steps. The ESMFold run used a locally patched "
    "copy of OpenFold (see benchmarks/vaccine/structure3d/restart.md)."))

doc.save(PATH)
print("added Section 4.20 to", PATH)
