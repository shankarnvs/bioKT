"""Record the sequence-to-structure results in the benchmark report (section 4.19 and the status lines).

Reads results/structure/seq2struct_eval.tsv and writes the numbers into the docx.
Usage (repository root):
    python benchmarks/vaccine/scripts/finish_report_structure.py
"""
import csv
import docx
from docx.text.paragraph import Paragraph

PATH = "benchmarks/vaccine/results/MTBV8_BioKt_Benchmark_Report.docx"
EVAL = "benchmarks/vaccine/results/structure/seq2struct_eval.tsv"

with open(EVAL, encoding="utf-8") as f:
    ev = {r["split"]: r for r in csv.DictReader(f, delimiter="\t")}
test, vac = ev["test"], ev["test_vaccine"]

doc = docx.Document(PATH)


def find_para(prefix):
    for p in doc.paragraphs:
        if p.text.startswith(prefix):
            return p
    raise SystemExit(f"paragraph not found: {prefix}")


def set_para(p, text):
    if not p.runs:
        p.add_run(text)
        return
    p.runs[0].text = text
    for r in p.runs[1:]:
        r.text = ""


body = find_para("Built from the AlphaFold v6 models")
set_para(body, (
    "Built from the AlphaFold v6 models of the M. tuberculosis H37Rv proteome (3,991 models, extracted from the archive). "
    "Training set: 2,915 proteins; validation 364; test 365. The nine vaccine components are a separate test set (9 "
    "proteins, 1,916 residues), never used in training. Proteins over 600 residues (335) or under 30 (3) were skipped. "
    "Targets: per-residue secondary structure (helix, strand, coil) from Cα pseudo-torsions, an approximation of DSSP, "
    "and per-residue contact number. Residues with pLDDT below 70 are masked. Model: transformer encoder, 3 layers, "
    "12 epochs; the best epoch was chosen on the validation split."))

result = find_para("Sequence-to-structure predictor (Section 4.19)")
set_para(result, (
    f"Sequence-to-structure predictor (Section 4.19): secondary-structure Q3 {float(test['q3']):.3f} on the held-out test "
    f"proteins against {float(test['residue_identity_baseline_q3']):.3f} for residue identity alone. On the nine vaccine "
    f"components Q3 is {float(vac['q3']):.3f} against {float(vac['residue_identity_baseline_q3']):.3f}. Contact-number "
    f"correlation is {float(test['contact_number_corr']):.2f}. The gain over residue identity is small."))

heading = find_para("4.19 Sequence-to-structure predictor (in progress)")
set_para(heading, "4.19 Sequence-to-structure predictor")

table_rows = [
    ["Split", "Proteins", "Q3 (model)", "Q3 (residue identity)", "Contact-number correlation", "Contact-number MAE (contacts)"],
    ["Test", test["proteins"], f"{float(test['q3']):.3f}", f"{float(test['residue_identity_baseline_q3']):.3f}",
     f"{float(test['contact_number_corr']):.2f}", f"{float(test['contact_number_mae']):.1f}"],
    ["Nine vaccine components", vac["proteins"], f"{float(vac['q3']):.3f}",
     f"{float(vac['residue_identity_baseline_q3']):.3f}", f"{float(vac['contact_number_corr']):.2f}",
     f"{float(vac['contact_number_mae']):.1f}"],
]
t = doc.add_table(rows=len(table_rows), cols=len(table_rows[0]))
t.style = doc.tables[3].style
for i, row in enumerate(table_rows):
    for j, val in enumerate(row):
        t.rows[i].cells[j].text = str(val)
body._p.addnext(t._tbl)

for p in doc.paragraphs:
    if "sequence-to-structure predictor in training" in p.text:
        set_para(p, p.text.replace("sequence-to-structure predictor in training (Section 4.19)",
                                   "sequence-to-structure predictor trained, small gain over residue identity (Section 4.19)"))
    if p.text.startswith("Antigenicity as VaxiJen, the construct"):
        set_para(p, ("Antigenicity as VaxiJen, the construct's 3D structure and docking were not built in the form the "
                     "paper uses. The AlphaFold archive is extracted (Section 4.19) and a sequence-to-structure predictor "
                     "is trained, with a small gain over residue identity; it is not validated against experimental "
                     "structures. Docking to TLR4 is still not built."))

for t_ in doc.tables:
    for row in t_.rows:
        for cell in row.cells:
            if "sequence-to-structure predictor in training" in cell.text:
                set_para(cell.paragraphs[0], cell.text.replace(
                    "sequence-to-structure predictor in training (Section 4.19)",
                    "sequence-to-structure predictor trained (Section 4.19)"))

for p in doc.paragraphs:
    if "seq2struct_eval.tsv (pending)" in p.text:
        set_para(p, p.text.replace("seq2struct_eval.tsv (pending)", "seq2struct_eval.tsv"))

doc.save(PATH)
print("saved", PATH)
