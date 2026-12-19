"""Build the 3D model library for the MTBV8 vaccine components and the human TLR4 receptor.

For each entry, the AlphaFold v6 PDB model is taken from data/structures if it is already there, otherwise
downloaded from the AlphaFold Database (alphafold.ebi.ac.uk, prediction API). The library is written to
benchmarks/vaccine/data/structures/library/ with a manifest (library_manifest.tsv):

    accession  name  source  length  sequence_identity  mean_plddt  file

Usage (repository root):
    python benchmarks/vaccine/scripts/build_structure_library.py
"""
import gzip
import json
import shutil
import urllib.request
from pathlib import Path

DATA = Path("benchmarks/vaccine/data/structures")
LIBRARY = DATA / "library"
UNIPROT = Path("benchmarks/vaccine/data/uniprot")
API = "https://alphafold.ebi.ac.uk/api/prediction/{}"

# name -> UniProt accession. The nine vaccine components are read from data/uniprot FASTA headers.
COMPONENTS = {
    "EspA": "P9WJE1", "Mpt63": "P9WIP1", "LprA": "P9WK55", "PPE18": "L7N675", "EsxA": "P9WNK7",
    "EsxB": "P9WNK5", "LppX": "P9WK65", "EspC": "P9WJD7", "HBHA": "P9WIP9",
}
RECEPTOR = {"TLR4_human": "O00206"}


def read_fasta(path):
    lines = [l.strip() for l in path.read_text(encoding="utf-8").splitlines() if l.strip()]
    return "".join(l for l in lines if not l.startswith(">"))


def fetch(url, dest):
    with urllib.request.urlopen(url, timeout=120) as r, open(dest, "wb") as f:
        shutil.copyfileobj(r, f)


def alphafold_pdb_url(accession):
    with urllib.request.urlopen(API.format(accession), timeout=120) as r:
        entries = json.loads(r.read().decode("utf-8"))
    entry = entries[0]
    return entry["pdbUrl"], entry["latestVersion"], entry["modelEntityId"]


def local_model(accession):
    for name in (f"AF-{accession}-F1-model_v6.pdb", f"AF-{accession}-F1-model_v6.pdb.gz"):
        p = DATA / name
        if p.exists():
            return p
    return None


THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H",
    "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}


def residues_and_plddt(pdb_path):
    """Return (one-letter sequence, mean CA pLDDT) from a PDB file. AlphaFold stores pLDDT in the B-factor column."""
    opener = gzip.open if str(pdb_path).endswith(".gz") else open
    seq, plddt, seen = [], [], set()
    with opener(pdb_path, "rt", encoding="utf-8") as f:
        for line in f:
            if not line.startswith("ATOM"):
                continue
            resseq = line[22:27]
            if line[12:16].strip() != "CA" or resseq in seen:
                continue
            seen.add(resseq)
            seq.append(THREE_TO_ONE.get(line[17:20].strip(), "X"))
            plddt.append(float(line[60:66]))
    return "".join(seq), sum(plddt) / len(plddt)


def main():
    LIBRARY.mkdir(parents=True, exist_ok=True)
    entries = []
    for name, acc in COMPONENTS.items():
        fasta = UNIPROT / f"{name}.fasta"
        entries.append((name, acc, read_fasta(fasta)))
    for name, acc in RECEPTOR.items():
        entries.append((name, acc, None))

    rows = ["accession\tname\tsource\tlength\tsequence_identity\tmean_plddt\tfile"]
    for name, acc, ref_seq in entries:
        local = local_model(acc)
        if local is not None:
            source = "local data/structures (AF v6)"
            src_path = local
            dest = LIBRARY / f"AF-{acc}-F1-model_v6.pdb"
        else:
            pdb_url, version, entity = alphafold_pdb_url(acc)
            dest = LIBRARY / f"AF-{acc}-F1-model_v{version}.pdb"
            fetch(pdb_url, dest)
            src_path = dest
            source = f"AlphaFold DB {entity} v{version}"
        if src_path != dest:
            opener = gzip.open if str(src_path).endswith(".gz") else open
            with opener(src_path, "rb") as fi, open(dest, "wb") as fo:
                shutil.copyfileobj(fi, fo)
        seq, mean_plddt = residues_and_plddt(dest)
        identity = ""
        if ref_seq:
            same = sum(1 for a, b in zip(seq, ref_seq) if a == b)
            identity = f"{same / len(ref_seq):.3f}" if len(seq) == len(ref_seq) else f"length-mismatch({len(seq)} vs {len(ref_seq)})"
        rows.append(f"{acc}\t{name}\t{source}\t{len(seq)}\t{identity}\t{mean_plddt:.2f}\t{dest.as_posix()}")
        print(rows[-1], flush=True)

    (LIBRARY / "library_manifest.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8")
    print("wrote", LIBRARY / "library_manifest.tsv")


if __name__ == "__main__":
    main()
