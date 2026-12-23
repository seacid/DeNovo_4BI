"""Parameterize 4-BI and place its ideal coordinates into the first Smina pose."""

import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
from scipy.spatial.transform import Rotation
from tqdm.auto import tqdm

from settings import OBABEL, PARAMS, ROOT, SMINA

PREP = ROOT / "ligand"
TEMPLATE = PREP / "4BI_0001.pdb"
LIGAND = PREP / "4BI_smina.pdbqt"
COMPLEX = ROOT / "complex_candidates"
TEMP = ROOT / "assembly_docking"


def prepare_ligand():
    params_tool = Path(os.environ["MOLFILE_TO_PARAMS"]).expanduser().resolve()
    PREP.mkdir(exist_ok=True)
    mol = Chem.AddHs(Chem.MolFromSmiles(PARAMS.ligand_smiles))
    if AllChem.EmbedMolecule(mol, randomSeed=42) != 0:
        raise ValueError("4-BI conformer generation failed")
    AllChem.MMFFOptimizeMolecule(mol)
    Chem.MolToMolFile(mol, str(PREP / "4BI.mdl"))
    subprocess.run([sys.executable, params_tool, "-n", "4BI", "-p", "4BI", "4BI.mdl"],
                   cwd=PREP, check=True)
    subprocess.run([OBABEL, TEMPLATE, "-O", LIGAND], check=True)


def read_atoms(pdb):
    lines = [line for line in pdb.read_text().splitlines() if line.startswith(("ATOM", "HETATM"))]
    xyz = np.array([[float(line[i:i + 8]) for i in (30, 38, 46)] for line in lines])
    heavy = [i for i, line in enumerate(lines) if line[76:78].strip() not in {"H", ""}]
    if len(heavy) != 10:
        raise ValueError(f"Expected ten 4-BI heavy atoms in {pdb}")
    return lines, xyz, xyz[heavy]


def assemble(row):
    receptor = ROOT / "rosetta_candidates" / f"{row.Seq_ID}.pdb"
    complex_path = COMPLEX / f"complex_{row.Seq_ID}.pdb"
    rec_qt = TEMP / f"{row.Seq_ID}.pdbqt"
    docked_qt = TEMP / f"{row.Seq_ID}_docked.pdbqt"
    docked = docked_qt.with_suffix(".pdb")
    x, y, z = [str(float(v)) for v in row.Center_XYZ.split(",")]
    subprocess.run([OBABEL, receptor, "-O", rec_qt, "-xr"], check=True)
    subprocess.run([SMINA, "--receptor", rec_qt, "--ligand", LIGAND,
                    "--center_x", x, "--center_y", y, "--center_z", z,
                    "--size_x", "15", "--size_y", "15", "--size_z", "15",
                    "--exhaustiveness", "8", "--cpu", "2", "--out", docked_qt], check=True)
    subprocess.run([OBABEL, docked_qt, "-O", docked, "-f", "1", "-l", "1"], check=True)
    # The two coordinate sets originate from the same rigid ligand template.
    lines, xyz, heavy = read_atoms(TEMPLATE)
    _, _, pose = read_atoms(docked)
    rot, _ = Rotation.align_vectors(pose - pose.mean(0), heavy - heavy.mean(0))
    aligned = rot.apply(xyz - heavy.mean(0)) + pose.mean(0)
    with complex_path.open("w") as out:
        for line in receptor.read_text().splitlines():
            if line.startswith(("ATOM", "HETATM")):
                print(line, file=out)
        print("TER", file=out)
        for line, (x, y, z) in zip(lines, aligned, strict=True):
            print(line[:30] + f"{x:8.3f}{y:8.3f}{z:8.3f}" + line[54:], file=out)
        print("END", file=out)


if __name__ == "__main__":
    queue = pd.read_csv(ROOT / "rosetta_final_queue.csv")
    if not all(f.is_file() for f in (TEMPLATE, LIGAND, PREP / "4BI.params")):
        prepare_ligand()
    TEMP.mkdir(exist_ok=True)
    COMPLEX.mkdir(exist_ok=True)
    for item in tqdm(queue.itertuples(), total=len(queue), desc="Building 4-BI complexes"):
        assemble(item)
