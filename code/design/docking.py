"""Shared docking utilities for the archived Boltz and AlphaFold assessment stages."""

from pathlib import Path
import subprocess
import warnings

import numpy as np
from Bio.PDB import MMCIFParser, PDBIO, Select

from settings import GNINA, OBABEL, PARAMS, SMINA

STANDARD_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
}


class ProteinOnlySelect(Select):
    def accept_residue(self, residue):
        return residue.get_resname().strip() in STANDARD_AA


def split_complex(cif: Path, pdb: Path):
    """Save protein coordinates and return the Boltz ligand coordinates when present."""
    structure = MMCIFParser(QUIET=True).get_structure(cif.stem, str(cif))
    ligand = np.asarray([atom.coord for residue in structure.get_residues()
                         if residue.get_resname().strip() not in STANDARD_AA for atom in residue])
    io = PDBIO()
    io.set_structure(structure)
    io.save(str(pdb), ProteinOnlySelect())
    return ligand


def prepare_ligands(directory):
    directory.mkdir(parents=True, exist_ok=True)
    plain = directory / "ideal_4BI.pdbqt"
    charged = directory / "ideal_4BI_H.pdbqt"
    for file in (plain, charged):
        command = [OBABEL, f"-:{PARAMS.ligand_smiles}", "-O", file, "--gen3d"]
        if file == charged:
            command.extend(["-h", "-p", "7.4", "--partialcharge", "gasteiger"])
        subprocess.run(command, check=True)
        lines = [line for line in file.read_text().splitlines(keepends=True)
                 if line.startswith(("ATOM", "HETATM"))]
        if not lines:
            raise ValueError(f"Empty 4-BI input {file}")
        file.write_text("ROOT\n" + "".join(lines) + "ENDROOT\nTORSDOF 0\n")
    return plain, charged


def first_pose(stdout):
    for line in stdout.splitlines():
        parts = line.split()
        if parts and parts[0] == "1" and len(parts) > 1:
            return parts
    raise ValueError("No first-ranked pose in the docking output")


def run_dock(receptor, ligand, center, size, output, shadow=None, cnn=False):
    """Preserve the search settings used for each scoring engine."""
    x, y, z = [str(float(value)) for value in center]
    command = [
        GNINA if cnn else SMINA, "--receptor", receptor, "--ligand", ligand,
        "--center_x", x, "--center_y", y, "--center_z", z,
        "--size_x", str(size), "--size_y", str(size), "--size_z", str(size),
        "--exhaustiveness", "16" if cnn else "8", "--cpu", "2" if cnn or size == 15 else "1",
        "--out", output,
    ]
    if shadow is not None:
        command.extend(["--flexdist_ligand", shadow, "--flexdist", "5.0",
                        "--out_flex", output.with_suffix(".receptor.pdbqt")])
    if cnn:
        command.extend(["--cnn_scoring", "rescore"])
    result = subprocess.run(command, capture_output=True, text=True)
    output.with_suffix(".log").write_text(result.stdout + result.stderr)
    result.check_returncode()
    return first_pose(result.stdout)


def score_receptor(cif, work, ligands, af3_center=None):
    """Compute paired Smina scores, with GNINA rescoring for Boltz models."""
    work.mkdir(parents=True, exist_ok=True)
    pdb = work / "protein.pdb"
    receptor = work / "receptor.pdbqt"
    coords = split_complex(cif, pdb)
    af3 = af3_center is not None
    if af3:
        # The historical AF3 stage reused Center_XYZ from the initial screen.
        center = af3_center
        coords = [center]
    else:
        if len(coords) == 0:
            raise ValueError(f"No ligand found in {cif}")
        center = coords.mean(axis=0)
    subprocess.run([OBABEL, pdb, "-O", receptor, "-xr", *(["-xh"] if af3 else [])], check=True)
    shadow = work / "shadow.pdbqt"
    with shadow.open("w") as handle:
        for i, (x, y, z) in enumerate(coords, start=1):
            handle.write(f"ATOM  {i:5d}  C   LIG     1    {x:8.3f}{y:8.3f}{z:8.3f}  0.00  0.00    +0.000 C \n")
    plain, charged = ligands
    rigid = run_dock(receptor, charged if af3 else plain, center, 18 if af3 else 40, work / "rigid.pdbqt")
    try:
        flex = run_dock(receptor, plain, center, 20 if af3 else 40, work / "flex.pdbqt", shadow)
        flex_score = float(flex[1])
    except (subprocess.CalledProcessError, ValueError) as exc:
        if af3:
            raise
        # Keep the parent in the Rosetta median. Missing flexible scores fail the docking gate.
        warnings.warn(f"Missing flexible Smina score for {cif.name}: {exc}", RuntimeWarning)
        flex_score = float("nan")
    if af3:
        return {"AF3_4BI_Rigid": float(rigid[1]), "AF3_4BI_Flex": flex_score}
    local = run_dock(receptor, plain, center, 15, work / "local.pdbqt")
    cnn = run_dock(pdb, charged, center, 22, work / "gnina.pdbqt", cnn=True)
    if len(cnn) == 4:
        pose, affinity = cnn[2:4]
    elif len(cnn) >= 6:
        pose, affinity = cnn[4:6]
    else:
        raise ValueError(f"Unexpected GNINA result: {cnn}")
    return {
        "Boltz_Local_Smina": float(local[1]),
        "Smina_Rigid_Score": float(rigid[1]), "Smina_Flex_Score": flex_score,
        "GNINA_Vina_Score": float(cnn[1]), "CNN_Pose_Score": float(pose),
        "CNN_Affinity_pK": float(affinity),
    }
