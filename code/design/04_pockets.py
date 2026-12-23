"""Run Fpocket pocket filtering and Smina targeted docking."""

from __future__ import annotations

import os
from pathlib import Path
import re
import shutil
import subprocess

import numpy as np
import pandas as pd
from tqdm.auto import tqdm

from settings import PATHS, PARAMS, FPOCKET, SMINA


def prepare_ligand_pdbqt() -> Path:
    ligand_pdbqt = PATHS.work_dir / "4_bromoindole.pdbqt"
    if ligand_pdbqt.exists():
        return ligand_pdbqt
    from meeko import MoleculePreparation, PDBQTWriterLegacy
    from rdkit import Chem
    from rdkit.Chem import AllChem

    ligand = Chem.AddHs(Chem.MolFromSmiles(PARAMS.ligand_smiles))
    if AllChem.EmbedMolecule(ligand, AllChem.ETKDG()) != 0:
        raise ValueError("4-BI conformer generation failed")
    AllChem.MMFFOptimizeMolecule(ligand)
    setup, = MoleculePreparation().prepare(ligand)
    text, ok, error = PDBQTWriterLegacy.write_string(setup)
    if not ok:
        raise ValueError(error)
    ligand_pdbqt.write_text(text, encoding="utf-8")
    return ligand_pdbqt


def run_fpocket_filter() -> Path:
    fpocket_bin = FPOCKET
    input_csv = PATHS.work_dir / "esmfold_plddt70_filtered.csv"
    if not input_csv.exists():
        raise FileNotFoundError(f"Missing ESMFold filtered CSV: {input_csv}")

    df = pd.read_csv(input_csv)
    vol_pattern = re.compile(r"Volume\s*:\s*([0-9.]+)")
    score_pattern = re.compile(r"Druggability Score\s*:\s*([0-9.]+)")
    rows = []

    for _, row in tqdm(df.iterrows(), total=len(df), desc="Fpocket filtering"):
        pdb_path = Path(str(row["PDB_Path"]))
        if not pdb_path.exists():
            candidate = PATHS.esmfold_pdb_dir / pdb_path.name
            pdb_path = candidate if candidate.exists() else pdb_path
        if not pdb_path.exists():
            continue

        base = pdb_path.stem
        out_dir = pdb_path.parent / f"{base}_out"
        info_file = out_dir / f"{base}_info.txt"
        if out_dir.exists():
            raise FileExistsError(out_dir)
        subprocess.run([str(fpocket_bin), "-f", str(pdb_path)], stdout=subprocess.DEVNULL, check=True)

        best_score = -999.0
        best_volume = 0.0
        if info_file.exists():
            content = info_file.read_text(encoding="utf-8", errors="ignore")
            for pocket in content.split("Pocket ")[1:]:
                vol_match = vol_pattern.search(pocket)
                score_match = score_pattern.search(pocket)
                if not (vol_match and score_match):
                    continue
                volume = float(vol_match.group(1))
                score = float(score_match.group(1))
                if PARAMS.fpocket_min_volume <= volume <= PARAMS.fpocket_max_volume and score > best_score:
                    best_score = score
                    best_volume = volume

        if out_dir.exists():
            shutil.rmtree(out_dir)
        if best_score > -999.0:
            item = row.to_dict()
            item["Best_Pocket_Volume"] = best_volume
            item["Pocket_Druggability"] = best_score
            rows.append(item)

    if not rows:
        raise ValueError("No eligible pockets.")
    elites = pd.DataFrame(rows).sort_values("Pocket_Druggability", ascending=False)
    elites.to_csv(PATHS.fpocket_elites_csv, index=False)
    print(f"Wrote Fpocket elites: {PATHS.fpocket_elites_csv}")
    return PATHS.fpocket_elites_csv


def best_pocket_center(fpocket_bin: Path, pdb_path: Path) -> list[float] | None:
    base = pdb_path.stem
    out_dir = pdb_path.parent / f"{base}_out"
    info_file = out_dir / f"{base}_info.txt"
    pockets_dir = out_dir / "pockets"
    if out_dir.exists():
        raise FileExistsError(out_dir)
    subprocess.run([str(fpocket_bin), "-f", str(pdb_path)], stdout=subprocess.DEVNULL, check=True)

    # The second pass uses the highest druggability across all detected pockets.
    best_score = -999.0
    best_id = None
    if info_file.exists():
        for pocket in info_file.read_text(encoding="utf-8", errors="ignore").split("Pocket ")[1:]:
            lines = pocket.splitlines()
            try:
                pocket_id = int(lines[0].replace(":", "").strip())
            except Exception:
                continue
            match = re.search(r"Druggability Score\s*:\s*([0-9.]+)", pocket)
            if match and float(match.group(1)) > best_score:
                best_score = float(match.group(1))
                best_id = pocket_id

    center = None
    if best_id is not None:
        pocket_pdb = pockets_dir / f"pocket{best_id}_atm.pdb"
        coords = []
        if pocket_pdb.exists():
            for line in pocket_pdb.read_text(encoding="utf-8", errors="ignore").splitlines():
                if line.startswith(("ATOM", "HETATM")):
                    try:
                        coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                    except Exception:
                        pass
        if coords:
            center = np.mean(np.array(coords), axis=0).tolist()
    if out_dir.exists():
        shutil.rmtree(out_dir)
    return center


def run_smina_docking() -> Path:
    fpocket_bin = FPOCKET
    smina_bin = SMINA
    ligand_pdbqt = prepare_ligand_pdbqt()
    df = pd.read_csv(PATHS.fpocket_elites_csv).head(PARAMS.smina_top_n)
    temp_dir = PATHS.work_dir / "docking_temp"
    candidates_dir = PATHS.work_dir / "rosetta_candidates"
    temp_dir.mkdir(parents=True, exist_ok=True)
    candidates_dir.mkdir(parents=True, exist_ok=True)

    rows = []
    for _, row in tqdm(df.iterrows(), total=len(df), desc="Smina docking"):
        pdb_path = Path(str(row["PDB_Path"]))
        if not pdb_path.exists():
            pdb_path = PATHS.esmfold_pdb_dir / pdb_path.name
        if not pdb_path.exists():
            continue
        center = best_pocket_center(fpocket_bin, pdb_path)
        if not center:
            continue

        seq_id = row["Seq_ID"]
        receptor_pdbqt = temp_dir / f"{seq_id}.pdbqt"
        out_pdbqt = temp_dir / f"{seq_id}_ligand_docked.pdbqt"
        subprocess.run([os.environ.get("OBABEL_BIN", "obabel"), "-i", "pdb", str(pdb_path), "-o", "pdbqt", "-O", str(receptor_pdbqt), "-xr"], check=True)
        command = [
            str(smina_bin),
            "--receptor", str(receptor_pdbqt),
            "--ligand", str(ligand_pdbqt),
            "--center_x", str(center[0]),
            "--center_y", str(center[1]),
            "--center_z", str(center[2]),
            "--size_x", str(PARAMS.smina_box_size),
            "--size_y", str(PARAMS.smina_box_size),
            "--size_z", str(PARAMS.smina_box_size),
            "--exhaustiveness", str(PARAMS.smina_exhaustiveness),
            "--cpu", "2",
            "--out", str(out_pdbqt),
        ]
        result = subprocess.run(command, capture_output=True, text=True, check=True)
        score = None
        for line in result.stdout.splitlines():
            if line.strip().startswith("1 "):
                parts = line.split()
                if len(parts) >= 2:
                    score = float(parts[1])
                    break
        if score is not None:
            item = row.to_dict()
            item["Smina_Affinity"] = score
            item["Center_XYZ"] = f"{center[0]:.2f}, {center[1]:.2f}, {center[2]:.2f}"
            rows.append(item)
            if score < PARAMS.smina_affinity_cutoff:
                shutil.copy2(pdb_path, candidates_dir / f"{seq_id}.pdb")

    if not rows:
        raise ValueError("No Smina scores.")
    docking = pd.DataFrame(rows).sort_values("Smina_Affinity")
    docking.to_csv(PATHS.smina_results_csv, index=False)
    queue_csv = PATHS.work_dir / "rosetta_final_queue.csv"
    docking[docking["Smina_Affinity"] < PARAMS.smina_affinity_cutoff].to_csv(queue_csv, index=False)

    print(f"Wrote Smina results: {PATHS.smina_results_csv}")
    print(f"Wrote Rosetta queue: {queue_csv}")
    return queue_csv


if __name__ == "__main__":
    run_fpocket_filter()
    run_smina_docking()
