"""Assess Boltz model 0 using Smina and GNINA, then merge on the full design key."""

import json
import subprocess

import numpy as np
import pandas as pd
from tqdm.auto import tqdm

from settings import ROOT, OBABEL
from docking import prepare_ligands, run_dock, score_receptor


def score_rosetta_complex(pdb, work):
    """Redock the separated ligand in the 15 A box used for local validation."""
    work.mkdir(parents=True, exist_ok=True)
    receptor = work / "protein.pdb"
    ligand = work / "4BI.pdb"
    xyz = []
    with receptor.open("w") as rec, ligand.open("w") as lig:
        for line in pdb.read_text().splitlines():
            if line.startswith(("ATOM", "HETATM")):
                if line[17:20].strip() == "4BI":
                    print(line, file=lig)
                    xyz.append([float(line[i:i + 8]) for i in (30, 38, 46)])
                else:
                    print(line, file=rec)
    if not xyz:
        raise ValueError(f"Missing 4-BI coordinates in {pdb}")
    rec_qt = receptor.with_suffix(".pdbqt")
    lig_qt = ligand.with_suffix(".pdbqt")
    subprocess.run([OBABEL, receptor, "-O", rec_qt, "-xr"], check=True)
    subprocess.run([OBABEL, ligand, "-O", lig_qt], check=True)
    pose = run_dock(rec_qt, lig_qt, np.mean(xyz, axis=0), 15, work / "local.pdbqt")
    return float(pose[1])


def run():
    queue = pd.read_csv(ROOT / "rosetta_final_queue.csv")
    rosetta = pd.read_csv(ROOT / "rosetta_results/mac_rosetta_results.csv")
    manifest = pd.read_csv(ROOT / "boltz_input_manifest.csv")
    for table in (rosetta, manifest):
        if set(table.Seq_ID) != set(queue.Seq_ID):
            raise ValueError("Mismatch between the docking queue and prediction inputs")
    scores = queue.merge(rosetta, on="Seq_ID", validate="one_to_one")
    scores = scores.merge(manifest, on="Seq_ID", validate="one_to_one")
    scores.rename(columns={"Sequence": "Original_ESM_Sequence"}, inplace=True)
    scores["Custom_ID"] = "L_" + scores.Length_Group.astype(str) + "_Seq_" + scores.original_idx.astype(str)
    directory = ROOT / "boltz_validation"
    ligands = prepare_ligands(directory)
    predictions = ROOT / "Boltz_Predictions_4BI"
    cifs = {p.stem: p for p in predictions.rglob("*_model_0.cif")}
    collected = []
    for row in tqdm(scores.itertuples(), total=len(scores), desc="Boltz assessment"):
        cif = cifs[row.Name + "_model_0"]
        confidence = json.loads(cif.with_name(f"confidence_{cif.stem}.json").read_text())
        result = score_receptor(cif, directory / row.Seq_ID, ligands)
        # The local redocking scores are reported separately from the ranking features.
        result["Rosetta_Local_Smina"] = score_rosetta_complex(
            ROOT / "rosetta_results" / f"opt_{row.Matched_PDB}",
            ROOT / "rosetta_validation" / row.Seq_ID,
        )
        collected.append({
            "Seq_ID": row.Seq_ID, "Boltz_Ligand_iPTM": confidence["ligand_iptm"],
            "Boltz_Complex_pLDDT": confidence["complex_plddt"], **result,
        })
    merged = scores.merge(pd.DataFrame(collected), on="Seq_ID", validate="one_to_one")
    merged.to_csv(ROOT / "AAA_FINAL_MASTER_ALL_SCORES_MERGED.csv", index=False)


if __name__ == "__main__":
    run()
