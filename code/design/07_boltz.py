"""Prepare and run Boltz-2 validation jobs for Rosetta-optimized candidates."""

from __future__ import annotations

from pathlib import Path
import argparse
import subprocess

import pandas as pd
import yaml
from tqdm.auto import tqdm

from settings import ROOT, PARAMS


AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def pdb_to_sequence(pdb_path: Path) -> str:
    residues = []
    seen = set()
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith("ATOM"):
            continue
        key = (line[21], line[22:26].strip(), line[26].strip())
        if key in seen:
            continue
        seen.add(key)
        residues.append(AA3_TO_1.get(line[17:20].strip(), "X"))
    return "".join(residues)


def prepare_boltz_inputs():
    yaml_dir = ROOT / "boltz_inputs"
    yaml_dir.mkdir(exist_ok=True)
    scores = pd.read_csv(ROOT / "rosetta_results/mac_rosetta_results.csv")
    rows = []
    for row in scores.itertuples():
        pdb = ROOT / "rosetta_results" / f"opt_{row.Matched_PDB}"
        sequence = pdb_to_sequence(pdb)
        if not sequence or "X" in sequence:
            raise ValueError(f"Could not read a standard protein sequence in {pdb}")
        name = f"boltz_run_{Path(row.Matched_PDB).stem}"
        record = {
            "version": 1,
            "sequences": [
                {"protein": {"id": "A", "sequence": sequence}},
                {"ligand": {"id": "B", "smiles": PARAMS.ligand_smiles}},
            ],
        }
        path = yaml_dir / f"{name}.yaml"
        path.write_text(yaml.safe_dump(record, sort_keys=False), encoding="utf-8")
        rows.append({"Seq_ID": row.Seq_ID, "Name": name,
                     "Rosetta_Optimized_Sequence": sequence, "Boltz_YAML": str(path)})
    table = pd.DataFrame(rows)
    table.to_csv(ROOT / "boltz_input_manifest.csv", index=False)
    return table


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--use-msa-server", action="store_true",
                     help="Submit protein sequences to the Boltz MSA service and run prediction.")
    args = cli.parse_args()
    table = prepare_boltz_inputs()
    if not args.use_msa_server:
        print("Wrote the local Boltz YAML files and manifest.")
        return
    out_root = ROOT / "Boltz_Predictions_4BI"
    out_root.mkdir(exist_ok=True)
    for row in tqdm(table.itertuples(), total=len(table), desc="Boltz predictions"):
        subprocess.run(["boltz", "predict", row.Boltz_YAML, "--out_dir",
                        out_root, "--use_msa_server"], check=True)


if __name__ == "__main__":
    main()
