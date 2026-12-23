"""Run RFD3/RFDiffusion3 backbone generation for ligand-seeded designs."""

from __future__ import annotations

import json
import gzip
import shutil
import sys
import os
from pathlib import Path
import subprocess

from rdkit import Chem
from rdkit.Chem import AllChem

from settings import PATHS, PARAMS


def write_ligand_seed_pdb() -> Path:
    mol = Chem.MolFromSmiles(PARAMS.ligand_smiles)
    if mol is None:
        raise ValueError(f"Invalid ligand SMILES: {PARAMS.ligand_smiles}")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, AllChem.ETKDG())
    AllChem.MMFFOptimizeMolecule(mol)

    conf = mol.GetConformer()
    with PATHS.ligand_seed_pdb.open("w", encoding="utf-8") as handle:
        for idx, atom in enumerate(mol.GetAtoms(), start=1):
            pos = conf.GetAtomPosition(idx - 1)
            element = atom.GetSymbol()
            atom_name = f"{element}{idx}"
            handle.write(
                "ATOM  %5d %-4s %3s A%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s\n"
                % (idx, atom_name[:4], PARAMS.ligand_res_name, PARAMS.ligand_res_num, pos.x, pos.y, pos.z, element.upper())
            )
        handle.write("END\n")
    print(f"Wrote ligand seed PDB: {PATHS.ligand_seed_pdb}")
    return PATHS.ligand_seed_pdb


def find_rfd3_inference_script() -> Path:
    script = PATHS.rfd3_repo / "models/rfd3/src/rfd3/run_inference.py"
    for file in (script, PATHS.rfd3_checkpoint):
        if not file.is_file():
            raise FileNotFoundError(file)
    return script


def write_combined_spec() -> Path:
    spec = {}
    for length in range(PARAMS.rf_min_length, PARAMS.rf_max_length + 1, PARAMS.rf_length_step):
        spec[f"L{length}"] = {
            "input": str(PATHS.ligand_seed_pdb),
            "contig": f"{length},A{PARAMS.ligand_res_num}-{PARAMS.ligand_res_num}",
            "dialect": 2,
        }
    spec_path = PATHS.work_dir / "combined_scan_spec.json"
    spec_path.write_text(json.dumps(spec, indent=2), encoding="utf-8")
    print(f"Wrote RFD3 combined spec: {spec_path}")
    return spec_path


def write_rfd3_config(spec_path: Path) -> Path:
    cfg_path = PATHS.work_dir / "combined_config.yaml"
    cfg_path.write_text(
        f"""# @package _global_
defaults:
  - inference_engine: rfdiffusion3
  - _self_

out_dir: {PATHS.rfd3_output_dir}
ckpt_path: {PATHS.rfd3_checkpoint}
inputs: {spec_path}
diffusion_batch_size: {PARAMS.rf_models_per_length}
n_batches: 1
low_memory_mode: False

inference_sampler:
  num_timesteps: {PARAMS.rf_timesteps}
  cfg_scale: {PARAMS.rf_cfg_scale}
""",
        encoding="utf-8",
    )
    print(f"Wrote RFD3 config: {cfg_path}")
    return cfg_path


def run_rfd3() -> None:
    PATHS.rfd3_output_dir.mkdir(parents=True, exist_ok=True)
    write_ligand_seed_pdb()
    spec_path = write_combined_spec()
    write_rfd3_config(spec_path)

    inference_script = find_rfd3_inference_script()
    rfd3_root = inference_script.parents[2]
    config_dir = rfd3_root / "configs"
    src_path = rfd3_root / "src"
    os.environ["PYTHONPATH"] = f"{src_path}:{PATHS.rfd3_repo}:{os.environ.get('PYTHONPATH', '')}"

    command = [
        sys.executable,
        str(inference_script),
        "--config-path",
        str(PATHS.work_dir),
        "--config-name",
        "combined_config",
        f"hydra.searchpath=[file://{config_dir}]",
    ]
    print("$", " ".join(command))
    subprocess.run(command, check=True)

    for archive in PATHS.rfd3_output_dir.glob("*.cif.gz"):
        with gzip.open(archive, "rb") as src, archive.with_suffix("").open("wb") as dst:
            shutil.copyfileobj(src, dst)
    print(f"RFD3 output directory: {PATHS.rfd3_output_dir}")


if __name__ == "__main__":
    run_rfd3()
