"""Paths and screening parameters for 4-BI design."""

from __future__ import annotations

from dataclasses import dataclass
import os
from pathlib import Path


def env_path(name: str, default: str) -> Path:
    return Path(os.environ.get(name, default)).expanduser().resolve()


def env_float(name: str, default: float) -> float:
    return float(os.environ.get(name, str(default)))


def env_int(name: str, default: int) -> int:
    return int(os.environ.get(name, str(default)))


@dataclass(frozen=True)
class Paths:
    work_dir: Path = env_path("DENO_WORK_DIR", "runs/design")
    rfd3_repo: Path = env_path("RFD3_REPO", "foundry_RFdiffusion3")
    rfd3_checkpoint: Path = env_path("RFD3_CHECKPOINT", "checkpoints/rfd3_latest.ckpt")
    ligandmpnn_repo: Path = env_path("LIGANDMPNN_REPO", "LigandMPNN")
    ligandmpnn_params: Path = env_path("LIGANDMPNN_PARAMS", str(ligandmpnn_repo / "model_params"))

    @property
    def ligand_seed_pdb(self) -> Path:
        return self.work_dir / "4-bromoindole_seed.pdb"

    @property
    def rfd3_output_dir(self) -> Path:
        return self.work_dir / "rfd3_designs"

    @property
    def ligand_ready_pdb_dir(self) -> Path:
        return self.work_dir / "ligand_ready_pdbs"

    @property
    def mpnn_output_dir(self) -> Path:
        return self.work_dir / "mpnn_results_full"

    @property
    def esmfold_pdb_dir(self) -> Path:
        return self.work_dir / "esmfold_top_pdbs"

    @property
    def fpocket_elites_csv(self) -> Path:
        return self.work_dir / "fpocket_elites.csv"

    @property
    def smina_results_csv(self) -> Path:
        return self.work_dir / "smina_docking_results.csv"


@dataclass(frozen=True)
class DesignParameters:
    ligand_smiles: str = "Brc1cccc2c1cc[nH]2"
    ligand_name: str = os.environ.get("DENO_LIGAND_NAME", "4-bromoindole")
    ligand_res_name: str = os.environ.get("DENO_LIGAND_RESNAME", "UNK")
    ligand_res_num: int = env_int("DENO_LIGAND_RESNUM", 101)

    rf_min_length: int = env_int("DENO_RF_MIN_LENGTH", 80)
    rf_max_length: int = env_int("DENO_RF_MAX_LENGTH", 160)
    rf_length_step: int = env_int("DENO_RF_LENGTH_STEP", 10)
    rf_models_per_length: int = env_int("DENO_RF_MODELS_PER_LENGTH", 20)
    rf_timesteps: int = env_int("DENO_RF_TIMESTEPS", 50)
    rf_cfg_scale: float = env_float("DENO_RF_CFG_SCALE", 1.5)

    ligandmpnn_temperature: float = env_float("DENO_LIGANDMPNN_TEMPERATURE", 0.15)
    ligandmpnn_batch_size: int = env_int("DENO_LIGANDMPNN_BATCH_SIZE", 32)
    ligandmpnn_batches: int = env_int("DENO_LIGANDMPNN_BATCHES", 2)

    esmfold_batch_size: int = env_int("DENO_ESMFOLD_BATCH_SIZE", 4)
    esmfold_plddt_threshold: float = env_float("DENO_ESMFOLD_PLDDT_THRESHOLD", 70.0)

    fpocket_min_volume: float = env_float("DENO_FPOCKET_MIN_VOLUME", 120.0)
    fpocket_max_volume: float = env_float("DENO_FPOCKET_MAX_VOLUME", 400.0)
    smina_top_n: int = env_int("DENO_SMINA_TOP_N", 500)
    smina_box_size: float = env_float("DENO_SMINA_BOX_SIZE", 18.0)
    smina_exhaustiveness: int = env_int("DENO_SMINA_EXHAUSTIVENESS", 16)
    smina_affinity_cutoff: float = env_float("DENO_SMINA_AFFINITY_CUTOFF", -5.0)


PATHS = Paths()
PARAMS = DesignParameters()


ROOT = PATHS.work_dir
OBABEL = os.environ.get("OBABEL_BIN", "obabel")
SMINA = os.environ.get("SMINA_BIN", "smina")
GNINA = os.environ.get("GNINA_BIN", "gnina")
FPOCKET = os.environ.get("FPOCKET_BIN", "fpocket")
