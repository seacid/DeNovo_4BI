"""Run ESMFold and filter designs by pLDDT."""

from __future__ import annotations

import gc
from pathlib import Path

import pandas as pd
import torch
from tqdm.auto import tqdm

from settings import PATHS, PARAMS

from transformers import AutoTokenizer, EsmForProteinFolding
from transformers.models.esm.openfold_utils.feats import atom14_to_atom37
from transformers.models.esm.openfold_utils.residue_constants import atom_types, restype_1to3


def build_pdb_string(positions, mask, plddt, sequence: str) -> str:
    lines = []
    atom_idx = 1
    for res_idx, res_char in enumerate(sequence):
        res_name = restype_1to3.get(res_char, "UNK")
        for atom_idx37, atom_name in enumerate(atom_types):
            if mask[res_idx, atom_idx37] < 0.5:
                continue
            b_factor = float(plddt[res_idx, atom_idx37])
            x, y, z = positions[res_idx, atom_idx37]
            element = atom_name[0]
            lines.append(
                f"ATOM  {atom_idx:>5} {atom_name:<4} {res_name:>3} A{res_idx+1:>4}    "
                f"{x:>8.3f}{y:>8.3f}{z:>8.3f}  1.00{b_factor:>6.2f}          {element:>2}  "
            )
            atom_idx += 1
    return "\n".join(lines) + "\n"


def load_sequences() -> pd.DataFrame:
    csv_path = PATHS.work_dir / "4_bromoindole_mpnn_results.csv"
    if not csv_path.exists():
        raise FileNotFoundError(f"Missing LigandMPNN CSV: {csv_path}")
    df = pd.read_csv(csv_path)
    df["original_idx"] = df.index
    df["seq_len"] = df["Sequence"].astype(str).str.len()
    return df[(df["seq_len"] >= 30) & (df["seq_len"] <= 1000)].copy()


def load_model():
    tokenizer = AutoTokenizer.from_pretrained("facebook/esmfold_v1")
    dtype = torch.bfloat16 if torch.cuda.is_available() and torch.cuda.is_bf16_supported() else torch.float16
    model = EsmForProteinFolding.from_pretrained(
        "facebook/esmfold_v1",
        low_cpu_mem_usage=True,
        torch_dtype=dtype,
    ).eval().cuda()
    model.trunk.set_chunk_size(128)
    return tokenizer, model


def run_esmfold() -> Path:
    df = load_sequences()
    survivor_csv = PATHS.work_dir / "esmfold_survivors.csv"
    filtered_csv = PATHS.work_dir / "esmfold_plddt70_filtered.csv"

    PATHS.esmfold_pdb_dir.mkdir(parents=True, exist_ok=True)
    records = pd.read_csv(survivor_csv).to_dict("records") if survivor_csv.exists() else []
    processed = {int(row["original_idx"]) for row in records if Path(row["PDB_Path"]).is_file()}
    records = [row for row in records if int(row["original_idx"]) in processed]
    batches = []
    for _, group in df.groupby("seq_len"):
        for start in range(0, len(group), PARAMS.esmfold_batch_size):
            batches.append(group.iloc[start:start + PARAMS.esmfold_batch_size])

    tokenizer, model = load_model()
    for batch_df in tqdm(batches, desc="ESMFold batches"):
        batch_records = []
        batch_seqs = []
        for _, row in batch_df.iterrows():
            original_idx = int(row["original_idx"])
            if original_idx in processed:
                continue
            seq = str(row["Sequence"]).strip().upper()
            batch_records.append((original_idx, row, seq))
            batch_seqs.append(seq)
        if not batch_seqs:
            continue

        try:
            inputs = tokenizer(batch_seqs, return_tensors="pt", padding=True, add_special_tokens=False).to("cuda")
            with torch.no_grad():
                outputs = model(**inputs)
            # The final structure module block supplies one set of coordinates per sequence.
            atom14 = outputs.positions[-1]
            if atom14.shape[0] != len(batch_seqs):
                atom14 = outputs.positions[:, -1]
            if atom14.shape[:2] != outputs.atom37_atom_exists.shape[:2]:
                raise ValueError("Unexpected ESMFold coordinate dimensions.")
            atom_positions = atom14_to_atom37(atom14, outputs)

            for b_idx, (original_idx, row, seq) in enumerate(batch_records):
                seq_len = len(seq)
                seq_id = f"{row.get('PDB_ID', 'design')}_seq{original_idx}"
                positions = atom_positions[b_idx, :seq_len].cpu().float().numpy()
                mask = outputs.atom37_atom_exists[b_idx, :seq_len].cpu().numpy()
                plddt = outputs.plddt[b_idx, :seq_len].cpu().float().numpy() * 100.0
                mean_plddt = float(plddt.mean())
                pdb_path = PATHS.esmfold_pdb_dir / f"{seq_id}_pLDDT{mean_plddt:.1f}.pdb"
                pdb_path.write_text(build_pdb_string(positions, mask, plddt, seq), encoding="utf-8")
                item = row.to_dict()
                item.update({"Seq_ID": seq_id, "ESM_pLDDT": mean_plddt, "PDB_Path": str(pdb_path)})
                records.append(item)
        except RuntimeError as exc:
            print(f"ESMFold failed for {[r[0] for r in batch_records]}: {exc}")
            torch.cuda.empty_cache()
            gc.collect()

        if records:
            pd.DataFrame(records).to_csv(survivor_csv, index=False)

    if not records:
        raise RuntimeError("ESMFold returned no predictions.")
    survivors = pd.DataFrame(records)
    survivors.to_csv(survivor_csv, index=False)
    survivors[survivors["ESM_pLDDT"] >= PARAMS.esmfold_plddt_threshold].sort_values(
        "ESM_pLDDT",
        ascending=False,
    ).to_csv(filtered_csv, index=False)
    print(f"Wrote ESMFold survivors: {survivor_csv}")
    print(f"Wrote pLDDT-filtered designs: {filtered_csv}")
    return filtered_csv


if __name__ == "__main__":
    run_esmfold()
