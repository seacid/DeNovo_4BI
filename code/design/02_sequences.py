"""Convert RFD3 outputs to PDB and run LigandMPNN sequence design."""

from __future__ import annotations

import json
from pathlib import Path
import re
import subprocess
import sys

import pandas as pd
from tqdm.auto import tqdm

from settings import PATHS, PARAMS


def process_cif_to_pdb_standard(input_path: Path, output_path: Path) -> Path | None:
    # Foundry exports the fixed ligand motif as the last residue.
    # Resolve atom-site fields by name to allow for changes in column order.
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict
    cif = MMCIF2Dict(str(input_path))
    fields = ["label_atom_id", "label_comp_id", "label_seq_id", "Cartn_x", "Cartn_y", "Cartn_z"]
    atom_data = []
    all_res_indices = []
    for atom_name, res_name, seq, x, y, z in zip(*(cif["_atom_site." + field] for field in fields), strict=True):
        res_seq = int(seq)
        x, y, z = float(x), float(y), float(z)
        all_res_indices.append(res_seq)
        atom_data.append({"seq": res_seq, "name": atom_name, "res": res_name, "x": x, "y": y, "z": z})

    if not atom_data:
        return None

    max_idx = max(all_res_indices)
    if not any("BR" in a["name"].upper() and a["seq"] == max_idx for a in atom_data):
        raise ValueError(f"Expected a brominated ligand at the last residue in {input_path}")
    lines = []
    for atom_index, atom in enumerate(atom_data, start=1):
        raw_name = atom["name"].upper()
        if atom["seq"] == max_idx:
            record_type, chain, residue_name, residue_id = "HETATM", "B", "LG1", 1
            if raw_name == "B" or "BR" in raw_name:
                element = "BR"
                atom_name = "BR  "
            else:
                element = re.sub(r"[^A-Z]", "", raw_name)[0] if raw_name else "C"
                atom_name = f" {raw_name:<3}" if len(raw_name) < 4 else raw_name[:4]
        else:
            record_type, chain, residue_name, residue_id = "ATOM  ", "A", atom["res"][:3].upper(), atom["seq"]
            element = re.sub(r"[^A-Z]", "", raw_name)[0] if raw_name else "C"
            atom_name = f" {raw_name:<3}" if len(raw_name) < 4 else raw_name[:4]

        lines.append(
            f"{record_type:6s}{atom_index:5d} {atom_name:4s} {residue_name:3s} {chain}{residue_id:4d}    "
            f"{atom['x']:8.3f}{atom['y']:8.3f}{atom['z']:8.3f}  1.00 20.00          {element:>2s}"
        )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text("\n".join(lines) + "\nTER\nEND\n", encoding="utf-8")
    return output_path


def convert_rfd3_cifs_to_pdbs() -> list[Path]:
    PATHS.ligand_ready_pdb_dir.mkdir(parents=True, exist_ok=True)

    cif_files = sorted(PATHS.rfd3_output_dir.glob("*.cif"))
    converted = []
    for cif_file in tqdm(cif_files, desc="Converting RFD3 CIF to PDB"):
        out = PATHS.ligand_ready_pdb_dir / f"{cif_file.stem}.pdb"
        result = process_cif_to_pdb_standard(cif_file, out)
        if result:
            converted.append(result)
    print(f"Converted {len(converted)} PDB files into {PATHS.ligand_ready_pdb_dir}")
    return converted


def run_ligandmpnn(pdbs: list[Path]) -> Path:
    PATHS.mpnn_output_dir.mkdir(parents=True, exist_ok=True)

    if any((PATHS.mpnn_output_dir / "seqs").glob("*.fa")):
        raise FileExistsError("Choose a fresh DENO_WORK_DIR for a new design run.")
    list_file = PATHS.work_dir / "ligandmpnn_design_list.json"
    list_file.write_text(json.dumps({str(p.resolve()): "" for p in pdbs}, indent=2), encoding="utf-8")

    command = [
        sys.executable,
        "run.py",
        "--pdb_path_multi",
        str(list_file),
        "--checkpoint_ligand_mpnn",
        str(PATHS.ligandmpnn_params / "ligandmpnn_v_32_010_25.pt"),
        "--model_type",
        "ligand_mpnn",
        "--out_folder",
        str(PATHS.mpnn_output_dir),
        "--batch_size",
        str(PARAMS.ligandmpnn_batch_size),
        "--number_of_batches",
        str(PARAMS.ligandmpnn_batches),
        "--temperature",
        str(PARAMS.ligandmpnn_temperature),
        "--seed",
        "42",
        "--ligand_mpnn_use_atom_context",
        "1",
        "--verbose",
        "0",
    ]
    print("$ cd", PATHS.ligandmpnn_repo, "&&", " ".join(command))
    subprocess.run(command, cwd=PATHS.ligandmpnn_repo, check=True)
    return PATHS.mpnn_output_dir


def parse_mpnn_results() -> Path:
    seq_dir = PATHS.mpnn_output_dir / "seqs"
    rows = []
    for fasta in tqdm(sorted(seq_dir.glob("*.fa")), desc="Parsing LigandMPNN FASTA"):
        pdb_name = fasta.stem
        length_match = re.search(r"_L(\d+)_", pdb_name)
        length_group = int(length_match.group(1)) if length_match else 0
        entries = [chunk for chunk in fasta.read_text(encoding="utf-8").split(">") if chunk.strip()]
        for entry in entries:
            lines = entry.strip().splitlines()
            if len(lines) < 2:
                continue
            header = lines[0]
            sequence = "".join(lines[1:]).strip()
            conf = re.search(r"overall_confidence=([0-9.]+)", header)
            lig_conf = re.search(r"ligand_confidence=([0-9.]+)", header)
            rec = re.search(r"seq_rec=([0-9.]+)", header)
            if not conf:
                continue
            rows.append({
                "PDB_ID": pdb_name,
                "Length_Group": length_group,
                "Confidence": float(conf.group(1)),
                "Ligand_Conf": float(lig_conf.group(1)) if lig_conf else 0.0,
                "Sequence_Recovery": float(rec.group(1)) if rec else 0.0,
                "Sequence": sequence,
            })

    out_csv = PATHS.work_dir / "4_bromoindole_mpnn_results.csv"
    if not rows:
        raise ValueError("LigandMPNN returned no scored FASTA records.")
    pd.DataFrame(rows).sort_values(["Length_Group", "PDB_ID"]).to_csv(out_csv, index=False)
    print(f"Wrote LigandMPNN sequence table: {out_csv}")
    return out_csv


if __name__ == "__main__":
    pdb_files = convert_rfd3_cifs_to_pdbs()
    if not pdb_files:
        raise FileNotFoundError(f"No RFD3 CIF files found in {PATHS.rfd3_output_dir}")
    run_ligandmpnn(pdb_files)
    parse_mpnn_results()
