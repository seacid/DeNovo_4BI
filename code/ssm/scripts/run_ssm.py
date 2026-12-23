#!/usr/bin/env python3
"""Run full-sequence single-site saturation mutagenesis with one protocol."""

import argparse
import csv
from pathlib import Path
import sys


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))

from rosetta_pipeline.ligands import add_params_arguments, select_params
from rosetta_pipeline.pdb_tools import standardize_ligand_pdb
from rosetta_pipeline.rosetta_core import (
    AA_3_TO_1,
    init_pyrosetta,
    mutate_repack_minimize_score,
    parse_target_aas,
    pdb_label,
    prepare_baseline_pose,
    score_pose,
)


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdb", required=True, help="Input protein-ligand PDB.")
    parser.add_argument("--out", required=True, help="Output CSV path.")
    parser.add_argument("--complex-name", default="protein-ligand")
    parser.add_argument("--ligand-name", default="LIG", help="Unified residue name written to safe PDB.")
    parser.add_argument("--ligand-aliases", default="LIG,4BI,UNL", help="Comma-separated input ligand residue names.")
    add_params_arguments(parser)
    parser.add_argument("--radius", type=float, default=6.0)
    parser.add_argument("--target-aas", default="", help="Comma-separated one- or three-letter AAs. Default: 19 AA without Cys.")
    parser.add_argument("--include-native-cys", action="store_true", help="Scan native Cys sites too.")
    parser.add_argument("--checkpoint-every", type=int, default=500)
    parser.add_argument("--seed", type=int, default=111)
    parser.add_argument("--extra-flags", default="")
    return parser.parse_args()


def write_rows(path, rows):
    fieldnames = [
        "Complex",
        "Position",
        "Internal_ID",
        "WT_AA_1",
        "Mut_AA",
        "WT_Energy",
        "Mutant_Energy",
        "ddG_Total",
        "WT_Binding_dG",
        "Mut_Binding_dG",
        "ddG_Binding",
    ]
    with Path(path).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def main():
    args = parse_args()
    out_csv = Path(args.out).resolve()
    out_csv.parent.mkdir(parents=True, exist_ok=True)

    ligand_aliases = tuple(alias.strip() for alias in args.ligand_aliases.split(",") if alias.strip())
    safe_pdb = out_csv.parent / f"prepared_{Path(args.pdb).stem}_{args.ligand_name}.pdb"
    prep_info = standardize_ligand_pdb(
        args.pdb,
        safe_pdb,
        ligand_name=args.ligand_name,
        ligand_aliases=ligand_aliases,
        ligand_chain="B",
        ligand_resseq="1",
    )
    print(f"[prepare] safe PDB: {safe_pdb}")
    print(f"[prepare] ligand atoms rewritten: {prep_info['rewritten_ligand_atoms']}")

    params_path = select_params(out_csv.parent, args.ligand_name, args.params, args.archive_params)
    print(f"[prepare] params: {params_path}")

    pyrosetta, scorefxn = init_pyrosetta([params_path], seed=args.seed, extra_flags=args.extra_flags)
    wt_pose = pyrosetta.pose_from_file(str(safe_pdb))
    wt_prepared = prepare_baseline_pose(wt_pose, scorefxn)
    wt_score = score_pose(wt_prepared, scorefxn, ligand_names=(args.ligand_name,))
    print(
        "[baseline] "
        f"total={wt_score.total_score:.3f} REU | "
        f"binding={wt_score.binding_dg:.3f} REU"
    )

    target_aas = parse_target_aas(args.target_aas)
    rows = []
    total_residue = wt_prepared.total_residue()
    for residue_id in range(1, total_residue + 1):
        residue = wt_prepared.residue(residue_id)
        if not residue.is_protein():
            continue
        wt_aa3 = residue.name3()
        if wt_aa3 == "CYS" and not args.include_native_cys:
            continue

        wt_aa1 = AA_3_TO_1.get(wt_aa3, "X")
        label = pdb_label(wt_prepared, residue_id)
        print(f"[ssm] scanning {wt_aa1}{label} internal={residue_id}")

        for mut_aa3 in target_aas:
            if mut_aa3 == wt_aa3:
                continue
            mut_aa1 = AA_3_TO_1[mut_aa3]
            _, mut_score = mutate_repack_minimize_score(
                wt_prepared,
                scorefxn,
                mutations=[(residue_id, mut_aa3)],
                center_residue_ids=[residue_id],
                ligand_names=(args.ligand_name,),
                radius_a=args.radius,
            )
            rows.append(
                {
                    "Complex": args.complex_name,
                    "Position": f"{wt_aa1}{label}",
                    "Internal_ID": residue_id,
                    "WT_AA_1": wt_aa1,
                    "Mut_AA": mut_aa1,
                    "WT_Energy": round(wt_score.total_score, 3),
                    "Mutant_Energy": round(mut_score.total_score, 3),
                    "ddG_Total": round(mut_score.total_score - wt_score.total_score, 3),
                    "WT_Binding_dG": round(wt_score.binding_dg, 3),
                    "Mut_Binding_dG": round(mut_score.binding_dg, 3),
                    "ddG_Binding": round(mut_score.binding_dg - wt_score.binding_dg, 3),
                }
            )
            if args.checkpoint_every and len(rows) % args.checkpoint_every == 0:
                checkpoint = out_csv.with_suffix(".checkpoint.csv")
                write_rows(checkpoint, rows)
                print(f"[checkpoint] {len(rows)} rows -> {checkpoint}")

    rows.sort(key=lambda row: row["ddG_Binding"])
    write_rows(out_csv, rows)
    print(f"[done] wrote {len(rows)} rows -> {out_csv}")


if __name__ == "__main__":
    main()
