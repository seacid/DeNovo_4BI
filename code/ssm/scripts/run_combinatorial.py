#!/usr/bin/env python3
"""Run exhaustive mutation combinations at selected residue labels."""

import argparse
import csv
import itertools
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
    prepare_baseline_pose,
    resolve_target_residue_ids,
    score_pose,
)


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdb", required=True)
    parser.add_argument("--sites", required=True, help="Comma-separated PDB labels, e.g. 27A,120A,84A.")
    parser.add_argument("--out", required=True)
    parser.add_argument("--complex-name", default="protein-ligand")
    parser.add_argument("--ligand-name", default="LIG")
    parser.add_argument("--ligand-aliases", default="LIG,4BI,UNL")
    add_params_arguments(parser)
    parser.add_argument("--radius", type=float, default=6.0)
    parser.add_argument("--target-aas", default="", help="Default: 19 AA without Cys.")
    parser.add_argument("--checkpoint-every", type=int, default=300)
    parser.add_argument("--seed", type=int, default=111)
    parser.add_argument("--extra-flags", default="")
    return parser.parse_args()


def write_rows(path, rows, site_labels):
    fieldnames = ["Complex", "Combination"]
    fieldnames += [f"{site}_Mut" for site in site_labels]
    fieldnames += [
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

    site_labels = [site.strip() for site in args.sites.split(",") if site.strip()]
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
    target_ids = resolve_target_residue_ids(wt_pose, site_labels)
    wt_prepared = prepare_baseline_pose(wt_pose, scorefxn)
    wt_score = score_pose(wt_prepared, scorefxn, ligand_names=(args.ligand_name,))

    wt_aas_1 = [wt_prepared.residue(residue_id).name1() for residue_id in target_ids]
    print(
        "[baseline] "
        f"total={wt_score.total_score:.3f} REU | "
        f"binding={wt_score.binding_dg:.3f} REU"
    )
    print("[targets] " + ", ".join(f"{wt}{site}" for wt, site in zip(wt_aas_1, site_labels)))

    target_aas = parse_target_aas(args.target_aas)
    total_combos = len(target_aas) ** len(target_ids)
    rows = []

    for counter, aa_combo in enumerate(itertools.product(target_aas, repeat=len(target_ids)), 1):
        mutations = list(zip(target_ids, aa_combo))
        mut_aas_1 = [AA_3_TO_1[aa3] for aa3 in aa_combo]
        combo_name = "+".join(
            f"{wt}{site}{mut}" for wt, site, mut in zip(wt_aas_1, site_labels, mut_aas_1)
        )
        if counter == 1 or (args.checkpoint_every and counter % args.checkpoint_every == 0):
            print(f"[combo] {counter}/{total_combos} {combo_name}")

        _, mut_score = mutate_repack_minimize_score(
            wt_prepared,
            scorefxn,
            mutations=mutations,
            center_residue_ids=target_ids,
            ligand_names=(args.ligand_name,),
            radius_a=args.radius,
        )

        row = {
            "Complex": args.complex_name,
            "Combination": combo_name,
            "WT_Energy": round(wt_score.total_score, 3),
            "Mutant_Energy": round(mut_score.total_score, 3),
            "ddG_Total": round(mut_score.total_score - wt_score.total_score, 3),
            "WT_Binding_dG": round(wt_score.binding_dg, 3),
            "Mut_Binding_dG": round(mut_score.binding_dg, 3),
            "ddG_Binding": round(mut_score.binding_dg - wt_score.binding_dg, 3),
        }
        for site, mut in zip(site_labels, mut_aas_1):
            row[f"{site}_Mut"] = mut
        rows.append(row)

        if args.checkpoint_every and counter % args.checkpoint_every == 0:
            checkpoint = out_csv.with_suffix(".checkpoint.csv")
            write_rows(checkpoint, rows, site_labels)
            print(f"[checkpoint] {len(rows)} rows -> {checkpoint}")

    rows.sort(key=lambda row: row["ddG_Binding"])
    write_rows(out_csv, rows, site_labels)
    print(f"[done] wrote {len(rows)} rows -> {out_csv}")


if __name__ == "__main__":
    main()
