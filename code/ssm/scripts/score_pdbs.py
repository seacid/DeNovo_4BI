#!/usr/bin/env python3
"""Score existing Chai/AF PDBs with the same local Rosetta protocol."""

import argparse
import csv
import glob
from pathlib import Path
import sys


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))

from rosetta_pipeline.ligands import add_params_arguments, select_params
from rosetta_pipeline.pdb_tools import standardize_ligand_pdb
from rosetta_pipeline.rosetta_core import (
    init_pyrosetta,
    prepare_baseline_pose,
    repack_and_minimize_subset,
    resolve_target_residue_ids,
    score_pose,
)


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdb-glob", required=True, help="Glob for mutant PDBs.")
    parser.add_argument("--wt-pdb", required=True, help="WT/baseline PDB for ddG.")
    parser.add_argument("--out", required=True)
    parser.add_argument("--sites", default="", help="Optional local relaxation labels, e.g. 27A,120A,84A.")
    parser.add_argument("--ligand-name", default="LIG")
    parser.add_argument("--ligand-aliases", default="LIG,4BI,UNL")
    add_params_arguments(parser)
    parser.add_argument("--radius", type=float, default=6.0)
    parser.add_argument("--seed", type=int, default=111)
    parser.add_argument("--extra-flags", default="")
    return parser.parse_args()


def prepare_one(input_pdb, output_dir, ligand_name, ligand_aliases):
    safe_pdb = output_dir / f"prepared_{Path(input_pdb).stem}_{ligand_name}.pdb"
    standardize_ligand_pdb(
        input_pdb,
        safe_pdb,
        ligand_name=ligand_name,
        ligand_aliases=ligand_aliases,
        ligand_chain="B",
        ligand_resseq="1",
    )
    return safe_pdb


def main():
    args = parse_args()
    out_csv = Path(args.out).resolve()
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    ligand_aliases = tuple(alias.strip() for alias in args.ligand_aliases.split(",") if alias.strip())

    params_path = select_params(out_csv.parent, args.ligand_name, args.params, args.archive_params)

    mutant_paths = sorted(glob.glob(args.pdb_glob))
    if not mutant_paths:
        raise SystemExit(f"No PDBs matched {args.pdb_glob}")

    safe_wt = prepare_one(args.wt_pdb, out_csv.parent, args.ligand_name, ligand_aliases)
    pyrosetta, scorefxn = init_pyrosetta([params_path], seed=args.seed, extra_flags=args.extra_flags)

    wt_pose = pyrosetta.pose_from_file(str(safe_wt))
    wt_prepared = prepare_baseline_pose(wt_pose, scorefxn)
    local_site_labels = [site.strip() for site in args.sites.split(",") if site.strip()]
    wt_score = score_pose(wt_prepared, scorefxn, ligand_names=(args.ligand_name,))
    print(
        "[baseline] "
        f"total={wt_score.total_score:.3f} REU | "
        f"binding={wt_score.binding_dg:.3f} REU"
    )

    rows = []
    for idx, pdb_path in enumerate(mutant_paths, 1):
        print(f"[score] {idx}/{len(mutant_paths)} {pdb_path}")
        safe_mut = prepare_one(pdb_path, out_csv.parent, args.ligand_name, ligand_aliases)
        pose = pyrosetta.pose_from_file(str(safe_mut))
        if local_site_labels:
            local_ids = resolve_target_residue_ids(pose, local_site_labels)
            repack_and_minimize_subset(pose, scorefxn, movable_residue_ids=local_ids, radius_a=args.radius)
        else:
            pose = prepare_baseline_pose(pose, scorefxn)
        mut_score = score_pose(pose, scorefxn, ligand_names=(args.ligand_name,))
        rows.append(
            {
                "PDB_File": Path(pdb_path).name,
                "Total_Score": round(mut_score.total_score, 3),
                "Binding_dG": round(mut_score.binding_dg, 3),
                "ddG_Total": round(mut_score.total_score - wt_score.total_score, 3),
                "ddG_Binding": round(mut_score.binding_dg - wt_score.binding_dg, 3),
            }
        )

    with out_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["PDB_File", "Total_Score", "Binding_dG", "ddG_Total", "ddG_Binding"],
        )
        writer.writeheader()
        writer.writerows(rows)
    print(f"[done] wrote {len(rows)} rows -> {out_csv}")


if __name__ == "__main__":
    main()
