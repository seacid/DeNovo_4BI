#!/usr/bin/env python3
"""Compare Chai-1 SPE co-folds with ligand-matched Mut1 parents in one Rosetta run."""

import argparse
import csv
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from rosetta_pipeline.ligands import select_params
from rosetta_pipeline.pdb_tools import standardize_ligand_pdb
from rosetta_pipeline.rosetta_core import init_pyrosetta, prepare_baseline_pose, score_pose


LIGANDS = {
    "4-BI": ("LIG", ("LIG", "4BI", "UNL")),
    "Trp": ("TRX", ("TRX", "TRP", "UNL", "LIG")),
}


def discover(folder):
    """Pair models by SPE number, independently of the filesystem order."""
    pairs = {}
    for path in folder.iterdir():
        match = re.fullmatch(r"SPE(\d+)[-_](4-?BI|TRP|TRX)\.pdb", path.name, re.I)
        if not match or not path.is_file():
            continue
        model = int(match[1])
        ligand = "4-BI" if match[2].startswith("4") else "Trp"
        pair = pairs.setdefault(model, {})
        if ligand in pair:
            raise ValueError(f"Multiple PDBs for SPE{model} with {ligand}")
        pair[ligand] = path
    if not pairs:
        raise ValueError(f"No SPE co-fold PDBs in {folder}")
    for model, pair in pairs.items():
        if pair.keys() != LIGANDS.keys():
            raise ValueError(f"SPE{model} needs both a 4BI and a Trp PDB.")
    return dict(sorted(pairs.items()))


def evaluate_pair(pair, directory, pyrosetta, scorefxn):
    scores = {}
    sequences = set()
    for target, (name, aliases) in LIGANDS.items():
        prepared = directory / f"{name}.pdb"
        standardize_ligand_pdb(pair[target], prepared, name, aliases)
        pose = pyrosetta.pose_from_file(str(prepared))
        sequences.add("".join(
            pose.residue(i).name1() for i in range(1, pose.total_residue() + 1)
            if pose.residue(i).is_protein()
        ))
        baseline = prepare_baseline_pose(pose, scorefxn)
        scores[target] = score_pose(baseline, scorefxn, ligand_names=(name,))
    if len(sequences) != 1 or "" in sequences:
        raise ValueError(f"Expected identical protein sequences in {pair}")
    return scores


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--wt-4bi", type=Path, required=True)
    parser.add_argument("--wt-trp", type=Path, required=True)
    parser.add_argument("--models", type=Path, required=True, help="Directory of paired SPE PDBs.")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=111)
    parser.add_argument("--archive-params", action="store_true")
    parser.add_argument("--params-4bi", type=Path, help="4BI parameters with residue name LIG.")
    parser.add_argument("--params-trp", type=Path, help="Trp parameters with residue name TRX.")
    args = parser.parse_args()
    if args.archive_params:
        if args.params_4bi or args.params_trp:
            parser.error("Choose either archived parameters or two external files.")
    elif not (args.params_4bi and args.params_trp):
        parser.error("Supply --params-4bi and --params-trp or choose --archive-params.")

    models = discover(args.models)
    output = args.out.resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    params = [
        select_params(output.parent, "LIG", args.params_4bi, args.archive_params),
        select_params(output.parent, "TRX", args.params_trp, args.archive_params),
    ]
    pyrosetta, scorefxn = init_pyrosetta(params, seed=args.seed)
    rows = []
    parents = {"4-BI": args.wt_4bi, "Trp": args.wt_trp}
    with TemporaryDirectory() as tmp:
        reference = evaluate_pair(parents, Path(tmp), pyrosetta, scorefxn)
        for number, pair in models.items():
            print(f"Scoring SPE{number}")
            for target, score in evaluate_pair(pair, Path(tmp), pyrosetta, scorefxn).items():
                wt = reference[target]
                rows.append({
                    "Mutant_Name": pair[target].stem,
                    "Ligand": target,
                    "WT_Total": round(wt.total_score, 3),
                    "Mut_Total": round(score.total_score, 3),
                    "ddG_Total": round(score.total_score - wt.total_score, 3),
                    "WT_Binding": round(wt.binding_dg, 3),
                    "Mut_Binding": round(score.binding_dg, 3),
                    "ddG_Binding": round(score.binding_dg - wt.binding_dg, 3),
                })
    with output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {len(rows)} rows to {output}")


if __name__ == "__main__":
    main()
