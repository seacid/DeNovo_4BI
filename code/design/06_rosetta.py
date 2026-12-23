"""Run the archived proximity-dependent constraints and FastRelax protocol."""

import shlex
from settings import ROOT

import pandas as pd
import pyrosetta
from pyrosetta import pose_from_pdb
from pyrosetta.rosetta.core.scoring.constraints import AtomPairConstraint
from pyrosetta.rosetta.core.scoring.func import HarmonicFunc
from pyrosetta.rosetta.core.id import AtomID
from pyrosetta.rosetta.core.pack.task import TaskFactory
from pyrosetta.rosetta.core.pack.task.operation import IncludeCurrent, OperateOnResidueSubset, PreventRepackingRLT
from pyrosetta.rosetta.core.select.residue_selector import NeighborhoodResidueSelector, NotResidueSelector
from pyrosetta.rosetta.protocols.relax import FastRelax

PARAMS_FILE = ROOT / "ligand/4BI.params"
COMPLEX_DIR = ROOT / "complex_candidates"
CSV_INPUT = ROOT / "rosetta_final_queue.csv"
OUT_DIR = ROOT / "rosetta_results"
CSV_OUTPUT = OUT_DIR / "mac_rosetta_results.csv"


def apply_dynamic_sensors_cst(pose, lig_resnum):
    lig_res = pose.residue(lig_resnum)
    br_idx = lig_res.atom_index("BR1")
    n_idx = lig_res.atom_index("N1")
    c2_idx = lig_res.atom_index("C2")

    cst_count = 0
    for i in range(1, lig_resnum):
        res = pose.residue(i)
        if lig_res.xyz(br_idx).distance(res.xyz(res.nbr_atom())) > 10.0:
            continue

        for o_name in ["O", "OD1", "OD2", "OE1", "OE2", "OH"]:
            if res.has(o_name) and lig_res.xyz(br_idx).distance(res.xyz(o_name)) < 4.5:
                pose.add_constraint(AtomPairConstraint(AtomID(br_idx, lig_resnum), AtomID(res.atom_index(o_name), i),
                                                       HarmonicFunc(3.1, 0.2)))
                cst_count += 1

        if res.name3() in ["ASP", "GLU"]:
            for o_name in ["OD1", "OD2", "OE1", "OE2"]:
                if res.has(o_name) and lig_res.xyz(n_idx).distance(res.xyz(o_name)) < 4.0:
                    pose.add_constraint(AtomPairConstraint(AtomID(n_idx, lig_resnum), AtomID(res.atom_index(o_name), i),
                                                           HarmonicFunc(2.0, 0.2)))
                    cst_count += 1

        if res.name3() in ["PHE", "TYR", "TRP"] and res.has("CG"):
            if lig_res.xyz(c2_idx).distance(res.xyz("CG")) < 5.0:
                pose.add_constraint(AtomPairConstraint(AtomID(c2_idx, lig_resnum), AtomID(res.atom_index("CG"), i),
                                                       HarmonicFunc(3.8, 0.3)))
                cst_count += 1
    return cst_count


def optimize(row, scorefxn):
    name = f"complex_{row.Seq_ID}.pdb"
    pose = pose_from_pdb(str(COMPLEX_DIR / name))
    ligand_resnum = pose.total_residue()
    if pose.residue(ligand_resnum).name3().strip() != "4BI":
        raise ValueError(f"Expected 4BI at the end of {name}")
    count = apply_dynamic_sensors_cst(pose, ligand_resnum)

    # Restrict packing to the ligand neighborhood. FastRelax controls minimization.
    nbr_selector = NeighborhoodResidueSelector()
    nbr_selector.set_focus(str(ligand_resnum))
    nbr_selector.set_distance(8.0)

    freeze_vector = NotResidueSelector(nbr_selector).apply(pose)

    tf = TaskFactory()
    tf.push_back(IncludeCurrent())
    tf.push_back(OperateOnResidueSubset(PreventRepackingRLT(), freeze_vector))

    relax = FastRelax()
    relax.set_scorefxn(scorefxn)
    relax.set_task_factory(tf)
    relax.max_iter(1)

    score_before = scorefxn(pose)
    relax.apply(pose)
    score_after = scorefxn(pose)

    pose.dump_pdb(str(OUT_DIR / f"opt_{name}"))
    return {
        "Seq_ID": row.Seq_ID, "Matched_PDB": name, "Initial_Score": score_before,
        "Final_Score": score_after, "Rosetta_Energy_Drop": score_after - score_before,
        "Constraint_Number": count, "Status": "Success",
    }


def run():
    queue = pd.read_csv(CSV_INPUT)
    OUT_DIR.mkdir(exist_ok=True)
    pyrosetta.init(f"-mute all -extra_res_fa {shlex.quote(str(PARAMS_FILE))}")
    scorefxn = pyrosetta.get_fa_scorefxn()
    scorefxn.set_weight(pyrosetta.rosetta.core.scoring.atom_pair_constraint, 25.0)
    results = {}
    if CSV_OUTPUT.exists():
        results = {r["Seq_ID"]: r for r in pd.read_csv(CSV_OUTPUT).to_dict("records")}
    for row in queue.itertuples():
        if row.Seq_ID in results and (OUT_DIR / f"opt_complex_{row.Seq_ID}.pdb").is_file():
            continue
        results[row.Seq_ID] = optimize(row, scorefxn)
        pd.DataFrame(results.values()).to_csv(CSV_OUTPUT, index=False)
        print(row.Seq_ID, results[row.Seq_ID]["Rosetta_Energy_Drop"])


if __name__ == "__main__":
    run()
