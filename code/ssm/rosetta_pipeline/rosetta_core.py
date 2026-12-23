"""Core PyRosetta protocol shared by SSM and combinatorial scans."""

from dataclasses import dataclass


AA_3_TO_1 = {
    "ALA": "A",
    "CYS": "C",
    "ASP": "D",
    "GLU": "E",
    "PHE": "F",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LYS": "K",
    "LEU": "L",
    "MET": "M",
    "ASN": "N",
    "PRO": "P",
    "GLN": "Q",
    "ARG": "R",
    "SER": "S",
    "THR": "T",
    "VAL": "V",
    "TRP": "W",
    "TYR": "Y",
}

AA_1_TO_3 = {one: three for three, one in AA_3_TO_1.items()}
DEFAULT_TARGET_AAS_3 = [aa for aa in AA_3_TO_1 if aa != "CYS"]


@dataclass
class ScoreRecord:
    total_score: float
    binding_dg: float


def parse_target_aas(value):
    if not value:
        return list(DEFAULT_TARGET_AAS_3)
    tokens = [token.strip().upper() for token in value.replace(";", ",").split(",") if token.strip()]
    parsed = []
    for token in tokens:
        aa = AA_1_TO_3.get(token, token)
        if aa not in AA_3_TO_1 or aa in parsed:
            raise ValueError(f"Unrecognized or duplicate amino acid: {token}")
        parsed.append(aa)
    if not parsed:
        raise ValueError("Select at least one target amino acid.")
    return parsed


def init_pyrosetta(params_paths, seed=111, extra_flags=""):
    import pyrosetta

    # PyRosetta tokenizes its option string on whitespace.
    if any(any(c.isspace() for c in str(path)) for path in params_paths):
        raise ValueError("Use a path without spaces for Rosetta parameter files.")
    params_string = " ".join(str(path) for path in params_paths)
    flags = (
        f"-mute all -constant_seed -jran {seed} "
        f"-extra_res_fa {params_string} "
        f"-load_PDB_components false "
        f"-missing_density_to_jump true "
        f"{extra_flags}"
    ).strip()
    pyrosetta.init(flags)
    return pyrosetta, pyrosetta.get_fa_scorefxn()


def find_unique_ligand_residue(pose, ligand_names=("LIG",)):
    names = {name.strip() for name in ligand_names}
    hits = [
        (idx, pose.residue(idx).name3().strip())
        for idx in range(1, pose.total_residue() + 1)
        if pose.residue(idx).name3().strip() in names
    ]
    if len(hits) != 1:
        raise ValueError(f"Expected exactly one ligand residue in {sorted(names)}, found {hits}")
    return hits[0][0]


def pdb_label(pose, residue_id):
    pdb_info = pose.pdb_info()
    return f"{pdb_info.number(residue_id)}{pdb_info.chain(residue_id)}"


def resolve_target_residue_ids(pose, target_labels):
    target_ids = []
    missing = []
    for label in target_labels:
        label = label.strip()
        pdb_resnum = int(label[:-1])
        chain = label[-1]
        internal_id = pose.pdb_info().pdb2pose(chain, pdb_resnum)
        if internal_id == 0:
            missing.append(label)
        else:
            target_ids.append(internal_id)
    if not target_labels or len(target_ids) != len(set(target_ids)):
        raise ValueError("Supply a nonempty set of distinct residue labels.")
    if any(not pose.residue(idx).is_protein() for idx in target_ids):
        raise ValueError("Each target label must refer to a protein residue.")
    if missing:
        raise ValueError(f"Could not locate target residues in PDB: {missing}")
    return target_ids


def make_neighborhood_selector(center_residue_ids, radius_a):
    from pyrosetta.rosetta.core.select.residue_selector import NeighborhoodResidueSelector, ResidueIndexSelector

    centers = ",".join(str(residue_id) for residue_id in center_residue_ids)
    return NeighborhoodResidueSelector(ResidueIndexSelector(centers), radius_a, True)


def selected_residue_ids(pose, selector):
    subset = selector.apply(pose)
    return [idx for idx in range(1, pose.total_residue() + 1) if subset[idx]]


def repack_and_minimize_subset(pose, scorefxn, movable_residue_ids=None, radius_a=None):
    """Repack globally or around the supplied centers, then minimize chi angles."""
    from pyrosetta.rosetta.core.kinematics import MoveMap
    from pyrosetta.rosetta.core.pack.task import TaskFactory
    from pyrosetta.rosetta.core.pack.task.operation import (
        OperateOnResidueSubset,
        PreventRepackingRLT,
        RestrictToRepacking,
    )
    from pyrosetta.rosetta.core.select.residue_selector import NotResidueSelector
    from pyrosetta.rosetta.protocols.minimization_packing import MinMover, PackRotamersMover

    task_factory = TaskFactory()
    task_factory.push_back(RestrictToRepacking())

    selected_ids = None
    if movable_residue_ids is not None:
        selector = make_neighborhood_selector(movable_residue_ids, radius_a)
        task_factory.push_back(
            OperateOnResidueSubset(PreventRepackingRLT(), NotResidueSelector(selector))
        )
        selected_ids = set(selected_residue_ids(pose, selector))

    packer = PackRotamersMover(scorefxn, task_factory.create_task_and_apply_taskoperations(pose))
    packer.apply(pose)

    movemap = MoveMap()
    movemap.set_bb(False)
    movemap.set_jump(False)
    if selected_ids is None:
        movemap.set_chi(True)
    else:
        movemap.set_chi(False)
        for residue_id in selected_ids:
            movemap.set_chi(residue_id, True)

    MinMover(movemap, scorefxn, "lbfgs_armijo_nonmonotone", 0.01, True).apply(pose)


def prepare_baseline_pose(pose, scorefxn):
    """Create a common WT baseline with fixed backbone and fixed ligand jump."""
    prepared = pose.clone()
    repack_and_minimize_subset(prepared, scorefxn, movable_residue_ids=None)
    return prepared


def calculate_binding_dg_by_separation(pose, scorefxn, ligand_names=("LIG",), separation_a=500.0):
    """Return E(complex) minus E(separated) in Rosetta energy units."""
    p_clone = pose.clone()
    p_clone.update_residue_neighbors()
    e_complex = scorefxn(p_clone)

    ligand_residue_id = find_unique_ligand_residue(p_clone, ligand_names)
    from pyrosetta.rosetta.core.id import AtomID
    from pyrosetta.rosetta.numeric import xyzVector_double_t

    move_vector = xyzVector_double_t(float(separation_a), 0.0, 0.0)
    for atom_idx in range(1, p_clone.residue(ligand_residue_id).natoms() + 1):
        atom_id = AtomID(atom_idx, ligand_residue_id)
        p_clone.set_xyz(atom_id, p_clone.xyz(atom_id) + move_vector)

    p_clone.update_residue_neighbors()
    e_separated = scorefxn(p_clone)
    return e_complex - e_separated


def score_pose(pose, scorefxn, ligand_names=("LIG",)):
    return ScoreRecord(
        total_score=scorefxn(pose),
        binding_dg=calculate_binding_dg_by_separation(pose, scorefxn, ligand_names),
    )


def apply_mutations(pose, mutations):
    from pyrosetta.rosetta.protocols.simple_moves import MutateResidue

    for residue_id, aa3 in mutations:
        MutateResidue(residue_id, aa3).apply(pose)


def mutate_repack_minimize_score(
    baseline_pose,
    scorefxn,
    mutations,
    center_residue_ids,
    ligand_names=("LIG",),
    radius_a=6.0,
):
    pose = baseline_pose.clone()
    apply_mutations(pose, mutations)
    repack_and_minimize_subset(pose, scorefxn, movable_residue_ids=center_residue_ids, radius_a=radius_a)
    return pose, score_pose(pose, scorefxn, ligand_names)
