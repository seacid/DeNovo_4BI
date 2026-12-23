"""PDB normalization helpers for Rosetta ligand workflows."""

from pathlib import Path


def _clean_atom_name(atom_name):
    return atom_name.replace("_1", " ").replace("_", " ").strip()


def _format_ligand_line(line, ligand_name, chain_id=None, resseq=None):
    record = line[:6]
    serial = line[6:11]
    atom_name = _clean_atom_name(line[12:16])
    altloc = " "
    chain = chain_id or (line[21].strip() if len(line) > 21 else "") or "B"
    residue_number = resseq or (line[22:26].strip() if len(line) > 25 else "") or "1"
    icode = " "
    coords_and_tail = line[30:].rstrip("\n")
    prefix = (
        f"{record:<6}{serial:>5} "
        f"{atom_name:<4}{altloc}{ligand_name:>3} "
        f"{chain:1}{int(residue_number):4d}{icode}   "
    )
    return prefix + coords_and_tail + "\n"


def standardize_ligand_pdb(
    input_pdb,
    output_pdb,
    ligand_name="LIG",
    ligand_aliases=("LIG", "4BI", "UNL"),
    ligand_chain="B",
    ligand_resseq="1",
    drop_unknown_ligand_atoms=False,
    allowed_ligand_atoms=None,
):
    """Rewrite ligand residue columns so PDB residue name and params agree.

    Chai/RDKit-derived PDBs can contain residue fields such as ``4BI2B``.
    Rosetta is strict about PDB columns, so this normalizes the ligand lines
    without changing coordinates.
    """
    input_pdb = Path(input_pdb)
    output_pdb = Path(output_pdb)
    if input_pdb.resolve() == output_pdb.resolve():
        raise ValueError("The prepared PDB must differ from the input PDB.")
    if not 1 <= len(ligand_name) <= 3 or not ligand_name.isalnum():
        raise ValueError("Use a one- to three-character ligand name.")
    aliases = {alias.strip() for alias in ligand_aliases}
    allowed = set(allowed_ligand_atoms or ())
    rewritten = 0
    skipped = 0

    with input_pdb.open("r", encoding="utf-8", errors="replace") as fin, output_pdb.open(
        "w", encoding="utf-8"
    ) as fout:
        for line in fin:
            if line.startswith(("ATOM", "HETATM")):
                resname = line[17:20].strip()
                atom_name = _clean_atom_name(line[12:16])
                # Free tryptophan (HETATM TRP) and protein tryptophan
                # (ATOM TRP) may have the same residue name.
                is_ligand = resname in aliases and line.startswith("HETATM")
                if is_ligand:
                    if drop_unknown_ligand_atoms and allowed and atom_name not in allowed:
                        skipped += 1
                        continue
                    fout.write(
                        _format_ligand_line(
                            line,
                            ligand_name=ligand_name,
                            chain_id=ligand_chain,
                            resseq=ligand_resseq,
                        )
                    )
                    rewritten += 1
                    continue
            fout.write(line)

    if rewritten == 0:
        raise ValueError(
            f"No ligand atoms were rewritten in {input_pdb}. "
            f"Checked aliases: {sorted(aliases)}"
        )
    return {"rewritten_ligand_atoms": rewritten, "skipped_ligand_atoms": skipped}
