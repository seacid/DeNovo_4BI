#!/usr/bin/env python3
"""Run the notebook's rigid and flexible Smina checks on 4BI and Trp co-folds."""

import argparse
import csv
import glob
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory


def split_complex(pdb, receptor, ligand):
    """Separate protein ATOM records from the small molecule HETATM records."""
    protein, small = [], []
    residues = set()
    for line in pdb.read_text().splitlines(keepends=True):
        if line.startswith(("ATOM  ", "TER")):
            protein.append(line)
        elif line.startswith("HETATM") and line[17:20].strip() in {"LIG", "4BI", "UNL", "TRP", "TRX"}:
            residues.add(line[17:27])
            small.append(line)
    if len(residues) != 1 or not any(line.startswith("ATOM  ") for line in protein):
        raise ValueError(f"Expected protein and one ligand in {pdb}")
    receptor.write_text("".join(protein))
    ligand.write_text("".join(small))


def score(executable, receptor, ligand, flexible):
    cmd = [
        executable, "-r", str(receptor), "-l", str(ligand),
        "--autobox_ligand", str(ligand), "--autobox_add", "4.0",
        "--exhaustiveness", "8", "--cpu", "8" if flexible else "1",
    ]
    if flexible:
        cmd.extend(["--flexdist_ligand", str(ligand), "--flexdist", "3.0"])
    result = subprocess.run(cmd, capture_output=True, text=True, check=True)
    # The first Smina row reports the best pose for the current mode.
    for line in result.stdout.splitlines():
        match = re.match(r"^\s*1\s+([-+]?\d+(?:\.\d+)?)\s+", line)
        if match:
            return float(match[1])
    raise ValueError(f"Smina did not return a first-ranked pose for {ligand}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdb-glob", required=True, help="Quoted glob of co-folded PDBs.")
    parser.add_argument("--smina", default="smina")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    paths = sorted(map(Path, glob.glob(args.pdb_glob)))
    if not paths:
        parser.error(f"No PDBs matched {args.pdb_glob}")
    rows = []
    with TemporaryDirectory() as tmp:
        receptor, ligand = Path(tmp) / "protein.pdb", Path(tmp) / "ligand.pdb"
        for pdb in paths:
            name = pdb.stem.upper()
            if "4BI" in name or "4-BI" in name:
                label = "4-BI"
            elif "TRP" in name or "TRX" in name:
                label = "Trp"
            else:
                raise ValueError(f"Label the ligand in the filename: {pdb}")
            print(f"Redocking {pdb.name}")
            split_complex(pdb, receptor, ligand)
            rows.append({
                "Mutant_Name": pdb.stem,
                "Ligand": label,
                "Smina_Rigid_dG": score(args.smina, receptor, ligand, False),
                "Smina_Flex_dG": score(args.smina, receptor, ligand, True),
            })
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {len(rows)} rows to {args.out}")


if __name__ == "__main__":
    main()
