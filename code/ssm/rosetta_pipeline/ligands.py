"""Ligand params templates used by the Rosetta mutation pipeline."""

from pathlib import Path


# The archived 4BI model sums to -1.27 e.
FOUR_BI_HEAVY_PARAMS = """NAME {name}
IO_STRING {name} Z
TYPE LIGAND
AA UNK
ATOM  C6  aroC  X   -0.08
ATOM  C5  aroC  X   -0.08
ATOM  C4  aroC  X   -0.08
ATOM  C3  aroC  X   -0.08
ATOM  C2  aroC  X   -0.08
ATOM  C1  aroC  X   -0.08
ATOM BR1  Br    X   -0.06
ATOM  N1  Ntrp  X   -0.57
ATOM  C8  aroC  X   -0.08
ATOM  C7  aroC  X   -0.08
BOND_TYPE BR1   C1  1
BOND_TYPE  C1   C2  2
BOND_TYPE  C2   C3  1
BOND_TYPE  C3   C4  2
BOND_TYPE  C4   C5  1
BOND_TYPE  C5   C6  2
BOND_TYPE  C6   C7  1
BOND_TYPE  C7   C8  2
BOND_TYPE  C8   N1  1
BOND_TYPE  C6   C1  1
BOND_TYPE  N1   C5  1
NBR_ATOM  C6
NBR_RADIUS 3.895930
ICOOR_INTERNAL    C6     0.000000    0.000000    0.000000   C6    C5    C4
ICOOR_INTERNAL    C5     0.000000  179.999999    1.397846   C6    C5    C4
ICOOR_INTERNAL    C4     0.000000   57.268210    1.400636   C5    C6    C4
ICOOR_INTERNAL    C3    -0.004668   62.254159    1.398139   C4    C5    C6
ICOOR_INTERNAL    C2     0.006126   58.983374    1.393581   C3    C4    C5
ICOOR_INTERNAL    C1    -0.006099   59.551133    1.400318   C2    C3    C4
ICOOR_INTERNAL   BR1  -179.998050   60.911167    1.893719   C1    C2    C3
ICOOR_INTERNAL    N1   179.999797   72.707495    1.377289   C5    C6    C4
ICOOR_INTERNAL    C8    -0.002112   69.749498    1.368742   N1    C5    C6
ICOOR_INTERNAL    C7     0.002076   72.231141    1.375833   C8    N1    C5
"""


# All archived Trp parameters carry zero partial charge.
TRP_PARAMS = """IO_STRING TRX X
TYPE LIGAND
AA UNK
ATOM  C7   aroC  X   0.00
ATOM  C6   aroC  X   0.00
ATOM  C5   aroC  X   0.00
ATOM  C10  aroC  X   0.00
ATOM  C9   aroC  X   0.00
ATOM  C8   aroC  X   0.00
ATOM  C3   aroC  X   0.00
ATOM  C4   aroC  X   0.00
ATOM  N2   Ntrp  X   0.00
ATOM  C2   CH2   X   0.00
ATOM  C1   CH1   X   0.00
ATOM  N1   Nbb   X   0.00
ATOM  C11  COO   X   0.00
ATOM  O1   OOC   X   0.00
ATOM  O2   OH    X   0.00
ATOM  H8   Haro  X   0.00
ATOM  H9   Haro  X   0.00
ATOM  H10  Haro  X   0.00
ATOM  H11  Haro  X   0.00
ATOM  H6   Haro  X   0.00
ATOM  H7   Haro  X   0.00
ATOM  H4   Hapo  X   0.00
ATOM  H5   Hapo  X   0.00
ATOM  H3   Hapo  X   0.00
ATOM  H1   Hpol  X   0.00
ATOM  H2   Hpol  X   0.00
ATOM  H12  Hpol  X   0.00
BOND_TYPE  C7   C6  2
BOND_TYPE  C6   C5  1
BOND_TYPE  C5  C10  2
BOND_TYPE C10   C9  1
BOND_TYPE  C9   C8  2
BOND_TYPE  C8   C7  1
BOND_TYPE C10   C3  1
BOND_TYPE  C3   C4  2
BOND_TYPE  C4   N2  1
BOND_TYPE  N2   C5  1
BOND_TYPE  C3   C2  1
BOND_TYPE  C2   C1  1
BOND_TYPE  C1   N1  1
BOND_TYPE  C1  C11  1
BOND_TYPE C11   O1  2
BOND_TYPE C11   O2  1
BOND_TYPE  C6   H8  1
BOND_TYPE  C7   H9  1
BOND_TYPE  C8  H10  1
BOND_TYPE  C9  H11  1
BOND_TYPE  C4   H6  1
BOND_TYPE  N2   H7  1
BOND_TYPE  C2   H4  1
BOND_TYPE  C2   H5  1
BOND_TYPE  C1   H3  1
BOND_TYPE  N1   H1  1
BOND_TYPE  N1   H2  1
BOND_TYPE  O2  H12  1
NBR_ATOM C7
NBR_RADIUS 5.200000
ICOOR_INTERNAL    C7     0.000000    0.000000    0.000000   C7    C6    C5
ICOOR_INTERNAL    C6     0.000000  179.999999    1.390000   C7    C6    C5
ICOOR_INTERNAL    C5     0.000000   60.000000    1.390000   C6    C7    C5
ICOOR_INTERNAL   C10   180.000000   60.000000    1.390000   C5    C6    C7
ICOOR_INTERNAL    C9   180.000000   60.000000    1.390000   C10   C5    C6
ICOOR_INTERNAL    C8   180.000000   60.000000    1.390000   C9    C10   C5
ICOOR_INTERNAL    C3   180.000000   60.000000    1.390000   C10   C5    C6
ICOOR_INTERNAL    C4   180.000000   72.000000    1.370000   C3    C10   C5
ICOOR_INTERNAL    N2   180.000000   70.000000    1.380000   C4    C3    C10
ICOOR_INTERNAL    C2   180.000000   65.000000    1.510000   C3    C10   C5
ICOOR_INTERNAL    C1   180.000000   60.000000    1.520000   C2    C3    C10
ICOOR_INTERNAL    N1   180.000000   60.000000    1.470000   C1    C2    C3
ICOOR_INTERNAL   C11   180.000000   60.000000    1.510000   C1    C2    C3
ICOOR_INTERNAL    O1   180.000000   60.000000    1.220000   C11   C1    C2
ICOOR_INTERNAL    O2   180.000000   60.000000    1.310000   C11   C1    C2
ICOOR_INTERNAL    H8   180.000000   60.000000    1.080000   C6    C5    C10
ICOOR_INTERNAL    H9   180.000000   60.000000    1.080000   C7    C6    C5
ICOOR_INTERNAL   H10   180.000000   60.000000    1.080000   C8    C7    C6
ICOOR_INTERNAL   H11   180.000000   60.000000    1.080000   C9    C10   C5
ICOOR_INTERNAL    H6   180.000000   54.000000    1.080000   C4    C3    C10
ICOOR_INTERNAL    H7   180.000000   55.000000    1.010000   N2    C4    C3
ICOOR_INTERNAL    H4   180.000000   60.000000    1.090000   C2    C3    C10
ICOOR_INTERNAL    H5   180.000000   60.000000    1.090000   C2    C3    H4
ICOOR_INTERNAL    H3   180.000000   60.000000    1.090000   C1    C2    C3
ICOOR_INTERNAL    H1   180.000000   60.000000    1.010000   N1    C1    C2
ICOOR_INTERNAL    H2   180.000000   60.000000    1.010000   N1    C1    H1
ICOOR_INTERNAL   H12   180.000000   60.000000    0.960000   O2    C11   C1"""


def add_params_arguments(parser):
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--params", type=Path, help="Rosetta parameter file for this ligand.")
    source.add_argument(
        "--archive-params", action="store_true",
        help="Use the original model for LIG (4BI) or TRX (tryptophan).",
    )


def select_params(output_dir, ligand_name, params, archive):
    """Write the original model in the run directory or locate supplied parameters."""
    if not archive:
        path = Path(params).resolve(strict=True)
        if not path.is_file():
            raise ValueError(f"Expected a parameter file: {path}")
        return path
    if ligand_name == "LIG":
        template = FOUR_BI_HEAVY_PARAMS.format(name="LIG")
    elif ligand_name == "TRX":
        template = TRP_PARAMS
    else:
        raise ValueError("Archive mode requires --ligand-name LIG or TRX.")
    path = output_dir / f"archive_{ligand_name}.params"
    if path.exists() and path.read_text(encoding="ascii") != template:
        raise FileExistsError(f"Different parameters already exist at {path}")
    if not path.exists():
        path.write_text(template, encoding="ascii")
    return path
