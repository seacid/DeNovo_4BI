"""Extract matched AlphaFold monomer scores and run rigid and flexible Smina docking."""

import argparse
import json
from pathlib import Path

import pandas as pd
from tqdm.auto import tqdm

from docking import prepare_ligands, score_receptor
from settings import ROOT


# Independent file selection in the historical analysis produced different
# indices for coordinates, summary confidences and atom scores. Preserve those
# choices explicitly for replay, in the order (CIF, summary JSON, full JSON).
ARCHIVE_INDICES = {
    "l_100_seq_2634": (4, 2, 4),
    "l_100_seq_2684": (4, 4, 0),
    "l_100_seq_2685": (2, 2, 0),
    "l_100_seq_2858": (1, 1, 0),
    "l_100_seq_2922": (1, 1, 3),
    "l_100_seq_3208": (4, 2, 4),
    "l_100_seq_3694": (4, 4, 1),
    "l_110_seq_4235": (4, 0, 0),
    "l_110_seq_4668": (1, 4, 0),
    "l_110_seq_4674": (0, 2, 2),
    "l_110_seq_4990": (4, 2, 4),
    "l_120_seq_5480": (1, 1, 0),
    "l_120_seq_5503": (0, 3, 3),
    "l_120_seq_6150": (2, 0, 4),
    "l_120_seq_6192": (1, 0, 3),
    "l_130_seq_6866": (0, 0, 4),
    "l_130_seq_7430": (4, 2, 2),
    "l_140_seq_8531": (2, 0, 1),
    "l_150_seq_8972": (3, 0, 0),
    "l_150_seq_9605": (0, 1, 1),
    "l_160_seq_10438": (3, 1, 1),
    "l_160_seq_10661": (4, 0, 1),
    "l_160_seq_10897": (2, 1, 1),
    "l_80_seq_1271": (4, 4, 1),
    "l_80_seq_565": (4, 0, 4),
    "l_90_seq_1414": (4, 3, 1),
    "l_90_seq_2243": (4, 0, 3),
    "l_90_seq_2246": (1, 4, 4),
    "l_90_seq_2295": (1, 4, 4),
    "l_90_seq_2474": (3, 3, 0),
}


def metrics(prefix: str, index: int, atom_index: int | None = None):
    """Read confidence and mean atom-level pLDDT for the selected predictions."""
    if atom_index is None:
        atom_index = index
    summary = json.loads(Path(f"{prefix}_summary_confidences_{index}.json").read_text())
    data = json.loads(Path(f"{prefix}_full_data_{atom_index}.json").read_text())
    values = data["atom_plddts"]
    avg = sum(values) / len(values)
    if 0 < avg <= 1:
        avg *= 100
    # The archived monomer table used the diagonal value under the label AF3_iPTM.
    matrix = summary["chain_pair_iptm"]
    if len(matrix) != 1 or len(matrix[0]) != 1:
        raise ValueError(f"Expected a monomer prediction: {prefix}")
    return {
        "AF3_pLDDT": round(avg, 2), "AF3_chain_score": matrix[0][0],
        "AF3_PTM": summary["ptm"], "AF3_Ranking_Score": summary["ranking_score"],
    }


def assess(source, index, archive=False):
    queue = pd.read_csv(ROOT / "Top_30_for_AlphaFold3_Weighted.csv")
    directory = ROOT / "af3_validation"
    ligands = prepare_ligands(directory)
    results = []
    models = {}
    for cif in source.rglob("*_model_*.cif"):
        name, number = cif.stem.rsplit("_model_", 1)
        key = name.lower().removeprefix("fold_")
        if not number.isdigit() or key not in set(queue.Custom_ID.str.lower()):
            continue
        pair = (key, int(number))
        if pair in models:
            raise ValueError(f"Duplicate AF3 prediction for {pair}")
        models[pair] = cif
    for row in tqdm(queue.itertuples(), total=len(queue), desc="AlphaFold assessment"):
        key = row.Custom_ID.lower()
        structure, summary, atoms = ARCHIVE_INDICES[key] if archive else (index, index, index)
        cif = models[key, structure]
        scores = metrics(str(cif).rsplit("_model_", 1)[0], summary, atoms)
        scores.update({"AF3_Model_Index": structure, "AF3_Summary_Index": summary,
                       "AF3_Atom_Index": atoms})
        x, y, z = map(float, row.Center_XYZ.split(","))
        docking = score_receptor(cif, directory / row.Custom_ID, ligands, af3_center=(x, y, z))
        results.append({"ID": row.Custom_ID.upper(), **scores, **docking})
    pd.DataFrame(results).to_csv(ROOT / "AF3_FINAL_CONSOLIDATED_SCORES.csv", index=False)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--source", type=Path, default=ROOT / "af3_results")
    group = cli.add_mutually_exclusive_group()
    group.add_argument("--model-index", type=int, default=0)
    group.add_argument("--archive-indices", action="store_true",
                       help="Reproduce per-file indices from the original 30-job archive")
    args = cli.parse_args()
    assess(args.source, args.model_index, args.archive_indices)
