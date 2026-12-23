"""Rank assessed parents and optionally recover the five named study constructs."""

import argparse
from hashlib import sha256
from pathlib import Path

import pandas as pd

from settings import ROOT


def rank(queue, scores):
    parents = queue.copy()
    parents["ID"] = parents.Custom_ID.str.upper()
    scores = scores.copy()
    scores["ID"] = scores.ID.str.upper()
    if "AF3_chain_score" not in scores:
        scores.rename(columns={"AF3_iPTM": "AF3_chain_score"}, inplace=True)
    if set(parents.ID) != set(scores.ID):
        raise ValueError("Provide one set of AF3 scores for each queued parent")
    merged = parents.merge(scores, on="ID", validate="one_to_one")
    return merged.sort_values(
        ["AF3_chain_score", "AF3_4BI_Flex", "CNN_Pose_Score", "Smina_Rigid_Score"],
        ascending=[False, True, False, True],
    ).drop(columns="ID")


# These identifiers refer to the archived study. Independent runs can reuse IDs.
PARENTS = {
    "L_120_Seq_6192": "40912f2b7b56308f631ce8342608f1833b4c8551629eaef4c3fbe521219bef1d",
    "L_120_Seq_6150": "ec7e22ba250479502c351b3286d23cc2a697c6bfd4d03459593770b745ee6b33",
    "L_110_Seq_4235": "0428716bb2b7b3a408893252c2129946b553cb2cef727814ff9bc958287eab86",
    "L_110_Seq_4674": "2f1a8ad941c3b144bb0be5d37e0a4f9d135a667cefb6f89760c9a05d17ef6371",
}
PANEL = [
    ("SeqA", "L_120_Seq_6192", ["A77C"]),
    ("SeqB", "L_120_Seq_6150", ["A36C", "C50A"]),
    ("SeqC", "L_110_Seq_4235", ["A8C", "C49A"]),
    ("SeqD", "L_110_Seq_4674", ["A24C"]),
    ("SeqE", "L_110_Seq_4674", ["A99C"]),
]


def published_panel(ranked):
    """Match the archived monomer records to their sequence-verified parents."""
    lookup = ranked.set_index("Custom_ID", verify_integrity=True)
    rows = []
    for name, parent, edits in PANEL:
        sequence = lookup.loc[parent, "Rosetta_Optimized_Sequence"]
        if sha256(sequence.encode()).hexdigest() != PARENTS[parent]:
            raise ValueError(f"{parent} differs from the archived parent sequence")
        residues = list(sequence)
        for edit in edits:
            i = int(edit[1:-1]) - 1
            if residues[i] != edit[0]:
                raise ValueError(f"{name} parent residue mismatch at {edit}")
            residues[i] = edit[-1]
        rows.append({"Construct": name, "Parent_ID": parent,
                     "Substitutions": "/".join(edits), "Sequence": "".join(residues)})
    return pd.DataFrame(rows)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--scores", type=Path, default=ROOT / "AF3_FINAL_CONSOLIDATED_SCORES.csv")
    cli.add_argument("--published-panel", action="store_true", help="Map the original SeqA-E parents")
    args = cli.parse_args()
    table = rank(pd.read_csv(ROOT / "Top_30_for_AlphaFold3_Weighted.csv"), pd.read_csv(args.scores))
    table.to_csv(ROOT / "af3_ranked.csv", index=False)
    table.head(5).to_csv(ROOT / "ranked_top_five.csv", index=False)
    if args.published_panel:
        published_panel(table).to_csv(ROOT / "final_five.csv", index=False)
