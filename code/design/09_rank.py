"""Reproduce the combined screen and write monomer jobs for AlphaFold Server."""

import argparse
import json
from pathlib import Path

import pandas as pd

from settings import ROOT


def screen(df):
    if df.Custom_ID.isna().any() or df.Custom_ID.str.upper().duplicated().any():
        raise ValueError("Every design must have exactly one unique Custom_ID")
    # Calculate the median over the full input before applying any score gate.
    mask_docking = (
        (df["Smina_Rigid_Score"] < -0.5)
        & (df["Smina_Flex_Score"] < -0.5)
        & (df["GNINA_Vina_Score"] < -0.5)
    )
    mask_cnn = df["CNN_Pose_Score"] > 0.7
    stability_threshold = df["Rosetta_Energy_Drop"].median()
    mask_stability = df["Rosetta_Energy_Drop"] <= stability_threshold
    selected = df[mask_docking & mask_cnn & mask_stability].copy()
    selected["AF3_Weighted_Score"] = (
        0.2 * selected["CNN_Pose_Score"]
        + 0.3 * selected["Smina_Rigid_Score"].abs() / 10
        + 0.5 * selected["Smina_Flex_Score"].abs() / 10
    )
    print(f"{len(selected)} of {len(df)} passed. Median score change: {stability_threshold:.7f} REU.")
    return selected.sort_values("AF3_Weighted_Score", ascending=False).head(30)


def server_request(row):
    return {
        "name": row.Custom_ID, "modelSeeds": [],
        "sequences": [{"proteinChain": {
            "sequence": row.Rosetta_Optimized_Sequence, "count": 1, "useStructureTemplate": True,
        }}],
        "dialect": "alphafoldserver", "version": 1,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--master", type=Path, default=ROOT / "AAA_FINAL_MASTER_ALL_SCORES_MERGED.csv")
    args = cli.parse_args()
    ranked = screen(pd.read_csv(args.master))
    ROOT.mkdir(parents=True, exist_ok=True)
    ranked.to_csv(ROOT / "Top_30_for_AlphaFold3_Weighted.csv", index=False)
    requests = [server_request(row) for row in ranked.itertuples()]
    (ROOT / "af3_requests.json").write_text(json.dumps(requests, indent=2), encoding="utf-8")
