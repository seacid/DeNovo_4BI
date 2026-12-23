#!/usr/bin/env python3
"""Compare the 4BI and Trp scores for the SPE co-fold and redocking panels."""

import argparse
import csv
import math
from pathlib import Path
import re


LABELS = {
    "ddG_Binding": "Binding score change from Mut1 (REU)",
    "Smina_Flex_dG": "Flexible docking score (kcal/mol)",
    "Smina_Rigid_dG": "Rigid docking score (kcal/mol)",
}


def read_panel(path, metric):
    """Align SPE numbers independently of input order and preserve unscored cells."""
    values = {}
    with path.open(newline="", encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle):
            match = re.match(r"^SPE(\d+)(?:$|[-_])", row["Mutant_Name"], re.I)
            if not match:
                continue
            number = int(match[1])
            ligand = row["Ligand"].strip().upper().replace("-", "")
            if ligand not in {"4BI", "TRP"} or (number, ligand) in values:
                raise ValueError(f"Unexpected or repeated ligand for SPE{number}: {ligand}")
            raw = row[metric].strip()
            score = float(raw) if raw else math.nan
            # Legacy docking logs used 99.9 as a failed-job marker.
            if metric.startswith("Smina") and score == 99.9:
                score = math.nan
            values[number, ligand] = score
    if not values:
        raise ValueError(f"No SPE entries in {path}")
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scores", type=Path, required=True)
    parser.add_argument("--metric", required=True, choices=LABELS)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    values = read_panel(args.scores, args.metric)
    numbers = sorted({n for n, _ in values})
    x = np.arange(len(numbers))
    fig, ax = plt.subplots(figsize=(max(7.5, 0.8 * len(numbers)), 4.8), layout="constrained")
    for key, label, offset, color in (("4BI", "4BI", -0.19, "#4C72B0"), ("TRP", "Trp", 0.19, "#D55E4E")):
        scores = np.array([values.get((n, key), np.nan) for n in numbers])
        valid = np.isfinite(scores)
        ax.bar(x[valid] + offset, scores[valid], 0.36, label=label, color=color, edgecolor="black", lw=0.6)
        for pos in x[~valid]:
            ax.annotate("NA", (pos + offset, 0), xytext=(0, 4), textcoords="offset points",
                        ha="center", fontsize=7, color="#555555")
    ax.axhline(0, color="black", lw=0.9)
    ax.set_xticks(x, [f"SPE{n}" for n in numbers], rotation=35, ha="right")
    ax.set_ylabel(LABELS[args.metric])
    ax.spines[["right", "top"]].set_visible(False)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.06), ncol=2, frameon=False)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out, dpi=350, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
