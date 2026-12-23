#!/usr/bin/env python3
"""Render a position-ordered SSM matrix with the parent residue marked in each column."""

import argparse
import csv
from pathlib import Path


# Union of sites within 5 angstroms of 4BI in SeqB or of Trp in Mut1.
POCKET = (6, 10, 13, 14, 23, 24, 27, 43, 44, 46, 47, 50, 51, 54, 56, 60, 82, 83, 84, 92, 120)


def read_matrix(path, metric, pocket=False):
    import numpy as np

    positions, cells = {}, {}
    with path.open(newline="", encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle):
            index = int(row["Internal_ID"])
            label = (row["Position"], row["WT_AA_1"])
            key = (index, row["Mut_AA"])
            if positions.setdefault(index, label) != label or key in cells:
                raise ValueError(f"Conflicting or duplicate record at {key}")
            cells[key] = float(row[metric])
    if not positions:
        raise ValueError(f"No SSM records in {path}")
    # Follow the original row order. Display only sites present in the scan.
    aas = list("PGAVILMFWYSTNQHDERK")
    if any(aa == "C" for _, aa in cells) or any(wt == "C" for _, wt in positions.values()):
        aas.append("C")
    ordered = POCKET if pocket else sorted(positions)
    if missing := set(ordered).difference(positions):
        raise ValueError(f"Missing study panel positions: {sorted(missing)}")
    matrix = np.array([
        [cells.get((i, aa), np.nan) for i in ordered] for aa in aas
    ])
    return matrix, aas, [positions[i] for i in ordered]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ssm-csv", type=Path, required=True)
    parser.add_argument("--metric", choices=["ddG_Binding", "ddG_Total"], default="ddG_Binding")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--pocket-panel", action="store_true",
                        help="Display the 21 positions used in the study pocket panel.")
    args = parser.parse_args()

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap

    matrix, aas, sites = read_matrix(args.ssm_csv, args.metric, args.pocket_panel)
    limit = 5.0 if args.metric == "ddG_Binding" else 50.0
    cmap = LinearSegmentedColormap.from_list("SSM", ["#5197A5", "#D3D3D3", "#D55E4E"])
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.weight": "bold", "axes.labelweight": "bold", "pdf.fonttype": 42,
        "svg.fonttype": "none", "axes.grid": False,
    })
    if args.pocket_panel:
        fig = plt.figure(figsize=(3.0, 3.3))
        ax = fig.add_axes([0.08, 0.145, 2.044 / 3.0, 0.82])
        cax = fig.add_axes([0.82, 0.27, 0.026, 0.56])
    else:
        fig = plt.figure(figsize=(16, 3.1))
        ax = fig.add_axes([0.028, 0.18, 0.864, 0.80])
        cax = fig.add_axes([0.915, 0.28, 0.007, 0.58])
    image = ax.pcolormesh(matrix, cmap=cmap, vmin=-limit, vmax=limit, linewidth=0)
    ax.invert_yaxis()
    for i, (_, wt) in enumerate(sites):
        if wt in aas:
            j = aas.index(wt)
            ax.add_patch(plt.Rectangle((i, j), 1, 1, color="#E0E0E0"))
            ax.text(i + 0.5, j + 0.5, wt, ha="center", va="center", fontsize=6.2 if args.pocket_panel else 7)
    labels = [label[:-1] if label.endswith("A") else label for label, _ in sites]
    ax.set_xticks([i + 0.5 for i in range(len(sites))])
    ax.set_xticklabels(labels, rotation=90, fontsize=6.5)
    ax.set_yticks([i + 0.5 for i in range(len(aas))])
    ax.set_yticklabels(aas, fontsize=7 if args.pocket_panel else 9)
    for spine in ax.spines.values():
        spine.set_visible(False)
    bar = fig.colorbar(image, cax=cax)
    bar.ax.tick_params(labelsize=7 if args.pocket_panel else 9)
    bar.set_label(f"{args.metric} (REU)", fontsize=8, labelpad=7)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out, dpi=350, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {len(sites)} columns to {args.out}")


if __name__ == "__main__":
    main()
