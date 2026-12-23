#!/usr/bin/env python3
"""Plot the SeqB or paired Mut1 three-site landscape from complete scan tables."""

import argparse
from pathlib import Path

from rank_variants import paired_rows, read_scores


def landscape(four_bi, trp):
    """Plot full scans and use the study's criteria for the ten highlighted variants."""
    total, binding = zip(*four_bi.values())
    if trp is None:
        # The SeqB figure and ranking table use different weights.
        colors = [a + 4 * b for a, b in four_bi.values()]
        rank = {key[0]: round(a + 5 * b, 3) for key, (a, b) in four_bi.items()}
        selected = sorted(rank.items(), key=lambda pair: pair[1])[:10]
        return total, binding, colors, selected
    qualified = paired_rows(four_bi, trp, ["Combination"], single=False)
    rank = {row["Combination"]: row["Specificity_Gap"] for row in qualified}
    selected = sorted(rank.items(), key=lambda pair: pair[1], reverse=True)[:10]
    return binding, [trp[key][1] for key in four_bi], total, selected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--four-bi", required=True, type=Path, help="Complete 4BI combinations CSV.")
    parser.add_argument("--trp", type=Path, help="Matching Trp CSV for the second round.")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

    four_bi = read_scores(args.four_bi, ["Combination"])
    trp = read_scores(args.trp, ["Combination"]) if args.trp else None
    x, y, color, selected = landscape(four_bi, trp)
    if trp:
        xlim = ylim = (-5, 20)
        limits = (-10, 30)
        xlabel, ylabel = "4BI binding score change", "Trp binding score change"
        legend, criterion = "4BI total score change", "Gap"
    else:
        xlim, ylim = (-8, 20), (-12, 6)
        limits = (-50, 60)
        xlabel, ylabel = "Total score change", "4BI binding score change"
        legend, criterion = "Total change + 4 × binding change", "Joint fitness"

    cmap = LinearSegmentedColormap.from_list("screen", ["#5197A5", "#D3D3D3", "#D55E4E"])
    norm = TwoSlopeNorm(vcenter=0, vmin=limits[0], vmax=limits[1])
    fig = plt.figure(figsize=(10.8, 5.6), layout="constrained")
    grid = fig.add_gridspec(1, 2, width_ratios=(1.2, 1))
    ax, listing = fig.add_subplot(grid[0]), fig.add_subplot(grid[1])
    points = ax.scatter(x, y, c=color, cmap=cmap, norm=norm, s=26, edgecolors="black",
                        linewidths=0.2, alpha=0.8, zorder=2)
    ax.axhline(0, linestyle="--", color="#666666", lw=1)
    ax.axvline(0, linestyle="--", color="#666666", lw=1)
    ax.set(xlabel=xlabel + " (REU)", ylabel=ylabel + " (REU)", xlim=xlim, ylim=ylim)
    fig.colorbar(points, ax=ax, orientation="horizontal", aspect=45, pad=0.06,
                 label=legend + " (REU)")
    # Show the variant names beside the plot so overlapping points do not hide labels.
    listing.axis("off")
    listing.set(xlim=(0, 1), ylim=(0, 1))
    listing.text(0.03, 0.92, "Combination", weight="bold")
    listing.text(0.96, 0.92, criterion, ha="right", weight="bold")
    listing.plot([0.03, 0.96], [0.89, 0.89], color="#5197A5")
    coords = {key[0]: (a, b) for key, a, b in zip(four_bi, x, y, strict=True)}
    for idx, (name, value) in enumerate(selected):
        ax.scatter(*coords[name], s=75, facecolors="none", edgecolors="#092537", lw=1.4, zorder=3)
        y_pos = 0.83 - 0.075 * idx
        listing.text(0.03, y_pos, name, family="monospace")
        listing.text(0.96, y_pos, f"{value:.3f}", ha="right", family="monospace")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out, dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
