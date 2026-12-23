#!/usr/bin/env python3
"""Summarize SSM CSV by residue position to choose combinatorial sites."""

import argparse
import csv
from pathlib import Path
import statistics
from math import isfinite


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ssm-csv", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--top", type=int, default=20)
    parser.add_argument("--metric", default="ddG_Binding")
    return parser.parse_args()


def main():
    args = parse_args()
    groups = {}
    with Path(args.ssm_csv).open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            try:
                value = float(row[args.metric])
            except (KeyError, TypeError, ValueError) as exc:
                raise ValueError(f"Invalid value in {args.metric}") from exc
            if not isfinite(value):
                raise ValueError(f"Non-finite value in {args.metric}")
            groups.setdefault(row["Position"], []).append((value, row))

    summaries = []
    for position, items in groups.items():
        values = [value for value, _ in items]
        best_value, best_row = min(items, key=lambda item: item[0])
        summaries.append(
            {
                "Position": position,
                "Internal_ID": best_row.get("Internal_ID", ""),
                "WT_AA_1": best_row.get("WT_AA_1", ""),
                "Best_Mut_AA": best_row.get("Mut_AA", ""),
                f"Best_{args.metric}": round(best_value, 3),
                f"Median_{args.metric}": round(statistics.median(values), 3),
                f"Mean_{args.metric}": round(sum(values) / len(values), 3),
                "N_Mutations": len(values),
            }
        )

    summaries.sort(key=lambda row: row[f"Best_{args.metric}"])
    summaries = summaries[: args.top]

    fieldnames = [
        "Position",
        "Internal_ID",
        "WT_AA_1",
        "Best_Mut_AA",
        f"Best_{args.metric}",
        f"Median_{args.metric}",
        f"Mean_{args.metric}",
        "N_Mutations",
    ]
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(summaries)
    print(f"[done] wrote {len(summaries)} rows -> {out}")


if __name__ == "__main__":
    main()
