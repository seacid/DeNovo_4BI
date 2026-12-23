#!/usr/bin/env python3
"""Rank the SeqB combinations or compare matched Mut1 scans from the two ligands."""

import argparse
import csv
import math
from pathlib import Path


def read_scores(path, keys):
    """Index each mutation once and retain its two parent-relative scores."""
    scores = {}
    with path.open(newline="", encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle):
            name = tuple(row[key] for key in keys)
            if name in scores or not all(name):
                raise ValueError(f"Missing or duplicate variant key in {path}: {name}")
            values = (float(row["ddG_Total"]), float(row["ddG_Binding"]))
            if not all(map(math.isfinite, values)):
                raise ValueError(f"Non-finite score in {path}: {name}")
            scores[name] = values
    if not scores:
        raise ValueError(f"Empty scan: {path}")
    return scores


def paired_rows(four_bi, trp, keys, single):
    """Apply the notebook's two total-score gates and single-site binding gates."""
    if four_bi.keys() != trp.keys():
        raise ValueError(
            f"Unmatched variants: {len(four_bi.keys() - trp.keys())} only in 4BI, "
            f"{len(trp.keys() - four_bi.keys())} only in Trp"
        )
    for name, (total_bi, binding_bi) in four_bi.items():
        total_trp, binding_trp = trp[name]
        if total_bi > 5.0 or total_trp > 5.0:
            continue
        if single and not (binding_bi <= 0.5 and binding_trp > 0.5):
            continue
        yield {
            **dict(zip(keys, name)),
            "ddG_Total_4BI": total_bi,
            "ddG_Binding_4BI": binding_bi,
            "ddG_Total_Trp": total_trp,
            "ddG_Binding_Trp": binding_trp,
            "Specificity_Gap": round(binding_trp - binding_bi, 3),
        }


def write_table(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {len(rows)} rows to {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", required=True, choices=["seqb", "single", "combo"])
    parser.add_argument("--four-bi", required=True, type=Path, help="4BI scan CSV.")
    parser.add_argument("--trp", type=Path, help="Matched Trp scan for single or combo mode.")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    single = args.mode == "single"
    keys = ["Position", "Mut_AA"] if single else ["Combination"]
    four_bi = read_scores(args.four_bi, keys)
    if args.mode == "seqb":
        if args.trp:
            parser.error("SeqB ranking uses only the 4BI combination table.")
        fields = keys + ["ddG_Total", "ddG_Binding", "Joint_Fitness"]
        # The original SeqB notebook uses a factor of five for ranking.
        rows = [
            {"Combination": name[0], "ddG_Total": total, "ddG_Binding": binding,
             "Joint_Fitness": round(total + 5.0 * binding, 3)}
            for name, (total, binding) in four_bi.items()
        ]
        rows.sort(key=lambda row: row["Joint_Fitness"])
    else:
        if not args.trp:
            parser.error("Supply --trp for paired scans.")
        fields = keys + ["ddG_Total_4BI", "ddG_Binding_4BI", "ddG_Total_Trp",
                         "ddG_Binding_Trp", "Specificity_Gap"]
        trp = read_scores(args.trp, keys)
        rows = sorted(paired_rows(four_bi, trp, keys, single),
                      key=lambda row: row["Specificity_Gap"], reverse=True)
        if single:
            # The first row at a position has the largest qualifying gap.
            best = {}
            for row in rows:
                best.setdefault(row["Position"], row)
            write_table(args.out.with_suffix(".sites.csv"), fields, list(best.values()))
    write_table(args.out, fields, rows)


if __name__ == "__main__":
    main()
