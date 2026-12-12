"""Extract the homepage time-course data from the published hourly courses.

The website chart reads `public/data/tdp43-courses.json`. This script
rebuilds that file from the Experiment 03 and 04 result tables. It uses
only the Python standard library and writes into a new directory.
"""

import argparse
import csv
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
LEAK = ROOT / "experiments/tdp43-nuclear-leak/results/courses.csv"
STMN2 = ROOT / "experiments/tdp43-stmn2-recovery/results/courses.csv"

# Branch name in the CSV, file it is read from, label on the website.
BRANCHES = (
    ("loss50", LEAK, "Production ×0.5"),
    ("loss25", LEAK, "Production ×0.25"),
    ("leak3", LEAK, "Pore leak ×3"),
    ("leak10", LEAK, "Pore leak ×10"),
    ("return", STMN2, "×0.5, then restored"),
)

# Column, label, unit. "ratio" is the branch divided by its matched control
# at the same hour; "share" is a value whose control is 1.00%.
READOUTS = (
    ("tdp_nuclear", "Nuclear TDP-43", "ratio"),
    ("tdp_cytoplasmic", "Cytoplasmic TDP-43", "ratio"),
    ("tdp_total", "Total TDP-43", "ratio"),
    ("aggregates", "TDP-43 aggregates", "ratio"),
    ("stmn2_mrna", "STMN2 mRNA", "ratio"),
    ("stmn2_body", "STMN2 protein, cell body", "ratio"),
    ("regrowth", "Regrowth support index", "ratio"),
    ("kcnq_wt_soma", "Normal KCNQ2 channels, soma", "ratio"),
    ("kcnq_delta_share", "KCNQ2 RNA without exon 5", "share"),
)


def keep(hour):
    """Every hour for the first two days of a change, then every third hour."""
    return hour <= 72 or hour % 3 == 0 or (192 <= hour <= 240)


def read(path, branch):
    with path.open(newline="", encoding="utf-8") as handle:
        rows = [row for row in csv.DictReader(handle) if row["branch"] == branch]
    if not rows:
        raise SystemExit(f"{path}: no rows for branch {branch}")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path,
                        help="new directory for tdp43-courses.json")
    output = parser.parse_args().output
    output.mkdir(parents=True, exist_ok=False)

    data = {
        "source": [
            "experiments/tdp43-nuclear-leak/results/courses.csv",
            "experiments/tdp43-stmn2-recovery/results/courses.csv",
        ],
        "time": "hours after the time label 2528 h; changes start at 24 h",
        "readouts": [
            {"key": key, "label": label, "unit": unit}
            for key, label, unit in READOUTS
        ],
        "branches": [],
    }
    for name, path, label in BRANCHES:
        rows = [row for row in read(path, name) if keep(int(row["hours_after_2528h"]))]
        series = {}
        for key, _, _ in READOUTS:
            if key in rows[0]:
                series[key] = [round(float(row[key]), 6) for row in rows]
        data["branches"].append({
            "key": name,
            "label": label,
            "hours": [int(row["hours_after_2528h"]) for row in rows],
            "series": series,
        })

    target = output / "tdp43-courses.json"
    target.write_text(json.dumps(data, separators=(",", ":")) + "\n",
                      encoding="utf-8", newline="\n")
    print(target)


if __name__ == "__main__":
    main()
