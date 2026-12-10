"""Stratification: where on the hold-out PRODIGY's error is larger.

Diagnostic and exploratory throughout (section 7, DECISION 9, 9a and 10).
Everything below was fixed in PREREGISTRATION.md before this script was
written:

  - the set: the whole analysis set, 379 complexes in 320 clusters, not the
    primary group alone (DECISION 9);
  - three strata (DECISION 9, as amended by 9a):
      1. complex type: antibody-antigen, TCR-pMHC, primary (DECISION 11a);
      2. interface size: tertiles of the total number of interface contacts;
      3. predicted affinity: tertiles of PRODIGY's predicted dG;
  - strata are compared in MAE; the mean signed error is shown beside it; R is
    printed for every level and compared with nothing (DECISION 9a, point 1);
  - tertiles are drawn within each complex type and then pooled: within a type
    the complexes are sorted by the stratifying value, ties broken by PDB code
    in alphabetical order, and the complex at position i of n (counting from 0)
    goes to tertile floor(3i / n) (DECISION 9a, point 3);
  - "top" is the most interface contacts for stratum 2 and the strongest
    predicted binding, the most negative dG_pred, for stratum 3;
  - comparisons (DECISION 9a, point 4): for strata 2 and 3 one contrast each,
    MAE of the top tertile minus MAE of the bottom, with a two-sided 95%
    interval; for complex type the three pairwise differences in MAE, read off
    98.3% intervals;
  - no level with fewer than 15 clusters is analysed (DECISION 9).

Every interval is a bootstrap over whole clusters of near-copies (DECISION 14),
10 000 resamples, seed 0, as in Part A. For a difference between two levels,
each level's clusters are resampled on their own, so the two halves of a
difference come from independent draws. No cluster spans two complex types;
near-copies of one cluster can fall into different tertiles, which DECISION 9a
records and does not correct.

PRODIGY's predictions and the measured dG come from results/holdout.csv, the
same values Part A scored. Nothing is fitted here.

Usage:
    .venv/Scripts/python scripts/stratification.py

Writes results/stratification.csv (the figures) and results/strata.csv (which
tertile each complex is in).
"""

from __future__ import annotations

import csv
import random
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from part_a_holdout import (ANALYSIS, BOOTSTRAP_REPEATS, HOLDOUT, SEED,  # noqa: E402
                            cluster_bootstrap, mae, pearson)

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "stratification.csv"
ASSIGNMENT = ROOT / "results" / "strata.csv"

TYPES = ("primary", "antibody", "tcr_pmhc")
TYPE_PAIRS = (("antibody", "primary"), ("tcr_pmhc", "primary"), ("tcr_pmhc", "antibody"))
FLOOR_CLUSTERS = 15

# Stratum name -> (column it is sorted by, tertile that counts as "top").
# Sorting is ascending, so the tertile holding the largest contact counts is 2,
# and the one holding the most negative predicted dG is 0.
TERTILE_STRATA = {
    "interface size": ("ics_total", 2),
    "predicted affinity": ("dg_pred", 0),
}
TERTILE_NAMES = {
    "interface size": {0: "fewest contacts", 1: "middle", 2: "most contacts"},
    "predicted affinity": {0: "strongest predicted", 1: "middle", 2: "weakest predicted"},
}

# DECISION 9a, fixed before any stratum was computed (scripts/part_c_power.py):
# the top-minus-bottom difference in MAE the contrast detects with 80% power.
DETECTABLE = "0.44 to 0.50 kcal/mol (SD from the training set) or 0.67 to 0.76 (SD from Part A)"


# ---------------------------------------------------------------- tertiles

def tertiles(table: pd.DataFrame, column: str) -> pd.Series:
    """Tertile 0, 1 or 2 for every complex, drawn within each complex type.

    Within a type of n complexes, sort by the column and then by PDB code, and
    put the complex at position i into tertile floor(3i / n). Doing this per
    type and pooling means every tertile holds about a third of each type.
    """
    tertile = pd.Series(-1, index=table.index)
    for _, part in table.groupby("complex_type"):
        ordered = part.sort_values([column, "code"], kind="mergesort")
        n = len(ordered)
        for i, label in enumerate(ordered.index):
            tertile[label] = (3 * i) // n
    return tertile


# ---------------------------------------------------------------- bootstrap

def signed_error(predicted: np.ndarray, measured: np.ndarray) -> float:
    """Mean of dg_exp - dg_pred: positive means predicted to bind more strongly
    than measured. Same sign as Part A."""
    return float(np.mean(measured - predicted))


def clusters_of(frame: pd.DataFrame) -> list[np.ndarray]:
    """Row positions of each cluster, clusters in sorted order."""
    frame = frame.reset_index(drop=True)
    return [part.index.to_numpy() for _, part in frame.groupby("cluster", sort=True)]


def difference_interval(first: pd.DataFrame, second: pd.DataFrame,
                        level: float) -> tuple[float, float, float]:
    """MAE(first) - MAE(second), with a percentile interval at this level.

    Each repeat redraws the clusters of the first level, then those of the
    second, from one random stream, and computes the two MAEs on the redrawn
    complexes.
    """
    groups = []
    for frame in (first, second):
        frame = frame.reset_index(drop=True)
        groups.append((clusters_of(frame), frame.dg_pred.to_numpy(), frame.dg_exp.to_numpy()))

    def score(groups_drawn):
        values = []
        for (clusters, predicted, measured), drawn in zip(groups, groups_drawn):
            rows = np.concatenate([clusters[j] for j in drawn])
            values.append(mae(predicted[rows], measured[rows]))
        return values[0] - values[1]

    observed = score([range(len(g[0])) for g in groups])
    rng = random.Random(SEED)
    values = []
    for _ in range(BOOTSTRAP_REPEATS):
        drawn = [[rng.randrange(len(g[0])) for _ in range(len(g[0]))] for g in groups]
        values.append(score(drawn))
    tail = (100 - level) / 2
    low, high = np.percentile(values, [tail, 100 - tail])
    return observed, float(low), float(high)


# ---------------------------------------------------------------- report

def describe(frame: pd.DataFrame, stratum: str, level: str, rows: list[dict]) -> bool:
    """Print MAE and mean signed error with 95% intervals, and R, for one level.

    Returns False, and prints nothing else, if the level is below the floor.
    """
    frame = frame.reset_index(drop=True)
    clusters = frame.cluster.nunique()
    base = {"stratum": stratum, "level": level, "n": len(frame), "clusters": clusters}
    if clusters < FLOOR_CLUSTERS:
        print(f"  {level:20s} {len(frame):3d} complexes, {clusters:3d} clusters:"
              f" below the floor of {FLOOR_CLUSTERS} clusters, not analysed")
        rows.append({**base, "quantity": "below floor, not analysed"})
        return False

    predicted, measured = frame.dg_pred.to_numpy(), frame.dg_exp.to_numpy()
    line = f"  {level:20s} {len(frame):3d} complexes, {clusters:3d} clusters"
    for name, metric, form in (("MAE", mae, ".2f"), ("mean signed error", signed_error, "+.2f")):
        value = metric(predicted, measured)
        low, high, _ = cluster_bootstrap(frame, metric, BOOTSTRAP_REPEATS, SEED)
        line += f"   {name} {value:{form}} [{low:{form}}, {high:{form}}]"
        rows.append({**base, "quantity": name, "value": round(value, 4),
                     "low": round(low, 4), "high": round(high, 4),
                     "interval": "95% cluster bootstrap"})
    r = pearson(predicted, measured)
    print(f"{line}   R {r:.2f} (not compared)")
    rows.append({**base, "quantity": "R (printed, not compared)", "value": round(r, 4)})
    return True


def compare(first: pd.DataFrame, second: pd.DataFrame, stratum: str, label: str,
            level: float, rows: list[dict]) -> None:
    """Print and record one difference in MAE and whether its interval excludes zero."""
    value, low, high = difference_interval(first, second, level)
    reading = "interval excludes 0" if low > 0 or high < 0 else "interval includes 0"
    print(f"  {label:42s} {value:+.2f}   {level:g}% [{low:+.2f}, {high:+.2f}]   {reading}")
    rows.append({"stratum": stratum, "level": label, "n": len(first) + len(second),
                 "clusters": first.cluster.nunique() + second.cluster.nunique(),
                 "quantity": "difference in MAE", "value": round(value, 4),
                 "low": round(low, 4), "high": round(high, 4),
                 "interval": f"{level:g}% cluster bootstrap; {reading}"})


def main() -> int:
    holdout = pd.read_csv(HOLDOUT, usecols=["code", "dg_exp", "dg_pred", "ics_total"])
    table = pd.read_csv(ANALYSIS).merge(holdout, on="code", how="left")
    assert table.dg_pred.notna().all() and table.ics_total.notna().all()
    assert (table.groupby("cluster").complex_type.nunique() == 1).all(), \
        "a cluster spans two complex types"

    print("Stratification of PRODIGY's error on the hold-out analysis set (exploratory)")
    print(f"{len(table)} complexes in {table.cluster.nunique()} clusters, "
          f"bootstrap {BOOTSTRAP_REPEATS} resamples of whole clusters, seed {SEED}")
    print("Mean signed error: positive means predicted to bind more strongly than measured.")
    rows: list[dict] = []

    # Stratum 1: complex type.
    print("\n=== stratum 1: complex type (DECISION 9, 11a) ===")
    print("Its levels were already reported by Part A; the comparisons are new.")
    by_type = {name: table[table.complex_type == name] for name in TYPES}
    analysed = {name: describe(by_type[name], "complex type", name, rows) for name in TYPES}
    print("\n  difference in MAE, three pairs, 98.3% intervals (DECISION 9a, point 4)")
    for first, second in TYPE_PAIRS:
        if analysed[first] and analysed[second]:
            compare(by_type[first], by_type[second], "complex type",
                    f"{first} minus {second}", 98.3, rows)

    # Strata 2 and 3: tertiles drawn within each type.
    assignment = table[["code", "complex_type", "cluster"]].copy()
    for stratum, (column, top) in TERTILE_STRATA.items():
        tertile = tertiles(table, column)
        assignment[f"{stratum} tertile"] = tertile
        names = TERTILE_NAMES[stratum]
        bottom = 2 - top
        print(f"\n=== stratum: {stratum}, tertiles of {column} within each type"
              f" (DECISION 9a) ===")
        for t in range(3):
            part = table[tertile == t]
            low, high = part[column].min(), part[column].max()
            print(f"  tertile {t}: {names[t]}, {column} {low:g} to {high:g}"
                  " (ranges overlap because each type is split on its own)")
        parts = {t: table[tertile == t] for t in range(3)}
        done = {t: describe(parts[t], stratum, names[t], rows) for t in range(3)}
        print("\n  the one contrast: top minus bottom tertile, 95% interval")
        if done[top] and done[bottom]:
            compare(parts[top], parts[bottom], stratum,
                    f"{names[top]} minus {names[bottom]}", 95, rows)

    print(f"\nWhat the contrasts can detect with 80% power (DECISION 9a): {DETECTABLE}.")
    print("Where an interval includes zero, that is the size of difference that was")
    print("not excluded, not evidence that the levels are the same.")

    fields = ["stratum", "level", "n", "clusters", "quantity", "value", "low", "high",
              "interval"]
    with OUT.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    assignment.sort_values("code").to_csv(ASSIGNMENT, index=False)
    print(f"\ntables: {OUT.relative_to(ROOT)}, {ASSIGNMENT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
