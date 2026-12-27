"""Part C, post hoc: what does pooling the test folds do to the endpoint?

Part C's endpoint (`DECISION 6a`) pools the out-of-fold predictions of all five
test folds and correlates their within-type ranks with the ranks of the actual
errors. Pooling has a side effect that the preregistration did not foresee. If
a test fold happens to hold complexes with larger errors than average, the
training folds hold smaller ones, and any model that has learned the level of
the error from its training folds predicts a little lower for exactly that
test fold. Over the five folds this alone produces a negative correlation, with
no information about any single complex. It is a known property of pooled
cross-validation, not of this forest.

This script measures the effect on the saved predictions. It fits nothing: the
forests' out-of-fold predictions are read from results/part_c_predictions.csv
and results/part_c_ten_features_predictions.csv, and the folds are rebuilt from
the same seeds and checked against the fold sizes the runs recorded.

For each of the four runs it reports, as the mean over the five repeats:

  1. the endpoint recomputed from the saved predictions, which must agree with
     the committed one (the saved predictions are rounded to four decimals);
  2. the same endpoint for a predictor that knows nothing about a complex but
     its type: the mean error of that type in the training folds, which is the
     baseline the secondary R^2 already uses. Inside one test fold and type it
     is a constant, so everything it scores is the side effect described above;
  3. the forest's rank correlation computed inside each cell (one type in one
     test fold) and averaged over the cells, weighted by their size. A cell is
     used if it holds at least three complexes and neither column is constant
     in it. Nothing is pooled across folds, so the side effect cannot enter.
     This is a different quantity from the endpoint and does not replace it;
  4. a reference for both: the forest's predictions shuffled inside each cell,
     2 000 times. Shuffling destroys whatever the forest knows about single
     complexes and keeps the level each fold predicts, so the shuffled endpoint
     shows where an uninformative forest would land on the endpoint's own
     scale. Shuffling ignores clusters of near-copies inside a cell.

**This is post hoc.** The side effect was found in a check on
2026-12-26, which had computed figures 2 and 3 before this script was written.
The preregistered endpoint, its rule and its verdict are unchanged; what this
changes is how a negative endpoint, and the room left for a positive one, may be
read. Exploratory under `DECISION 10`.

Usage:
    .venv/Scripts/python scripts/part_c_pooling_check.py

Writes results/part_c_pooling_check.csv. Takes about a minute.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.model_selection import GroupKFold

sys.path.insert(0, str(Path(__file__).resolve().parent))
from part_c_error_model import (CV_SEEDS, FOLDS, RESOLUTION,  # noqa: E402
                                SENSITIVITY_RESOLUTION, endpoint, load_table, subset)

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
OUT = RESULTS / "part_c_pooling_check.csv"

# run name -> (file stem of its tables, resolution of its subset)
RUNS = {
    "primary run": ("part_c", RESOLUTION),
    "loop-fraction check (section 5.3)": ("part_c", RESOLUTION),
    "3.0 A sensitivity subset (DECISION 3)": ("part_c", SENSITIVITY_RESOLUTION),
    "ten-feature sensitivity set (DECISION 7)": ("part_c_ten_features", RESOLUTION),
}
SHUFFLES = 2000
SHUFFLE_SEED = 0
MIN_CELL = 3


def within_cells(predicted: np.ndarray, actual: np.ndarray, cells: np.ndarray) -> float:
    """Spearman correlation inside each cell, averaged with the cell sizes as weights."""
    values, weights = [], []
    for cell in np.unique(cells):
        rows = cells == cell
        if rows.sum() < MIN_CELL or np.ptp(predicted[rows]) == 0 or np.ptp(actual[rows]) == 0:
            continue
        values.append(stats.spearmanr(predicted[rows], actual[rows]).statistic)
        weights.append(rows.sum())
    return float(np.average(values, weights=weights))


def shuffled_within(values: np.ndarray, cells: np.ndarray,
                    rng: np.random.Generator) -> np.ndarray:
    """A copy of values with the entries of each cell in random order."""
    out = values.copy()
    for cell in np.unique(cells):
        rows = np.flatnonzero(cells == cell)
        out[rows] = values[rng.permutation(rows)]
    return out


def one_run(run_name: str, stem: str, resolution: float, table: pd.DataFrame) -> list[dict]:
    part = subset(table, resolution)          # sorted by code, as the run had it
    saved = pd.read_csv(RESULTS / f"{stem}_predictions.csv")
    saved = saved[saved.run == run_name]
    sizes = pd.read_csv(RESULTS / f"{stem}_folds.csv")
    sizes = sizes[sizes.run == run_name].set_index(["repeat", "fold"]).complexes
    committed = pd.read_csv(RESULTS / f"{stem}.csv")
    committed = float(committed[(committed.run == run_name)
                                & committed.quantity.str.startswith("endpoint")].value.iloc[0])

    actual = part.error.to_numpy()
    types = part.complex_type.to_numpy()
    clusters = part.cluster.to_numpy()
    rng = np.random.default_rng(SHUFFLE_SEED)

    pooled, baseline_pooled, inside = [], [], []
    null_pooled = np.empty((len(CV_SEEDS), SHUFFLES))
    null_inside = np.empty((len(CV_SEEDS), SHUFFLES))

    for repeat, seed in enumerate(CV_SEEDS):
        one = saved[saved.repeat == repeat]
        if list(one.code) != list(part.code):
            sys.exit(f"{run_name}, repeat {repeat}: saved predictions do not match the subset")
        predicted = one.predicted_error.to_numpy()

        # Rebuild the outer folds exactly as the run drew them.
        fold_of = np.empty(len(part), dtype=int)
        type_mean = np.empty(len(part))
        splitter = GroupKFold(FOLDS, shuffle=True, random_state=seed)
        for fold, (train, test) in enumerate(splitter.split(actual, groups=clusters)):
            if len(test) != sizes.loc[(repeat, fold)]:
                sys.exit(f"{run_name}, repeat {repeat}, fold {fold}: fold size differs"
                         " from the recorded one, so the folds were not rebuilt")
            fold_of[test] = fold
            means = pd.Series(actual[train]).groupby(types[train]).mean()
            type_mean[test] = means.reindex(types[test]).to_numpy()
        cells = np.array([f"{f}|{t}" for f, t in zip(fold_of, types)])

        pooled.append(endpoint(predicted, actual, types))
        baseline_pooled.append(endpoint(type_mean, actual, types))
        inside.append(within_cells(predicted, actual, cells))
        for i in range(SHUFFLES):
            moved = shuffled_within(predicted, cells, rng)
            null_pooled[repeat, i] = endpoint(moved, actual, types)
            null_inside[repeat, i] = within_cells(moved, actual, cells)

    point = float(np.mean(pooled))
    if abs(point - committed) > 0.001:
        sys.exit(f"{run_name}: endpoint {point:.4f} from the saved predictions disagrees"
                 f" with the committed {committed:.4f}")
    # The endpoint is a mean over the five repeats, so the reference is too:
    # shuffle i of every repeat is averaged into one reference value.
    reference = null_pooled.mean(axis=0)
    reference_inside = null_inside.mean(axis=0)
    above = float(np.mean(reference >= point))
    above_inside = float(np.mean(reference_inside >= np.mean(inside)))

    n, k = len(part), part.cluster.nunique()
    print(f"=== {run_name}: {n} complexes in {k} clusters")
    print(f"  1. endpoint, from the saved predictions:        {point:+.3f}"
          f"   (committed {committed:+.3f})")
    print(f"  2. endpoint of the type-mean baseline:          {np.mean(baseline_pooled):+.3f}"
          "   (a constant inside every fold and type)")
    print(f"  3. forest, inside type and test fold:           {np.mean(inside):+.3f}")
    print(f"  4. shuffled inside cells, endpoint:             {reference.mean():+.3f}"
          f"   5th to 95th percentile [{np.percentile(reference, 5):+.3f},"
          f" {np.percentile(reference, 95):+.3f}];"
          f" share at or above the endpoint {above:.3f}")
    print(f"     shuffled inside cells, inside-cell figure:   {reference_inside.mean():+.3f}"
          f"   5th to 95th percentile [{np.percentile(reference_inside, 5):+.3f},"
          f" {np.percentile(reference_inside, 95):+.3f}];"
          f" share at or above figure 3 {above_inside:.3f}\n")

    base = {"run": run_name, "n": n, "clusters": k}
    return [
        {**base, "quantity": "endpoint, recomputed from the saved predictions",
         "value": round(point, 4), "note": f"committed {committed:+.4f}"},
        {**base, "quantity": "endpoint of the type-mean baseline",
         "value": round(float(np.mean(baseline_pooled)), 4),
         "note": "constant inside every fold and type; scores only the pooling"},
        {**base, "quantity": "forest, rank correlation inside type and test fold",
         "value": round(float(np.mean(inside)), 4),
         "note": f"cells of at least {MIN_CELL}, weighted by size; not the endpoint"},
        {**base, "quantity": "endpoint, forest shuffled inside cells",
         "value": round(float(reference.mean()), 4),
         "p05": round(float(np.percentile(reference, 5)), 4),
         "p95": round(float(np.percentile(reference, 95)), 4),
         "share_at_or_above": round(above, 4),
         "note": f"{SHUFFLES} shuffles, seed {SHUFFLE_SEED}; clusters ignored"},
        {**base, "quantity": "inside-cell figure, forest shuffled inside cells",
         "value": round(float(reference_inside.mean()), 4),
         "p05": round(float(np.percentile(reference_inside, 5)), 4),
         "p95": round(float(np.percentile(reference_inside, 95)), 4),
         "share_at_or_above": round(above_inside, 4),
         "note": f"{SHUFFLES} shuffles, seed {SHUFFLE_SEED}; clusters ignored"},
    ]


def main() -> int:
    table = load_table()
    print("POST HOC, added 2026-12-26 after a check of the repository. The preregistered\n"
          "endpoint and its verdicts are unchanged.\n")
    rows: list[dict] = []
    for run_name, (stem, resolution) in RUNS.items():
        rows.extend(one_run(run_name, stem, resolution, table))
    print("  Status: exploratory and post hoc (DECISION 10).")
    pd.DataFrame(rows).to_csv(OUT, index=False)
    print(f"\ntable: {OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
