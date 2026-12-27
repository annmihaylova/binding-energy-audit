"""Section 3.6, post hoc control: does the corrected PRODIGY beat a class average?

Section 3.6 (`DECISION 18`) removes PRODIGY's systematic error with one
constant per complex type, learned from measured affinities of the training
folds. On TCR-pMHC that takes the mean absolute error from 4.65 to 1.73
kcal/mol. The correction is given measured affinities of the class, so the fair
comparison is with something else that is given the same measurements and
nothing more. The simplest such thing ignores the structure altogether:

  - the class mean: predict, for every complex of a type, the mean measured dG
    of that type in the training folds;
  - the class median: the same with the median, which is the constant that
    minimises absolute error.

If the corrected PRODIGY does no better than these, then what the correction
delivers is calibration of the class average, and the structure adds nothing
that can be seen on top of it.

**This control is post hoc.** It comes from a check of the
repository on 2026-12-26, which had already computed it, so its result was
known before this script was written. Nothing here was fixed in advance, no
verdict is attached, and it is exploratory under `DECISION 10`.

Everything is taken from section 3.6 unchanged so that the rows are comparable:
the same analysis set, the same 5-fold cross-validation split by cluster with
seeds 0 to 4, the same cluster bootstrap (10 000 resamples, seed 0). The
corrected PRODIGY is recomputed here by `part_a_offset.corrected_once` and
checked against results/part_a_offset.csv before anything is compared with it.

Also printed, because random folds are one more choice: the same three
predictors with one cluster left out at a time, which has no random element.

Usage:
    .venv/Scripts/python scripts/part_a_class_baseline.py

Writes results/part_a_class_baseline.csv.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold, LeaveOneGroupOut

sys.path.insert(0, str(Path(__file__).resolve().parent))
from part_a_offset import CV_SEEDS, FOLDS, TYPES, corrected_once, load  # noqa: E402
from part_c_error_model import cluster_draws  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OFFSET_TABLE = ROOT / "results" / "part_a_offset.csv"
OUT = ROOT / "results" / "part_a_class_baseline.csv"

PREDICTORS = ("PRODIGY", "PRODIGY corrected", "class mean", "class median")


def class_averages(table: pd.DataFrame, splits) -> tuple[np.ndarray, np.ndarray]:
    """Out-of-fold class mean and class median of measured dG, for given splits.

    For every test complex the prediction is the mean (or median) measured dG
    of the complexes of its own type in the training part. No structure and no
    PRODIGY output is used.
    """
    measured = table.dg_exp.to_numpy()
    types = table.complex_type.to_numpy()
    mean = np.full(len(table), np.nan)
    median = np.full(len(table), np.nan)
    for train, test in splits:
        for name in TYPES:
            on_train = train[types[train] == name]
            on_test = test[types[test] == name]
            if len(on_test) == 0 or len(on_train) == 0:
                continue
            mean[on_test] = measured[on_train].mean()
            median[on_test] = np.median(measured[on_train])
    return mean, median


def absolute_errors(table: pd.DataFrame) -> np.ndarray:
    """|prediction - measured| per complex and predictor, averaged over the repeats.

    Columns follow PREDICTORS. Averaging the absolute errors of the five
    repeats per complex gives the same MAE as averaging the five repeats' MAEs,
    which is what section 3.6 reports.
    """
    measured = table.dg_exp.to_numpy()
    clusters = table.cluster.to_numpy()
    errors = np.zeros((len(table), len(PREDICTORS)))
    for seed in CV_SEEDS:
        corrected, _ = corrected_once(table, seed)
        splits = GroupKFold(FOLDS, shuffle=True, random_state=seed).split(
            measured, groups=clusters)
        mean, median = class_averages(table, splits)
        predictions = np.column_stack([table.dg_pred.to_numpy(), corrected, mean, median])
        assert np.isfinite(predictions).all(), "a fold has no training complex of a type"
        errors += np.abs(predictions - measured[:, None])
    return errors / len(CV_SEEDS)


def leave_one_cluster_out(part: pd.DataFrame) -> np.ndarray:
    """MAE of the four predictors inside one type, one cluster held out at a time."""
    part = part.reset_index(drop=True)
    measured = part.dg_exp.to_numpy()
    predicted = part.dg_pred.to_numpy()
    out = np.empty((len(part), len(PREDICTORS)))
    for train, test in LeaveOneGroupOut().split(measured, groups=part.cluster.to_numpy()):
        out[test, 0] = predicted[test]
        out[test, 1] = predicted[test] - (predicted[train] - measured[train]).mean()
        out[test, 2] = measured[train].mean()
        out[test, 3] = np.median(measured[train])
    return np.abs(out - measured[:, None]).mean(axis=0)


def committed_corrected_mae(name: str) -> float:
    """The corrected MAE section 3.6 recorded for one type."""
    table = pd.read_csv(OFFSET_TABLE)
    row = table[(table.complex_type == name) & (table.quantity == "MAE corrected")]
    return float(row.value.iloc[0])


def interval(values: list[float]) -> tuple[float, float]:
    low, high = np.percentile(values, [2.5, 97.5])
    return float(low), float(high)


def main() -> int:
    table = load()
    errors = absolute_errors(table)
    types = table.complex_type.to_numpy()
    rows: list[dict] = []

    print(f"{len(table)} complexes in {table.cluster.nunique()} clusters; folds, seeds and"
          " bootstrap as in section 3.6 (DECISION 18)")
    print("POST HOC control, added 2026-12-26 after a check of the repository. No verdict.\n")

    for name in TYPES:
        part = np.flatnonzero(types == name)
        clusters = table.cluster.to_numpy()[part]
        n, k = len(part), len(set(clusters))
        base = {"complex_type": name, "n": n, "clusters": k}
        mae = errors[part].mean(axis=0)

        recorded = committed_corrected_mae(name)
        if abs(round(mae[1], 4) - recorded) > 1e-9:
            sys.exit(f"{name}: corrected MAE {mae[1]:.4f} disagrees with the committed"
                     f" {recorded:.4f}; this script is not on section 3.6's folds")

        print(f"=== {name}: {n} complexes in {k} clusters")
        for label, value in zip(PREDICTORS, mae):
            print(f"  MAE, {label:<18} {value:.3f}")
            rows.append({**base, "quantity": f"MAE, {label}", "value": round(float(value), 4),
                         "note": "5-fold by cluster, mean of 5 repeats"})

        draws = [part[d] for d in cluster_draws(clusters)]
        for label, column in (("class mean", 2), ("class median", 3)):
            # Paired: the same complexes, the same resamples, for both predictors.
            def difference(rows_in: np.ndarray, c=column) -> float:
                return float(errors[rows_in, c].mean() - errors[rows_in, 1].mean())

            point = difference(part)
            low, high = interval([difference(d) for d in draws])
            print(f"  {label} minus corrected PRODIGY: {point:+.3f}"
                  f"   95% [{low:+.3f}, {high:+.3f}]"
                  "   (below zero: the class average is closer)")
            rows.append({**base, "quantity": f"MAE, {label} minus PRODIGY corrected",
                         "value": round(point, 4), "low": round(low, 4),
                         "high": round(high, 4),
                         "note": "95% cluster bootstrap, paired; predictions held fixed"})

        loco = leave_one_cluster_out(table.iloc[part])
        print("  one cluster left out at a time:  "
              + ",  ".join(f"{label} {value:.3f}" for label, value in zip(PREDICTORS, loco)))
        for label, value in zip(PREDICTORS, loco):
            rows.append({**base, "quantity": f"MAE, {label}, leave one cluster out",
                         "value": round(float(value), 4),
                         "note": "inside this type only; no random folds"})
        print()

    print("  Status: exploratory and post hoc (DECISION 10). The bootstrap holds every\n"
          "  prediction fixed, as section 3.6's does, and no verdict follows from it.")
    pd.DataFrame(rows).to_csv(OUT, index=False)
    print(f"\ntable: {OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
