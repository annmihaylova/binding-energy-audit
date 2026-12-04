"""What difference in MAE the head-to-head can detect, for DECISION 5.

Two models are compared on the same complexes, so what matters is the spread (SD)
of the paired difference |error of model A| - |error of PRODIGY|, not the spread
of either error. That SD is estimated here on the 81 training complexes, by
cross-validation, and turned into a confidence interval half-width and a
detectable difference for the sizes of the hold-out groups.

Only the spread is computed and printed. The mean difference, which would say
which model is better, never is.

The models here use simple fixed settings and stand in for those of Part B; they
are not the Part B models. From the hold-out only the group sizes are read: no
affinity, no prediction, no metric.

Usage:
    .venv/Scripts/python scripts/head_to_head_power.py
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm
from sklearn.ensemble import GradientBoostingRegressor, RandomForestRegressor
from sklearn.linear_model import LinearRegression, RidgeCV
from sklearn.model_selection import KFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parent.parent
TRAIN = ROOT / "data" / "raw" / "PRODIGY_dataset.csv"
HOLDOUT = ROOT / "results" / "holdout_analysis_set.csv"

REPEATS = 5
FOLDS = 5

# The six terms of PRODIGY's equation, and the eight features of FS1.
PRODIGY_TERMS = [
    "ICs_charged-charged", "ICs_charged-apolar", "ICs_polar-polar",
    "ICS_polar-apolar", "NIS_apolar", "NIS_charged",
]
FS1 = PRODIGY_TERMS + ["ICs_charged-polar", "ICs_apolar-apolar"]


def make_model(name: str, seed: int):
    if name == "ridge":
        return make_pipeline(StandardScaler(), RidgeCV(np.logspace(-2, 3, 20)))
    if name == "random forest":
        return RandomForestRegressor(300, random_state=seed, n_jobs=-1)
    if name == "gradient boosting":
        return GradientBoostingRegressor(n_estimators=100, max_depth=2,
                                         learning_rate=0.05, random_state=seed)
    return LinearRegression()


def absolute_errors(name: str, x: np.ndarray, y: np.ndarray, seed: int) -> np.ndarray:
    """|error| on each complex, predicted by a model that did not see it."""
    predicted = np.zeros(len(y))
    for train, test in KFold(FOLDS, shuffle=True, random_state=seed).split(x):
        predicted[test] = make_model(name, seed).fit(x[train], y[train]).predict(x[test])
    return np.abs(predicted - y)


def main() -> int:
    data = pd.read_csv(TRAIN).dropna(subset=["PDB"])
    y = data["DG"].to_numpy(float)
    # PRODIGY in two versions: as published (in-sample here), and the same six terms
    # refitted inside each fold.
    published = np.abs(data["DG_pred"].to_numpy(float) - y)

    spreads = {}
    for name in ("ridge", "random forest", "gradient boosting"):
        against_refit, against_published = [], []
        for seed in range(REPEATS):
            refit = absolute_errors("linear", data[PRODIGY_TERMS].to_numpy(float), y, seed)
            own = absolute_errors(name, data[FS1].to_numpy(float), y, seed)
            against_refit.append((own - refit).std(ddof=1))
            against_published.append((own - published).std(ddof=1))
        spreads[name] = (float(np.mean(against_refit)), float(np.mean(against_published)))

    print(f"training set: {len(y)} complexes, {FOLDS}-fold, {REPEATS} repeats")
    print(f"published PRODIGY on it: MAE {published.mean():.2f} (in-sample)")
    print("SD of the paired difference in absolute error (refitted PRODIGY, published PRODIGY):")
    for name, (a, b) in spreads.items():
        print(f"  {name:<18} {a:.2f}  {b:.2f}")

    # Low end: every complex independent. High end: near-copies in one group behave as
    # one complex. The truth lies between.
    holdout = pd.read_csv(HOLDOUT)
    for group, part in holdout.groupby("complex_type"):
        n = len(part)
        sizes = part.groupby("cluster").size().to_numpy()
        effective = n * n / (sizes ** 2).sum()
        print(f"\n{group}: {n} complexes in {len(sizes)} groups, "
              f"worth {effective:.0f} to {n} independent ones")
        print(f"  {'against PRODIGY':<18} {'95% half-width':>15} {'80% power at':>15}")
        for name, sds in spreads.items():
            low = min(sds) / math.sqrt(n)
            high = max(sds) / math.sqrt(effective)
            print(f"  {name:<18} {1.96 * low:>7.2f} - {1.96 * high:.2f} "
                  f"{2.80 * low:>8.2f} - {2.80 * high:.2f}")

    # DECISION 5a: the three FS1 comparisons are read off Bonferroni intervals,
    # 1 - 0.05/3 = 98.3% instead of 95%, so that the chance of any false verdict
    # among the three stays at 5%. The same spreads, a wider multiplier. Only the
    # primary group is shown, because only it carries test 2.
    comparisons = 3
    z_interval = float(norm.ppf(1 - 0.05 / (2 * comparisons)))
    z_power = float(norm.ppf(0.80))
    level = 100 * (1 - 0.05 / comparisons)
    primary = holdout[holdout.complex_type == "primary"]
    n = len(primary)
    sizes = primary.groupby("cluster").size().to_numpy()
    effective = n * n / (sizes ** 2).sum()
    print(f"\nDECISION 5a, primary group, Bonferroni over {comparisons} comparisons:"
          f" {level:.1f}% intervals, z = {z_interval:.3f}")
    print(f"  {'against PRODIGY':<18} {f'{level:.1f}% half-width':>15} {'80% power at':>15}")
    for name, sds in spreads.items():
        low = min(sds) / math.sqrt(n)
        high = max(sds) / math.sqrt(effective)
        detect = z_interval + z_power
        print(f"  {name:<18} {z_interval * low:>7.2f} - {z_interval * high:.2f} "
              f"{detect * low:>8.2f} - {detect * high:.2f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
