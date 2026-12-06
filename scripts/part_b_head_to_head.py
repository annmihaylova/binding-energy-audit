"""Part B: PRODIGY against ridge, random forest and gradient boosting.

Same training set, same test. Every model here is trained on the 81 complexes
PRODIGY was fitted on and scored on the primary hold-out, the same 48 complexes
in 42 clusters as Part A. Everything this script does was fixed in
PREREGISTRATION.md before it was written:

  - the question and the feature sets (section 4.2): FS1 is PRODIGY's own
    features, the six contact classes plus NIS apolar and NIS charged. FS2 is
    FS1 plus the five features of DECISION 16, point 3, read from
    results/fs2_features.csv (scripts/fs2_features.py);
  - the primary metric, MAE, with R, rho and RMSE beside it and a constant
    prediction as a floor (DECISION 4);
  - what difference counts, 0.25 kcal/mol, and the three verdicts (DECISION 5);
  - that test 2 holds the three FS1 comparisons and reads each off a 98.3%
    interval, 1 - 0.05/3 (DECISION 5a). The three FS2 comparisons are read
    the same way but form a separate family and are exploratory;
  - how the models are tuned and which one predicts the hold-out (DECISION 16):
    for each class the grid below is searched by 5-fold cross-validation
    repeated 5 times on all 81, chosen by MAE, refitted on all 81, and that
    one model predicts the hold-out. Nested 5x5 cross-validation on the 81 is
    reported beside it as training-set context and decides nothing;
  - every interval resamples whole clusters of near-copies (DECISION 14).

PRODIGY is not refitted. Its predictions on the hold-out are the published
model's, as in Part A.

Only the primary group is scored. DECISION 4 names the primary hold-out, and
antibody-antigen and TCR-pMHC complexes are not part of test 2.

Both feature sets run in one go, FS1 first. FS1 does not depend on FS2, so its
rows come out exactly as they did when FS1 ran alone.

Usage:
    .venv/Scripts/python scripts/part_b_head_to_head.py
    .venv/Scripts/python scripts/part_b_head_to_head.py --training-only

--training-only runs the nested cross-validation and the tuning on the 81 and
stops. It never opens the hold-out, so it can be run to check the code before
any Part B result exists.
"""

from __future__ import annotations

import csv
import random
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import GradientBoostingRegressor, RandomForestRegressor
from sklearn.linear_model import Ridge
from sklearn.model_selection import GridSearchCV, KFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(Path(__file__).resolve().parent))
from part_a_holdout import COMPARATOR, METRICS  # noqa: E402  (same metrics as Part A)

ROOT = Path(__file__).resolve().parent.parent
TRAINING = ROOT / "results" / "reproduction_training_set.csv"
HOLDOUT = ROOT / "results" / "holdout.csv"
ANALYSIS = ROOT / "results" / "holdout_analysis_set.csv"
FS2_FEATURES = ROOT / "results" / "fs2_features.csv"
OUT = ROOT / "results" / "part_b.csv"

# Same seed and number of resamples as Part A, so the resamples are the same
# ones and PRODIGY's intervals here must equal Part A's.
SEED = 0
BOOTSTRAP_REPEATS = 10_000

# DECISION 5: the smallest difference in MAE that matters, in kcal/mol.
THRESHOLD = 0.25
# DECISION 5a: three comparisons in test 2, so each is read off 1 - 0.05/3.
TEST_LEVEL = 1 - 0.05 / 3
# Every other interval, as in Part A.
REPORT_LEVEL = 0.95

# DECISION 16, point 2.
CV_SEEDS = (0, 1, 2, 3, 4)
FOLDS = 5
MODEL_SEED = 0

# FS1: the training set's values are the ones this project's own PRODIGY run
# produced (the "_got" columns of the reproduction table), because the
# hold-out's were produced by the same run of the same tool. The contact counts
# equal the published ones exactly; NIS differs by at most 0.24 points in 4
# complexes.
FEATURE_SETS = {
    "FS1": {
        "training": ["ICs_charged-charged_got", "ICs_charged-polar_got",
                     "ICs_charged-apolar_got", "ICs_polar-polar_got",
                     "ICS_polar-apolar_got", "ICs_apolar-apolar_got",
                     "NIS_apolar_got", "NIS_charged_got"],
        "holdout": ["ics_charged_charged", "ics_charged_polar",
                    "ics_charged_apolar", "ics_polar_polar",
                    "ics_apolar_polar", "ics_apolar_apolar",
                    "nis_apolar", "nis_charged"],
    },
}

# FS2: FS1 plus the five features of DECISION 16, point 3. Both sets take them
# from results/fs2_features.csv, where they were measured the same way on both.
FS2_ADDED = ["b_ratio", "loop_fraction", "resolution", "hbonds", "salt_bridges"]
FEATURE_SETS["FS2"] = {
    "training": FEATURE_SETS["FS1"]["training"] + FS2_ADDED,
    "holdout": FEATURE_SETS["FS1"]["holdout"] + FS2_ADDED,
}


# --------------------------------------------------------------------- models

def new_model(name: str):
    """A fresh, untrained model of one class, with the settings DECISION 16 fixes."""
    if name == "ridge":
        # Ridge shrinks every coefficient by the same amount, so the features
        # have to be on one scale first. The scaler sits inside the pipeline,
        # so in cross-validation it learns its scale from the training part of
        # each fold only.
        return make_pipeline(StandardScaler(), Ridge())
    if name == "random forest":
        # n_jobs=-1 grows the trees in parallel threads inside this process.
        # The result does not depend on it; random_state fixes every tree.
        return RandomForestRegressor(n_estimators=500, random_state=MODEL_SEED, n_jobs=-1)
    if name == "gradient boosting":
        return GradientBoostingRegressor(learning_rate=0.05, random_state=MODEL_SEED)
    raise ValueError(name)


# The grids of DECISION 16. Ridge's step name is "ridge" because make_pipeline
# names each step after its class.
GRIDS = {
    "ridge": {"ridge__alpha": np.logspace(-2, 3, 20)},
    "random forest": {"min_samples_leaf": [1, 5, 10], "max_features": [0.33, 0.67, 1.0]},
    "gradient boosting": {"max_depth": [1, 2, 3], "n_estimators": [100, 200, 400]},
}
MODELS = tuple(GRIDS)


def repeated_folds(n: int) -> list[tuple[np.ndarray, np.ndarray]]:
    """5-fold splits of n complexes, repeated with seeds 0 to 4.

    Each row is one complex, so splitting rows is splitting by complex, as
    section 4.4 requires.
    """
    rows = np.arange(n)
    return [split for seed in CV_SEEDS
            for split in KFold(FOLDS, shuffle=True, random_state=seed).split(rows)]


def tune(name: str, x: np.ndarray, y: np.ndarray) -> GridSearchCV:
    """Search the grid by repeated 5-fold CV, choose by MAE, refit on all of x.

    GridSearchCV tries every setting of the grid on the 25 splits, ranks them
    by mean MAE, and refits the best on all the data it was given. A tie goes
    to the setting that comes first in scikit-learn's order of the grid.

    The search runs in this one process (n_jobs=1). Spreading it over worker
    processes crashed on Windows with an OpenBLAS memory error, and the result
    is the same either way.
    """
    search = GridSearchCV(new_model(name), GRIDS[name],
                          scoring="neg_mean_absolute_error",
                          cv=repeated_folds(len(y)), n_jobs=1, refit=True)
    search.fit(x, y)
    return search


def nested_cv(name: str, x: np.ndarray, y: np.ndarray) -> list[dict]:
    """Nested 5x5 cross-validation on the training set, one result per repeat.

    The outer loop holds out a fifth of the 81; the inner search sees only the
    other four fifths, so the held-out fifth plays no part in choosing the
    setting. Each repeat predicts every complex exactly once.
    """
    results = []
    for seed in CV_SEEDS:
        predicted = np.empty(len(y))
        for train, test in KFold(FOLDS, shuffle=True, random_state=seed).split(x):
            predicted[test] = tune(name, x[train], y[train]).predict(x[test])
        results.append({"MAE": METRICS["MAE"](predicted, y),
                        "R": METRICS["R"](predicted, y)})
    return results


# ------------------------------------------------------------------ bootstrap

def draw_resamples(clusters: np.ndarray, repeats: int, seed: int) -> list[np.ndarray]:
    """Row positions for each bootstrap resample, drawing whole clusters.

    Clusters are taken in sorted order and drawn with Python's random module,
    exactly as Part A does, so the resamples are identical to Part A's. Every
    statistic below is computed on the same resamples, which is what makes the
    interval on a difference a paired one.
    """
    groups = [np.flatnonzero(clusters == label) for label in sorted(set(clusters))]
    rng = random.Random(seed)
    return [np.concatenate([groups[rng.randrange(len(groups))] for _ in groups])
            for _ in range(repeats)]


def interval(values: list[float], level: float) -> tuple[float, float]:
    """Percentile interval at the given level."""
    tail = (1 - level) / 2 * 100
    low, high = np.percentile(values, [tail, 100 - tail])
    return float(low), float(high)


def over_resamples(statistic, resamples: list[np.ndarray]) -> list[float]:
    """The statistic on every resample. A correlation can be undefined on a
    resample whose values are all equal; such resamples are dropped."""
    values = []
    for take in resamples:
        with np.errstate(invalid="ignore", divide="ignore"):
            value = statistic(take)
        if np.isfinite(value):
            values.append(value)
    return values


def verdict(difference: float, low: float, high: float) -> str:
    """DECISION 5. Difference = model's MAE minus PRODIGY's: below zero, the model is better."""
    if abs(difference) >= THRESHOLD and (low > 0 or high < 0):
        return "meaningfully better" if difference < 0 else "meaningfully worse"
    if low >= -THRESHOLD and high <= THRESHOLD:
        return "practically the same"
    return "unclear"


# ----------------------------------------------------------------------- data

def fs2_table(dataset: str) -> pd.DataFrame:
    """The FS2 features of one set, keyed by PDB code."""
    table = pd.read_csv(FS2_FEATURES)
    return table.loc[table.set == dataset, ["code"] + FS2_ADDED]


def load_training(columns: list[str]) -> tuple[np.ndarray, np.ndarray]:
    # A left join keeps the reproduction table's order of the 81, so the folds
    # of the cross-validation hold the same complexes for FS1 and FS2.
    table = pd.read_csv(TRAINING).merge(fs2_table("training"), left_on="PDB",
                                        right_on="code", how="left")
    if len(table) != 81 or table[columns + ["DG_exp"]].isna().any().any():
        sys.exit("the training table should hold 81 complexes with no missing value")
    return table[columns].to_numpy(dtype=float), table["DG_exp"].to_numpy(dtype=float)


def load_primary(columns: list[str]) -> pd.DataFrame:
    # results/holdout.csv carries the resolution PPB-Affinity lists. FS2 uses
    # the one in the structure's header (DECISION 16), which is in
    # results/fs2_features.csv, so the table's own column is dropped to keep
    # the two from being confused.
    holdout = pd.read_csv(HOLDOUT).drop(columns="resolution")
    analysis = pd.read_csv(ANALYSIS)
    table = (analysis.merge(holdout, on="code", how="left")
             .merge(fs2_table("holdout"), on="code", how="left"))
    table = table[table.complex_type == "primary"].sort_values("code").reset_index(drop=True)
    if table[columns + ["dg_exp", "dg_pred"]].isna().any().any():
        sys.exit("a primary complex is missing a feature or a dG")
    return table


# --------------------------------------------------------------------- report

def main() -> int:
    training_only = "--training-only" in sys.argv
    rows = []

    for set_name, columns in FEATURE_SETS.items():
        x_train, y_train = load_training(columns["training"])
        print(f"=== {set_name}: {len(columns['training'])} features, "
              f"trained on {len(y_train)} complexes ===")

        print("\nnested 5x5 cross-validation on the training set (context only, DECISION 16)")
        for name in MODELS:
            runs = nested_cv(name, x_train, y_train)
            for metric in ("MAE", "R"):
                values = [run[metric] for run in runs]
                print(f"  {name:<18} {metric:<4} mean {np.mean(values):.3f}"
                      f"   over 5 repeats {min(values):.3f} to {max(values):.3f}")
                rows.append({"feature_set": set_name, "model": name,
                             "quantity": f"nested CV {metric}, training set",
                             "value": round(float(np.mean(values)), 4),
                             "low": round(min(values), 4), "high": round(max(values), 4),
                             "interval": "range over 5 repeats"})
        print("  PRODIGY, for reference (DECISION 15, on the 69 outside classes A and AB,"
              " not the 81):")
        for label, figures in COMPARATOR.items():
            print(f"    {label}: R {figures['R']:.3f}, MAE {figures['MAE']:.3f}")

        print("\nsettings chosen on all 81 (DECISION 16, point 1)")
        final = {}
        for name in MODELS:
            final[name] = tune(name, x_train, y_train)
            print(f"  {name:<18} {final[name].best_params_}"
                  f"   CV MAE {-final[name].best_score_:.3f}")

        if training_only:
            print("\n--training-only: the hold-out was not opened.")
            continue

        primary = load_primary(columns["holdout"])
        x_test = primary[columns["holdout"]].to_numpy(dtype=float)
        measured = primary.dg_exp.to_numpy()
        clusters = primary.cluster.to_numpy()
        resamples = draw_resamples(clusters, BOOTSTRAP_REPEATS, SEED)
        print(f"\nprimary hold-out: {len(primary)} complexes in {len(set(clusters))} clusters,"
              f" {BOOTSTRAP_REPEATS} cluster resamples, seed {SEED}")

        predictions = {"PRODIGY": primary.dg_pred.to_numpy()}
        predictions.update({name: final[name].predict(x_test) for name in MODELS})
        # DECISION 4's floor: predict the training set's mean dG for every complex.
        predictions["constant (training mean)"] = np.full(len(primary), y_train.mean())

        print(f"\nevery model on the primary hold-out ({REPORT_LEVEL:.0%} intervals)")
        for label, predicted in predictions.items():
            print(f"  {label}")
            for metric, function in METRICS.items():
                value = function(predicted, measured)
                if label.startswith("constant") and metric in ("R", "rho"):
                    continue    # a constant has no correlation with anything
                low, high = interval(over_resamples(
                    lambda take, p=predicted, f=function: f(p[take], measured[take]),
                    resamples), REPORT_LEVEL)
                print(f"    {metric:<5} {value:7.3f}   [{low:.3f}, {high:.3f}]")
                rows.append({"feature_set": set_name, "model": label,
                             "quantity": f"{metric}, primary hold-out",
                             "value": round(value, 4), "low": round(low, 4),
                             "high": round(high, 4), "interval": "95% cluster bootstrap"})

        family = "test 2" if set_name == "FS1" else "exploratory (DECISION 5a)"
        print(f"\n{family}: model MAE minus PRODIGY MAE, {TEST_LEVEL:.1%} intervals,"
              f" threshold {THRESHOLD} (below zero: the model is better)")
        prodigy = predictions["PRODIGY"]
        for name in MODELS:
            model = predictions[name]

            def difference(take, m=model):
                return (METRICS["MAE"](m[take], measured[take])
                        - METRICS["MAE"](prodigy[take], measured[take]))

            value = difference(np.arange(len(primary)))
            low, high = interval(over_resamples(difference, resamples), TEST_LEVEL)
            call = verdict(value, low, high)
            print(f"  {name:<18} {value:+.3f}   [{low:+.3f}, {high:+.3f}]   {call}")
            rows.append({"feature_set": set_name, "model": name,
                         "quantity": "MAE difference vs PRODIGY, primary hold-out",
                         "value": round(value, 4), "low": round(low, 4),
                         "high": round(high, 4),
                         "interval": f"{TEST_LEVEL:.1%} cluster bootstrap; {family}; {call}"})

        # DECISION 4: if MAE and another metric order the models differently,
        # the README has to say so, so the orders are printed side by side.
        print("\norder of the four predictors by each metric (best first)")
        compared = ["PRODIGY", *MODELS]
        for metric, function in METRICS.items():
            scores = {label: function(predictions[label], measured) for label in compared}
            best_first = sorted(compared, key=lambda label: scores[label],
                                reverse=metric in ("R", "rho"))
            print(f"  {metric:<5} " + " > ".join(best_first))

    if training_only:
        return 0
    with OUT.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"\nwritten: {OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
