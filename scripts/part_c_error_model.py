"""Part C: can PRODIGY's absolute error be predicted from interface properties?

A random forest is trained to predict |dG_pred - dG_exp|, PRODIGY's absolute
error on each hold-out complex, from eight properties of the complex, and is
judged on complexes it was not trained on. Everything below was fixed in
PREREGISTRATION.md before this script was written:

  - the subset (DECISION 3, 6): X-ray structures at 2.5 A or better from the
    analysis set, 219 complexes in 186 clusters; the same at 3.0 A is a
    sensitivity check;
  - the eight features (DECISION 7): complex type; the B-factor ratio;
    resolution; the number of interface contacts; the apolar-apolar and the
    charged-charged fraction of the contacts; NIS apolar; NIS charged;
  - the model and its tuning (DECISION 6, 6a point 3): a random forest of 500
    trees, random_state 0, min_samples_leaf in {1, 5, 10} and max_features in
    {0.33, 0.67, 1.0}; outer loop 5 folds split by cluster, repeated with seeds
    0 to 4; inner loop 5 folds split by cluster inside each outer training set,
    choosing the setting with the lowest mean squared error;
  - the endpoint, test 3 (DECISION 6a, point 1 and 2): inside each complex
    type, predicted and actual errors are ranked and the ranks divided by the
    size of the type; the Pearson correlation of these ranks over all
    complexes, averaged over the five repeats, is the endpoint. It is positive
    if the 5th percentile of its cluster bootstrap is above zero (one-sided,
    0.05); the two-sided 95% interval is printed beside it and decides nothing;
  - R^2 against a model that predicts each type's mean error, taken from the
    training folds, as a secondary figure (DECISION 6a);
  - the 35 primary complexes as a pre-specified secondary result (DECISION 6);
  - importance, direction and agreement (DECISION 6b): complex type is three
    0/1 columns shuffled as one feature, every other feature is shuffled within
    its type; importance is the rise in squared error over 10 shuffles in each
    outer fold, above zero if the 5th percentile of its cluster bootstrap is;
    direction is the partial dependence from the 25th to the 75th percentile,
    positive if its mean over the 25 folds is; section 6.2's prediction is
    supported if the mobility feature's importance is above zero and its
    direction positive;
  - the robustness check (section 5.3): everything again with the loop
    fraction in place of the B-factor ratio; the two runs agree if they give
    section 6.2 the same verdict.

Every bootstrap resamples whole clusters of near-copies (DECISION 14), 10 000
times with seed 0, as in Part A. It holds the fitted models fixed, which makes
the intervals somewhat narrower than the truth (LIMITATIONS.md).

The ten-feature sensitivity set of DECISION 7 is not run here. Its two extra
features are defined and computed by scripts/sensitivity_features.py, but this
script does not read them yet.

Usage:
    .venv/Scripts/python scripts/part_c_error_model.py

Writes results/part_c.csv (the figures), results/part_c_folds.csv (importance
and direction in every fold, and the setting each fold chose) and
results/part_c_predictions.csv (every out-of-fold prediction).
"""

from __future__ import annotations

import random
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import GridSearchCV, GroupKFold

sys.path.insert(0, str(Path(__file__).resolve().parent))
from part_a_holdout import ANALYSIS, BOOTSTRAP_REPEATS, HOLDOUT, SEED  # noqa: E402

# The forest grows its trees in threads; scikit-learn 1.9.1 warns about that
# once per forest. The warning concerns configuration this script does not set.
warnings.filterwarnings("ignore", message=".*sklearn.utils.parallel.delayed.*")

ROOT = Path(__file__).resolve().parent.parent
FS2_FEATURES = ROOT / "results" / "fs2_features.csv"
OUT = ROOT / "results" / "part_c.csv"
FOLDS_OUT = ROOT / "results" / "part_c_folds.csv"
PREDICTIONS_OUT = ROOT / "results" / "part_c_predictions.csv"

# DECISION 3, 6 and 6a.
RESOLUTION = 2.5
SENSITIVITY_RESOLUTION = 3.0
FOLDS = 5
CV_SEEDS = range(5)
N_TREES = 500
MODEL_SEED = 0
GRID = {"min_samples_leaf": [1, 5, 10], "max_features": [0.33, 0.67, 1.0]}
# DECISION 6b.
SHUFFLES = 10

TYPES = ("antibody", "tcr_pmhc", "primary")
TYPE_COLUMNS = [f"type_{name}" for name in TYPES]
# DECISION 7, features 2 to 8. "mobility" is the B-factor ratio in the primary
# run and the loop fraction in the robustness check of section 5.3.
NUMERIC = ["mobility", "resolution", "ics_total", "apolar_apolar_fraction",
           "charged_charged_fraction", "nis_apolar", "nis_charged"]
COLUMNS = TYPE_COLUMNS + NUMERIC


def feature_columns(numeric: list[str]) -> dict[str, list[int]]:
    """Feature name -> its columns in the design matrix.

    Complex type is one feature of three columns (DECISION 6b, point 1). Every
    numeric feature is one column after those three.
    """
    return {"complex type": [0, 1, 2],
            **{name: [len(TYPE_COLUMNS) + i] for i, name in enumerate(numeric)}}


FEATURES = feature_columns(NUMERIC)

# Section 5.7, fixed before any Part C result: the rho the endpoint detects with
# 80% power (scripts/part_c_power.py).
DETECTABLE = {"pooled": "0.17 (219 complexes) to 0.19 (186 clusters)",
              "primary": "0.42 (35 complexes) to 0.46 (30 clusters)"}


# ---------------------------------------------------------------- data

def load_table() -> pd.DataFrame:
    """The analysis set with PRODIGY's error and every feature Part C needs."""
    holdout = pd.read_csv(HOLDOUT, usecols=[
        "code", "dg_exp", "dg_pred", "resolution", "structure_method", "ics_total",
        "ics_apolar_apolar", "ics_charged_charged", "nis_apolar", "nis_charged"])
    fs2 = pd.read_csv(FS2_FEATURES)
    fs2 = fs2.loc[fs2.set == "holdout", ["code", "b_ratio", "loop_fraction"]]
    table = (pd.read_csv(ANALYSIS)
             .merge(holdout, on="code", how="left")
             .merge(fs2, on="code", how="left"))
    table["error"] = (table.dg_pred - table.dg_exp).abs()
    table["apolar_apolar_fraction"] = table.ics_apolar_apolar / table.ics_total
    table["charged_charged_fraction"] = table.ics_charged_charged / table.ics_total
    for name in TYPES:
        table[f"type_{name}"] = (table.complex_type == name).astype(float)
    return table


def subset(table: pd.DataFrame, resolution: float) -> pd.DataFrame:
    """X-ray structures at or below a resolution, as scripts/part_c_power.py selects them."""
    is_xray = table.structure_method.fillna("").str.upper().str.contains("X-RAY")
    part = table[is_xray & (table.resolution <= resolution)]
    return part.sort_values("code").reset_index(drop=True)


# ---------------------------------------------------------------- the endpoint

def within_type_ranks(values: np.ndarray, types: np.ndarray) -> np.ndarray:
    """Rank inside each complex type (ties averaged), divided by the type's size."""
    ranks = np.empty(len(values))
    for name in np.unique(types):
        inside = types == name
        ranks[inside] = stats.rankdata(values[inside]) / inside.sum()
    return ranks


def endpoint(predicted: np.ndarray, actual: np.ndarray, types: np.ndarray) -> float:
    """Pearson correlation of the within-type ranks (DECISION 6a, point 1).

    On a single type this is the ordinary Spearman correlation.
    """
    return float(np.corrcoef(within_type_ranks(predicted, types),
                             within_type_ranks(actual, types))[0, 1])


def r_squared(predicted: np.ndarray, baseline: np.ndarray, actual: np.ndarray) -> float:
    """1 - squared error of the model / squared error of each type's mean error."""
    return float(1 - np.sum((predicted - actual) ** 2) / np.sum((baseline - actual) ** 2))


# ---------------------------------------------------------------- the model

def tuned_forest(x: np.ndarray, y: np.ndarray, groups: np.ndarray, seed: int) -> GridSearchCV:
    """The inner loop: choose a setting by 5-fold CV split by cluster, refit on all of x."""
    forest = RandomForestRegressor(n_estimators=N_TREES, random_state=MODEL_SEED, n_jobs=-1)
    search = GridSearchCV(forest, GRID, scoring="neg_mean_squared_error",
                          cv=GroupKFold(FOLDS, shuffle=True, random_state=seed),
                          n_jobs=1, refit=True)
    search.fit(x, y, groups=groups)
    return search


def shuffled(x: np.ndarray, types: np.ndarray, columns: list[int],
             rng: np.random.Generator) -> np.ndarray:
    """A copy of x with one feature shuffled among the rows (DECISION 6b, point 1).

    Complex type, three columns, is shuffled across all rows together. Any
    other feature is shuffled only among rows of the same type.
    """
    out = x.copy()
    if len(columns) > 1:
        order = rng.permutation(len(x))
        out[:, columns] = x[order][:, columns]
        return out
    for name in np.unique(types):
        rows = np.flatnonzero(types == name)
        out[rows, columns[0]] = x[rng.permutation(rows), columns[0]]
    return out


def run(part: pd.DataFrame, mobility: str, numeric: list[str] = NUMERIC) -> dict:
    """Nested cross-validation with importance and direction in every outer fold.

    `numeric` lists the numeric features; the default is the eight-feature set.
    scripts/part_c_ten_features.py passes the ten-feature set of DECISION 7.
    """
    features = feature_columns(numeric)
    x = (part.assign(mobility=part[mobility])[TYPE_COLUMNS + numeric]
         .to_numpy(dtype=float))
    y = part.error.to_numpy()
    types = part.complex_type.to_numpy()
    clusters = part.cluster.to_numpy()
    n = len(part)

    predicted = np.empty((len(CV_SEEDS), n))
    baseline = np.empty((len(CV_SEEDS), n))
    rise = np.empty((len(CV_SEEDS), n, len(features)))
    folds = []

    for repeat, seed in enumerate(CV_SEEDS):
        outer = GroupKFold(FOLDS, shuffle=True, random_state=seed)
        for fold, (train, test) in enumerate(outer.split(x, y, groups=clusters)):
            search = tuned_forest(x[train], y[train], clusters[train], seed)
            model = search.best_estimator_
            predicted[repeat, test] = model.predict(x[test])
            # The baseline of R^2: each type's mean error in the training folds.
            means = pd.Series(y[train]).groupby(types[train]).mean()
            baseline[repeat, test] = means.reindex(types[test]).to_numpy()

            # Importance: rise in squared error, averaged over 10 shuffles.
            base_error = (predicted[repeat, test] - y[test]) ** 2
            record = {"repeat": repeat, "fold": fold, "complexes": len(test),
                      **{f"chosen {k}": v for k, v in search.best_params_.items()}}
            for f, (name, columns) in enumerate(features.items()):
                rng = np.random.default_rng([seed, fold, f])
                total = np.zeros(len(test))
                for _ in range(SHUFFLES):
                    moved = model.predict(shuffled(x[test], types[test], columns, rng))
                    total += (moved - y[test]) ** 2 - base_error
                rise[repeat, test, f] = total / SHUFFLES
                record[f"importance {name}"] = float(rise[repeat, test, f].mean())

                # Direction: partial dependence from the 25th to the 75th
                # percentile of the training folds' values.
                if len(columns) == 1:
                    low, high = np.percentile(x[train, columns[0]], [25, 75])
                    at = x[test].copy()
                    at[:, columns[0]] = high
                    upper = model.predict(at).mean()
                    at[:, columns[0]] = low
                    record[f"direction {name}"] = float(upper - model.predict(at).mean())
            folds.append(record)
            print(f"    repeat {repeat}, fold {fold}: {len(test)} test complexes,"
                  f" chosen {search.best_params_}", flush=True)

    return {"part": part, "y": y, "types": types, "clusters": clusters,
            "predicted": predicted, "baseline": baseline, "rise": rise,
            "features": list(features), "folds": pd.DataFrame(folds)}


# ---------------------------------------------------------------- bootstrap

def cluster_draws(clusters: np.ndarray) -> list[np.ndarray]:
    """10 000 resamples of whole clusters, seed 0, clusters in sorted order, as in Part A."""
    members = [np.flatnonzero(clusters == label) for label in sorted(set(clusters))]
    rng = random.Random(SEED)
    return [np.concatenate([members[rng.randrange(len(members))]
                            for _ in range(len(members))])
            for _ in range(BOOTSTRAP_REPEATS)]


def summary(point: float, values: list[float]) -> dict:
    """Point estimate, one-sided 5th percentile, and two-sided 95% interval."""
    values = np.array(values)
    defined = values[np.isfinite(values)]
    return {"value": point, "p05": float(np.percentile(defined, 5)),
            "low": float(np.percentile(defined, 2.5)),
            "high": float(np.percentile(defined, 97.5)),
            "undefined": int(len(values) - len(defined))}


def mean_endpoint(result: dict, rows: np.ndarray) -> float:
    """The endpoint on these rows, averaged over the five repeats."""
    return float(np.mean([endpoint(p[rows], result["y"][rows], result["types"][rows])
                          for p in result["predicted"]]))


def mean_r_squared(result: dict, rows: np.ndarray) -> float:
    return float(np.mean([r_squared(p[rows], b[rows], result["y"][rows])
                          for p, b in zip(result["predicted"], result["baseline"])]))


# ---------------------------------------------------------------- report

def report(result: dict, run_name: str, mobility: str, rows_out: list[dict]) -> str:
    """Print and record every figure of one run; return section 6.2's verdict."""
    part, n = result["part"], len(result["y"])
    everyone = np.arange(n)
    draws = cluster_draws(result["clusters"])

    def record(quantity: str, figures: dict, note: str = "",
               rows: int | None = None, clusters: int | None = None) -> None:
        """One row of the table.

        `rows` and `clusters` override the run's own counts, for a quantity
        computed on part of the run rather than all of it. Without them the
        columns would say how big the run is, not how big the sample behind
        this number is, which is the same mistake in a table as in a sentence.
        """
        rows_out.append({"run": run_name, "quantity": quantity,
                         "n": n if rows is None else rows,
                         "clusters": (len(set(result["clusters"])) if clusters is None
                                      else clusters),
                         **{k: round(v, 4) if isinstance(v, float) else v
                            for k, v in figures.items()}, "note": note})

    counts = part.groupby("complex_type").agg(n=("code", "size"), k=("cluster", "nunique"))
    print(f"\n  {n} complexes in {part.cluster.nunique()} clusters: "
          + ", ".join(f"{t} {counts.loc[t, 'n']} in {counts.loc[t, 'k']}"
                      for t in TYPES if t in counts.index))

    # Test 3, the endpoint.
    figures = summary(mean_endpoint(result, everyone),
                      [mean_endpoint(result, d) for d in draws])
    positive = figures["p05"] > 0
    print(f"\n  endpoint, within-type rank correlation: {figures['value']:+.3f}"
          f"   5th percentile {figures['p05']:+.3f}"
          f"   95% interval [{figures['low']:+.3f}, {figures['high']:+.3f}]")
    print(f"    -> {'POSITIVE' if positive else 'not positive'}: the 5th percentile is"
          f" {'above' if positive else 'not above'} zero."
          f" Detectable with 80% power: rho {DETECTABLE['pooled']}.")
    record("endpoint: within-type rank correlation", figures,
           "positive" if positive else "not positive")

    figures = summary(mean_r_squared(result, everyone),
                      [mean_r_squared(result, d) for d in draws])
    print(f"  R^2 against each type's mean error (secondary): {figures['value']:+.3f}"
          f"   95% interval [{figures['low']:+.3f}, {figures['high']:+.3f}]")
    record("R^2 against each type's mean error (secondary)", figures)

    # The primary complexes, pre-specified secondary result.
    primary = np.flatnonzero(result["types"] == "primary")
    primary_draws = [primary[d] for d in cluster_draws(result["clusters"][primary])]
    figures = summary(mean_endpoint(result, primary),
                      [mean_endpoint(result, d) for d in primary_draws])
    figures["n"] = len(primary)
    print(f"  primary complexes only (secondary), {len(primary)} complexes:"
          f" Spearman {figures['value']:+.3f}   5th percentile {figures['p05']:+.3f}"
          f"   95% interval [{figures['low']:+.3f}, {figures['high']:+.3f}]."
          f" Detectable: rho {DETECTABLE['primary']}.")
    record("primary complexes only: Spearman (secondary)",
           {k: v for k, v in figures.items() if k != "n"},
           f"{len(primary)} complexes; {'positive' if figures['p05'] > 0 else 'not positive'}",
           rows=len(primary), clusters=len(set(result["clusters"][primary])))

    # Importance and direction (DECISION 6b).
    folds = result["folds"]
    per_complex = result["rise"].mean(axis=0)          # complexes x features
    print("\n  permutation importance: rise in squared error, (kcal/mol)^2"
          "\n  feature                    mean   5th pct   95% interval        "
          f"spread over the {len(folds)} folds (min / median / max)   direction")
    verdict = "not supported"
    for f, name in enumerate(result["features"]):
        values = per_complex[:, f]
        figures = summary(float(values.mean()), [float(values[d].mean()) for d in draws])
        above = figures["p05"] > 0
        spread = folds[f"importance {name}"]
        line = (f"  {name:24s} {figures['value']:+7.3f}  {figures['p05']:+7.3f}"
                f"   [{figures['low']:+.3f}, {figures['high']:+.3f}]"
                f"   {spread.min():+.3f} / {spread.median():+.3f} / {spread.max():+.3f}")
        note = "above zero" if above else "not above zero"
        if f"direction {name}" in folds:
            direction = folds[f"direction {name}"]
            sign = "positive" if direction.mean() > 0 else "not positive"
            line += f"   {direction.mean():+.3f} ({sign})"
            note += f"; direction {direction.mean():+.4f}, {sign}"
            record(f"direction of {name}, mean over folds", {
                "value": float(direction.mean()), "low": float(direction.min()),
                "high": float(direction.max())}, "range over the 25 folds")
            if name == "mobility":
                verdict = "supported" if above and direction.mean() > 0 else "not supported"
                if above and direction.mean() <= 0:
                    verdict = "not supported (opposite direction)"
        print(line)
        record(f"importance of {name}", figures, note)

    print(f"\n  section 6.2, mobility measured as {mobility}: {verdict.upper()}")
    record("section 6.2 verdict", {}, f"{mobility}: {verdict}")
    chosen = folds.groupby(["chosen min_samples_leaf", "chosen max_features"]).size()
    print("  settings chosen in the 25 outer folds: "
          + ", ".join(f"leaf {a}, features {b}: {c}" for (a, b), c in chosen.items()))
    return verdict


def main() -> int:
    table = load_table()
    assert table[COLUMNS[:3] + ["b_ratio", "loop_fraction", "resolution", "ics_total",
                                "nis_apolar", "nis_charged", "error"]].notna().all().all()

    runs = [("primary run", RESOLUTION, "b_ratio"),
            ("loop-fraction check (section 5.3)", RESOLUTION, "loop_fraction"),
            ("3.0 A sensitivity subset (DECISION 3)", SENSITIVITY_RESOLUTION, "b_ratio")]
    rows, verdicts, fold_tables, predictions = [], {}, [], []
    for run_name, resolution, mobility in runs:
        part = subset(table, resolution)
        print(f"\n=== {run_name}: X-ray, resolution <= {resolution} A,"
              f" mobility = {mobility} ===", flush=True)
        result = run(part, mobility)
        verdicts[run_name] = report(result, run_name, mobility, rows)
        fold_tables.append(result["folds"].assign(run=run_name))
        for repeat, values in enumerate(result["predicted"]):
            predictions.append(pd.DataFrame({
                "run": run_name, "code": part.code, "complex_type": part.complex_type,
                "cluster": part.cluster, "repeat": repeat,
                "predicted_error": values.round(4)}))

    first, check = verdicts[runs[0][0]], verdicts[runs[1][0]]
    agree = first.split(" (")[0] == check.split(" (")[0]
    print(f"\n=== section 5.3: B-factor ratio {first}, loop fraction {check}:"
          f" {'AGREE' if agree else 'DISAGREE'} ===")
    rows.append({"run": "section 5.3", "quantity": "agreement",
                 "note": f"{'agree' if agree else 'disagree'}: b_ratio {first},"
                         f" loop_fraction {check}"})

    pd.DataFrame(rows).to_csv(OUT, index=False)
    pd.concat(fold_tables).to_csv(FOLDS_OUT, index=False)
    pd.concat(predictions).to_csv(PREDICTIONS_OUT, index=False)
    print(f"\ntables: {OUT.relative_to(ROOT)}, {FOLDS_OUT.relative_to(ROOT)},"
          f" {PREDICTIONS_OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
