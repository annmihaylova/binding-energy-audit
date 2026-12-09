"""Section 3.6: can PRODIGY's systematic error be removed by a per-type constant?

Part A found that PRODIGY's error on TCR-pMHC complexes is not scatter around
zero but a one-sided offset: 53 of the 54 complexes are predicted to bind more
strongly than measured, by 4.59 kcal/mol. This script asks whether that offset
can be taken out. Everything below was fixed in `DECISION 18` before it ran:

  - the correction: one constant per complex type, subtracted from dg_pred. The
    constant is the **mean** signed error (dg_pred - dg_exp) over the complexes
    of that type in the training folds. The median would minimise mean absolute
    error directly, which is what the endpoint judges; the mean is used instead
    because it is the plain bias Part A already reports and is not chosen to
    flatter the metric;
  - the estimation: repeated 5-fold cross-validation split by cluster, 5
    repeats with seeds 0 to 4, the scheme of `DECISION 6` and `6a`. The constant
    is computed on the training folds and applied to the held-out fold, so no
    complex contributes to its own correction. Reported figures average the
    five repeats;
  - the endpoint, one comparison: on TCR-pMHC, the reduction in MAE,
    uncorrected minus corrected, with a 95% cluster bootstrap (`DECISION 14`,
    10 000 resamples, seed 0). The correction counts as working if the interval
    excludes zero. Antibody-antigen and primary are reported beside it with no
    verdict, so this is one comparison and not a family.

What this cannot do, recorded in `DECISION 18` before the run: subtracting one
constant leaves Pearson R and Spearman rho exactly unchanged, so the ranking of
complexes cannot improve. Cross-validation gives each fold its own constant, so
the pooled corrected predictions are a piecewise shift rather than a single one
and the correlations can move by a little. That movement is an artefact of the
fold-wise constants, not a gain in ranking, and the script prints both so the
size of it is visible.

Status: exploratory (`DECISION 10`). Not a fifth primary test.

Usage:
    .venv/Scripts/python scripts/part_a_offset.py

Writes results/part_a_offset.csv.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold

sys.path.insert(0, str(Path(__file__).resolve().parent))
from part_a_holdout import (ANALYSIS, BOOTSTRAP_REPEATS, HOLDOUT, SEED,  # noqa: E402
                            mae, pearson, spearman)
from part_c_error_model import cluster_draws  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "part_a_offset.csv"

# DECISION 18, following DECISION 6 and 6a.
FOLDS = 5
CV_SEEDS = range(5)
TYPES = ("tcr_pmhc", "antibody", "primary")
ENDPOINT_TYPE = "tcr_pmhc"


def load() -> pd.DataFrame:
    """The analysis set with PRODIGY's prediction and the measured value."""
    holdout = pd.read_csv(HOLDOUT, usecols=["code", "dg_exp", "dg_pred"])
    table = pd.read_csv(ANALYSIS).merge(holdout, on="code", how="left")
    assert table[["dg_exp", "dg_pred"]].notna().all().all()
    return table.sort_values("code").reset_index(drop=True)


def corrected_once(table: pd.DataFrame, seed: int) -> tuple[np.ndarray, list[dict]]:
    """Out-of-fold corrected predictions for one repeat, and the fold constants.

    Folds are drawn over the whole analysis set and split by cluster, as in
    Part C. Inside a fold the constant for a type is the mean signed error of
    that type's complexes in the training part only.
    """
    predicted = table.dg_pred.to_numpy()
    signed = predicted - table.dg_exp.to_numpy()
    types = table.complex_type.to_numpy()
    clusters = table.cluster.to_numpy()

    out = predicted.copy()
    records = []
    splitter = GroupKFold(FOLDS, shuffle=True, random_state=seed)
    for fold, (train, test) in enumerate(splitter.split(predicted, groups=clusters)):
        for name in TYPES:
            on_train = train[types[train] == name]
            on_test = test[types[test] == name]
            if len(on_test) == 0:
                continue
            if len(on_train) == 0:
                # No complex of this type to learn from: leave it uncorrected
                # and say so rather than inventing a constant.
                records.append({"repeat": seed, "fold": fold, "complex_type": name,
                                "constant": np.nan, "train_complexes": 0,
                                "test_complexes": len(on_test)})
                continue
            constant = float(signed[on_train].mean())
            out[on_test] = predicted[on_test] - constant
            records.append({"repeat": seed, "fold": fold, "complex_type": name,
                            "constant": constant, "train_complexes": len(on_train),
                            "test_complexes": len(on_test)})
    return out, records


def summary(point: float, values: list[float]) -> dict:
    values = np.asarray(values)
    defined = values[np.isfinite(values)]
    return {"value": point,
            "low": float(np.percentile(defined, 2.5)),
            "high": float(np.percentile(defined, 97.5)),
            "undefined": int(len(values) - len(defined))}


def main() -> int:
    table = load()
    measured = table.dg_exp.to_numpy()
    predicted = table.dg_pred.to_numpy()

    corrected = np.empty((len(CV_SEEDS), len(table)))
    fold_records: list[dict] = []
    for i, seed in enumerate(CV_SEEDS):
        corrected[i], records = corrected_once(table, seed)
        fold_records.extend(records)
    folds = pd.DataFrame(fold_records)

    rows: list[dict] = []
    print(f"{len(table)} complexes in {table.cluster.nunique()} clusters, "
          f"corrected by one constant per type, {FOLDS}-fold by cluster, "
          f"{len(CV_SEEDS)} repeats\n")

    for name in TYPES:
        part = np.flatnonzero(table.complex_type.to_numpy() == name)
        clusters = table.cluster.to_numpy()[part]
        n, k = len(part), len(set(clusters))
        is_endpoint = name == ENDPOINT_TYPE

        def uncorrected_mae(rows_in: np.ndarray) -> float:
            return mae(predicted[rows_in], measured[rows_in])

        def corrected_mae(rows_in: np.ndarray) -> float:
            return float(np.mean([mae(c[rows_in], measured[rows_in]) for c in corrected]))

        def reduction(rows_in: np.ndarray) -> float:
            return uncorrected_mae(rows_in) - corrected_mae(rows_in)

        draws = [part[d] for d in cluster_draws(clusters)]
        figures = summary(reduction(part), [reduction(d) for d in draws])
        works = figures["low"] > 0

        constants = folds.loc[folds.complex_type == name, "constant"].dropna()
        r_before, r_after = pearson(predicted[part], measured[part]), float(
            np.mean([pearson(c[part], measured[part]) for c in corrected]))
        rho_before, rho_after = spearman(predicted[part], measured[part]), float(
            np.mean([spearman(c[part], measured[part]) for c in corrected]))

        head = "ENDPOINT" if is_endpoint else "reported beside it, no verdict"
        print(f"=== {name}: {n} complexes in {k} clusters   [{head}]")
        print(f"  MAE uncorrected {uncorrected_mae(part):.3f}"
              f"   corrected {corrected_mae(part):.3f}"
              f"   reduction {figures['value']:+.3f}"
              f"   95% [{figures['low']:+.3f}, {figures['high']:+.3f}]")
        if is_endpoint:
            print(f"    -> {'WORKS' if works else 'not shown to work'}: the interval"
                  f" {'excludes' if works else 'includes'} zero.")
        print(f"  constant over the {len(constants)} folds: mean {constants.mean():+.3f},"
              f" min {constants.min():+.3f}, max {constants.max():+.3f}")
        print(f"  correlations, which a single constant cannot change:"
              f" R {r_before:+.3f} -> {r_after:+.3f},"
              f" rho {rho_before:+.3f} -> {rho_after:+.3f}"
              f"  (any movement is the fold-wise constants, not better ranking)\n")

        base = {"complex_type": name, "n": n, "clusters": k,
                "role": "endpoint" if is_endpoint else "reported beside, no verdict"}
        rows.append({**base, "quantity": "MAE uncorrected",
                     "value": round(uncorrected_mae(part), 4)})
        rows.append({**base, "quantity": "MAE corrected",
                     "value": round(corrected_mae(part), 4)})
        rows.append({**base, "quantity": "reduction in MAE",
                     **{k2: round(v, 4) if isinstance(v, float) else v
                        for k2, v in figures.items()},
                     "note": ("works" if works else "not shown to work") if is_endpoint
                             else "no verdict"})
        rows.append({**base, "quantity": "constant, mean over folds",
                     "value": round(float(constants.mean()), 4),
                     "low": round(float(constants.min()), 4),
                     "high": round(float(constants.max()), 4),
                     "note": f"{len(constants)} folds"})
        rows.append({**base, "quantity": "R before and after",
                     "value": round(r_before, 4), "high": round(r_after, 4),
                     "note": "a single constant cannot change R; fold-wise constants can"})
        rows.append({**base, "quantity": "rho before and after",
                     "value": round(rho_before, 4), "high": round(rho_after, 4),
                     "note": "a single constant cannot change rho"})

    missing = folds.constant.isna().sum()
    if missing:
        print(f"  folds with no training complex of a type, left uncorrected: {missing}")
    print("  Status: exploratory (DECISION 10). Not a fifth primary test.")

    pd.DataFrame(rows).to_csv(OUT, index=False)
    print(f"\ntable: {OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
