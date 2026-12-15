"""Part C, sensitivity run: the ten-feature set of DECISION 7.

This is the primary run of scripts/part_c_error_model.py with two columns added:
the contact cluster count and the contact density, both from
scripts/sensitivity_features.py. Nothing else changes: the same complexes (X-ray,
2.5 A or better), the same random forest and tuning grid, the same folds and
seeds, the same bootstrap, the same endpoint and the same permutation importance
(DECISION 6b). The B-factor ratio is the mobility feature, as in the primary run.

DECISION 7 fixes how the result is used: it is reported beside the primary set and
never in its place, and no choice between the two sets is made from which gives
the better number. The script therefore prints the primary run's endpoint from
results/part_c.csv next to its own, and decides nothing from the comparison.

A complex for which either extra feature could not be computed is counted and
reported, not dropped silently; if there is one, the script stops, because
dropping it would need its own recorded decision.

Usage (after part_c_error_model.py and sensitivity_features.py):
    .venv/Scripts/python scripts/part_c_ten_features.py

Writes results/part_c_ten_features.csv, results/part_c_ten_features_folds.csv and
results/part_c_ten_features_predictions.csv, laid out like the primary run's.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from part_c_error_model import (  # noqa: E402
    NUMERIC, RESOLUTION, load_table, report, run, subset)

ROOT = Path(__file__).resolve().parent.parent
SENSITIVITY = ROOT / "results" / "sensitivity_features.csv"
PRIMARY_RESULTS = ROOT / "results" / "part_c.csv"
OUT = ROOT / "results" / "part_c_ten_features.csv"
FOLDS_OUT = ROOT / "results" / "part_c_ten_features_folds.csv"
PREDICTIONS_OUT = ROOT / "results" / "part_c_ten_features_predictions.csv"

RUN_NAME = "ten-feature sensitivity set (DECISION 7)"
# The two extra features, in the order DECISION 7 names them.
EXTRA = ["cluster_count", "contact_density"]


def main() -> int:
    table = load_table()
    extra = pd.read_csv(SENSITIVITY, usecols=["code", "status"] + EXTRA)
    table = table.merge(extra, on="code", how="left")

    part = subset(table, RESOLUTION)
    missing = part[part.status.ne("ok") | part[EXTRA].isna().any(axis=1)]
    print(f"{len(part)} complexes in the 2.5 A subset; "
          f"{len(missing)} without both extra features")
    if len(missing):
        print(missing[["code", "status"] + EXTRA].to_string(index=False))
        print("Stopping: dropping these would need its own recorded decision.")
        return 1

    numeric = NUMERIC + EXTRA
    print(f"\n=== {RUN_NAME}: X-ray, resolution <= {RESOLUTION} A,"
          f" mobility = b_ratio, {1 + len(numeric)} features ===", flush=True)
    result = run(part, "b_ratio", numeric)
    rows: list[dict] = []
    report(result, RUN_NAME, "b_ratio", rows)

    # The primary run's endpoint, beside this one. Nothing is decided from it.
    primary = pd.read_csv(PRIMARY_RESULTS)
    primary = primary[(primary.run == "primary run")
                      & primary.quantity.str.startswith("endpoint")]
    mine = pd.DataFrame(rows)
    mine = mine[mine.quantity.str.startswith("endpoint")]
    for label, frame in (("primary set, eight features", primary),
                         ("ten-feature set", mine)):
        r = frame.iloc[0]
        print(f"  endpoint, {label}: {r.value:+.3f}   5th percentile {r.p05:+.3f}"
              f"   95% interval [{r.low:+.3f}, {r.high:+.3f}]")
    print("  Reported beside each other; DECISION 7 excludes choosing between them.")

    pd.DataFrame(rows).to_csv(OUT, index=False)
    result["folds"].assign(run=RUN_NAME).to_csv(FOLDS_OUT, index=False)
    predictions = [pd.DataFrame({
        "run": RUN_NAME, "code": part.code, "complex_type": part.complex_type,
        "cluster": part.cluster, "repeat": repeat,
        "predicted_error": values.round(4)})
        for repeat, values in enumerate(result["predicted"])]
    pd.concat(predictions).to_csv(PREDICTIONS_OUT, index=False)
    print(f"\ntables: {OUT.relative_to(ROOT)}, {FOLDS_OUT.relative_to(ROOT)},"
          f" {PREDICTIONS_OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
