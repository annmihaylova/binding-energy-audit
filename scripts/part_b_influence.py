"""Part B, post hoc: how much do single complexes carry the head-to-head?

The head-to-head (`scripts/part_b_head_to_head.py`) reports each model's MAE
minus PRODIGY's on the 48 primary complexes. With 48 complexes a mean can rest
on one or two of them, and the README already says so for the constant: 3VR6
and 3SF4 have 217 and 178 interface contacts, the training set stops at 136,
and they are PRODIGY's two largest errors. This script asks the same of every
model, and writes down the figures instead of leaving them to a sentence.

For each feature set and each model it reports:

  - the difference in MAE on all 48, checked against results/part_b.csv;
  - the same difference with each cluster left out in turn: the lowest and the
    highest value, and which cluster produces each. No complex is named in
    advance, so this part does not depend on having looked at the errors;
  - the difference without the complexes whose number of interface contacts
    lies outside the training set's range. The rule is about the features, not
    about the errors, and on this hold-out it selects 3VR6 and 3SF4;
  - how the difference on all 48 splits between those complexes and the rest.
    The two parts add up to the difference. Where both have the model's sign,
    the first is also given as a share of the whole; where they have opposite
    signs a share would mean nothing and none is given;
  - how many of the 48 the model predicts closer than PRODIGY does.

Every difference carries a 95% interval from the head-to-head's own cluster
bootstrap (10 000 resamples of whole clusters, seed 0, predictions held fixed).
On all 48 the resamples are the head-to-head's, and the script first checks
that they give back the 98.3% interval results/part_b.csv records. For the
complexes inside the training range, the clusters of those complexes are
resampled. The share is a ratio whose denominator has an interval that
includes zero, so it gets no interval of its own: read the two parts instead.
The leave-one-out figures are a spread already and get none either.

**This is post hoc.** The forest's share was computed in a check on
2026-12-26 before this script existed, and the two complexes were first noticed
after Part B's results were known (`LIMITATIONS.md`). Nothing here is a reason
to remove a complex: the preregistration fixes the 48, and test 2 is unchanged.
Exploratory under `DECISION 10`.

The models are not read from disk, because Part B does not save them. Each is
tuned again on the 81 by the head-to-head's own function, which is
deterministic, and its MAE on the 48 must equal the committed one to four
decimals before anything else is computed.

Usage:
    .venv/Scripts/python scripts/part_b_influence.py

Writes results/part_b_influence.csv. Takes about ten minutes.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from part_b_head_to_head import (BOOTSTRAP_REPEATS, FEATURE_SETS,  # noqa: E402
                                 MODELS, REPORT_LEVEL, SEED, TEST_LEVEL,
                                 draw_resamples, interval, load_primary,
                                 load_training, tune)

ROOT = Path(__file__).resolve().parent.parent
PART_B = ROOT / "results" / "part_b.csv"
OUT = ROOT / "results" / "part_b_influence.csv"

CONSTANT = "constant (training mean)"
COLUMNS = ["feature_set", "model", "quantity", "value", "low", "high", "interval",
           "n", "note"]
BOOTSTRAP_NOTE = f"{REPORT_LEVEL:.0%} cluster bootstrap, paired; predictions held fixed"


def committed_mae(feature_set: str, model: str) -> float:
    """The hold-out MAE results/part_b.csv records for one model."""
    table = pd.read_csv(PART_B)
    row = table[(table.feature_set == feature_set) & (table.model == model)
                & (table.quantity == "MAE, primary hold-out")]
    if len(row) != 1:
        sys.exit(f"results/part_b.csv has {len(row)} rows for {feature_set}/{model}")
    return float(row.value.iloc[0])


def committed_interval(feature_set: str, model: str) -> tuple[float, float]:
    """The interval results/part_b.csv records for one model's MAE difference."""
    table = pd.read_csv(PART_B)
    row = table[(table.feature_set == feature_set) & (table.model == model)
                & (table.quantity == "MAE difference vs PRODIGY, primary hold-out")]
    if len(row) != 1:
        sys.exit(f"results/part_b.csv has {len(row)} difference rows for"
                 f" {feature_set}/{model}")
    return float(row.low.iloc[0]), float(row.high.iloc[0])


def mean_interval(values: np.ndarray, resamples: list[np.ndarray],
                  level: float = REPORT_LEVEL) -> tuple[float, float]:
    """Interval of the mean of one number per complex, over cluster resamples.

    Everything this script reports is such a mean: a difference in MAE is the
    mean of (model's error minus PRODIGY's error) over the complexes.
    """
    return interval([float(values[take].mean()) for take in resamples], level)


def main() -> int:
    rows: list[dict] = []
    print("POST HOC, added 2026-12-26 after a check of the repository. Test 2 is unchanged.\n")

    for set_name, columns in FEATURE_SETS.items():
        x_train, y_train = load_training(columns["training"])
        primary = load_primary(columns["holdout"])
        x_test = primary[columns["holdout"]].to_numpy(dtype=float)
        measured = primary.dg_exp.to_numpy()
        clusters = primary.cluster.to_numpy()
        codes = primary.code.to_numpy()

        # Total interface contacts: the six contact classes, the first six features.
        contacts_train = x_train[:, :6].sum(axis=1)
        contacts_test = x_test[:, :6].sum(axis=1)
        outside = (contacts_test < contacts_train.min()) | (contacts_test > contacts_train.max())
        prodigy_error = np.abs(primary.dg_pred.to_numpy() - measured)
        # The head-to-head's resamples of the 48, and resamples of the clusters
        # of the complexes inside the range, drawn the same way.
        resamples = draw_resamples(clusters, BOOTSTRAP_REPEATS, SEED)
        resamples_inside = draw_resamples(clusters[~outside], BOOTSTRAP_REPEATS, SEED)

        print(f"=== {set_name}: {len(primary)} primary complexes in"
              f" {len(set(clusters))} clusters")
        print(f"  training contacts run {contacts_train.min():.0f} to"
              f" {contacts_train.max():.0f}; outside that range: "
              + ", ".join(f"{c} ({n:.0f} contacts, PRODIGY error {e:.3f})"
                          for c, n, e in zip(codes[outside], contacts_test[outside],
                                             prodigy_error[outside])))
        print(f"  PRODIGY's MAE: all {prodigy_error.mean():.3f},"
              f" inside the range {prodigy_error[~outside].mean():.3f}\n")

        predictions = {CONSTANT: np.full(len(primary), y_train.mean())}
        for name in MODELS:
            search = tune(name, x_train, y_train)
            predictions[name] = search.predict(x_test)
            print(f"  tuned {name}: {search.best_params_}", flush=True)

        for name, predicted in predictions.items():
            error = np.abs(predicted - measured)
            recorded = committed_mae(set_name, name)
            if abs(round(float(error.mean()), 4) - recorded) > 1e-9:
                sys.exit(f"{set_name}/{name}: MAE {error.mean():.4f} disagrees with the"
                         f" committed {recorded:.4f}; the refit is not the head-to-head's")

            # Per complex: positive where the model is closer than PRODIGY.
            gain = prodigy_error - error
            difference = -gain.mean()               # model's MAE minus PRODIGY's
            without = {label: -gain[clusters != label].mean()
                       for label in sorted(set(clusters))}
            lowest = min(without, key=without.get)
            highest = max(without, key=without.get)
            inside = -gain[~outside].mean()
            # The difference on all 48 is a sum over complexes divided by 48,
            # so it splits exactly into what each of the two groups adds.
            from_outside = -gain[outside].sum() / len(gain)
            from_inside = -gain[~outside].sum() / len(gain)
            same_sign = from_outside * from_inside > 0
            share = from_outside / difference if same_sign else np.nan

            # The same resamples must give back the head-to-head's own interval.
            if name in MODELS:
                low, high = mean_interval(-gain, resamples, TEST_LEVEL)
                recorded_low, recorded_high = committed_interval(set_name, name)
                if (abs(round(low, 4) - recorded_low) > 1e-9
                        or abs(round(high, 4) - recorded_high) > 1e-9):
                    sys.exit(f"{set_name}/{name}: interval [{low:.4f}, {high:.4f}]"
                             f" disagrees with the committed [{recorded_low:.4f},"
                             f" {recorded_high:.4f}]; the resamples are not the"
                             " head-to-head's")

            ci_all = mean_interval(-gain, resamples)
            ci_inside = mean_interval(-gain[~outside], resamples_inside)
            ci_from_outside = mean_interval(-gain * outside, resamples)
            ci_from_inside = mean_interval(-gain * ~outside, resamples)
            closer = (gain > 0).astype(float)
            ci_closer = mean_interval(closer, resamples)

            print(f"\n  {name}")
            print(f"    MAE minus PRODIGY's, all {len(primary)}: {difference:+.3f}"
                  f" [{ci_all[0]:+.3f}, {ci_all[1]:+.3f}]   (model {error.mean():.3f})")
            print(f"    one cluster left out: from {without[lowest]:+.3f} (without {lowest})"
                  f" to {without[highest]:+.3f} (without {highest})")
            print(f"    inside the training range of contacts, {int((~outside).sum())}"
                  f" complexes: {inside:+.3f} [{ci_inside[0]:+.3f}, {ci_inside[1]:+.3f}]"
                  f"   (model {error[~outside].mean():.3f},"
                  f" PRODIGY {prodigy_error[~outside].mean():.3f})")
            print(f"    of the {difference:+.3f}: {from_outside:+.3f}"
                  f" [{ci_from_outside[0]:+.3f}, {ci_from_outside[1]:+.3f}] from the"
                  f" {int(outside.sum())} outside the range, {from_inside:+.3f}"
                  f" [{ci_from_inside[0]:+.3f}, {ci_from_inside[1]:+.3f}] from the rest"
                  + (f"  ({share:.1%} from the {int(outside.sum())})" if same_sign
                     else "  (opposite signs, so no share)"))
            print(f"    closer than PRODIGY on {int((gain > 0).sum())} of {len(primary)}:"
                  f" a share of {closer.mean():.3f} [{ci_closer[0]:.3f}, {ci_closer[1]:.3f}]")

            base = {"feature_set": set_name, "model": name}
            rows.append({**base, "quantity": "MAE minus PRODIGY's, all primary",
                         "value": round(difference, 4), "low": round(ci_all[0], 4),
                         "high": round(ci_all[1], 4), "interval": BOOTSTRAP_NOTE,
                         "n": len(primary)})
            rows.append({**base, "quantity": "one cluster left out, lowest",
                         "value": round(without[lowest], 4), "n": int((clusters != lowest).sum()),
                         "note": f"without {lowest}"})
            rows.append({**base, "quantity": "one cluster left out, highest",
                         "value": round(without[highest], 4),
                         "n": int((clusters != highest).sum()), "note": f"without {highest}"})
            rows.append({**base, "quantity": "MAE minus PRODIGY's, inside the training"
                                             " range of contacts",
                         "value": round(inside, 4), "low": round(ci_inside[0], 4),
                         "high": round(ci_inside[1], 4), "interval": BOOTSTRAP_NOTE,
                         "n": int((~outside).sum()),
                         "note": "without " + " ".join(codes[outside])})
            rows.append({**base, "quantity": "MAE, inside the training range of contacts",
                         "value": round(float(error[~outside].mean()), 4),
                         "n": int((~outside).sum())})
            rows.append({**base, "quantity": "part of the difference from complexes"
                                             " outside the range",
                         "value": round(float(from_outside), 4),
                         "low": round(ci_from_outside[0], 4),
                         "high": round(ci_from_outside[1], 4), "interval": BOOTSTRAP_NOTE,
                         "n": int(outside.sum()), "note": " ".join(codes[outside])})
            rows.append({**base, "quantity": "part of the difference from complexes"
                                             " inside the range",
                         "value": round(float(from_inside), 4),
                         "low": round(ci_from_inside[0], 4),
                         "high": round(ci_from_inside[1], 4), "interval": BOOTSTRAP_NOTE,
                         "n": int((~outside).sum())})
            rows.append({**base, "quantity": "share of the difference from complexes"
                                             " outside the range",
                         "value": round(float(share), 4) if same_sign else "",
                         "n": int(outside.sum()),
                         "note": "" if same_sign else "not given: the two parts have"
                                                      " opposite signs"})
            rows.append({**base, "quantity": "complexes predicted closer than PRODIGY",
                         "value": int((gain > 0).sum()), "n": len(primary)})
            rows.append({**base, "quantity": "share predicted closer than PRODIGY",
                         "value": round(float(closer.mean()), 4),
                         "low": round(ci_closer[0], 4), "high": round(ci_closer[1], 4),
                         "interval": BOOTSTRAP_NOTE, "n": len(primary)})

        rows.append({"feature_set": set_name, "model": "PRODIGY",
                     "quantity": "MAE, inside the training range of contacts",
                     "value": round(float(prodigy_error[~outside].mean()), 4),
                     "n": int((~outside).sum())})
        print()

    print("  Status: exploratory and post hoc (DECISION 10). Not a reason to remove a\n"
          "  complex; the 48 are fixed by the preregistration.")
    pd.DataFrame(rows, columns=COLUMNS).to_csv(OUT, index=False)
    print(f"\ntable: {OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
