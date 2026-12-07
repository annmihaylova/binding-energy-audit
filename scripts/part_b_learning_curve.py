"""Part B learning curve: error on the primary hold-out against training-set size.

Exploratory (DECISION 16, point 4, and DECISION 10). It asks whether the
models would do better with more training data, which the head-to-head on all
81 complexes cannot show.

What is fixed in PREREGISTRATION.md, DECISION 16, point 4 and its amendment
of 2026-12-06:
  - sizes 20, 40 and 60: 20 random subsets of the 81 each, drawn without
    replacement with seeds 0 to 19; at 81 one subset, all of them, so no spread;
  - on each subset the whole procedure of the head-to-head is run: each of
    ridge, random forest and gradient boosting is tuned by repeated 5-fold CV
    on the subset, refitted on it, and predicts the primary hold-out, once on
    FS1 and once on FS2;
  - "PRODIGY" at a size is its six-term equation (Equation 2's six features
    and an intercept) refitted by least squares on the same subset;
  - the published PRODIGY is drawn as a horizontal line;
  - MAE leads, R is beside it; each subset is a point and the median a line;
  - the spread shown is over subsets; no bootstrap over the hold-out is added.

Every model at a given size and seed is trained on the same subset, so they can
be compared subset by subset.

Usage:
    .venv/Scripts/python scripts/part_b_learning_curve.py
    .venv/Scripts/python scripts/part_b_learning_curve.py --plot-only

The full run takes several hours, almost all of it the random forest's tuning.
--plot-only redraws the figure from results/learning_curve.csv.

Writes results/learning_curve.csv and figures/learning_curve.png.
"""

from __future__ import annotations

import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")                      # draw to a file, no window
import matplotlib.pyplot as plt            # noqa: E402
import numpy as np                         # noqa: E402
import pandas as pd                        # noqa: E402
from sklearn.linear_model import LinearRegression  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import part_b_head_to_head as head_to_head  # noqa: E402  (same data, grids and tuning)
from part_a_holdout import METRICS          # noqa: E402

# The random forest grows its trees in threads, and scikit-learn 1.9.1 warns
# about that once per forest, thousands of times in a full run. The warning
# concerns configuration passed to worker threads, which this script does not
# set, so it changes nothing and is silenced here.
warnings.filterwarnings("ignore", message=".*sklearn.utils.parallel.delayed.*")

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "learning_curve.csv"
FIGURE = ROOT / "figures" / "learning_curve.png"

SIZES = (20, 40, 60)
SUBSET_SEEDS = range(20)
FULL = 81

# Equation 2's six terms, as resample_training_fit.py lists them, in this
# project's own PRODIGY run (training) and in the hold-out table.
PRODIGY_TERMS = {
    "training": ["ICs_charged-charged_got", "ICs_charged-apolar_got",
                 "ICs_polar-polar_got", "ICS_polar-apolar_got",
                 "NIS_apolar_got", "NIS_charged_got"],
    "holdout": ["ics_charged_charged", "ics_charged_apolar", "ics_polar_polar",
                "ics_apolar_polar", "nis_apolar", "nis_charged"],
}

# The first three slots of the reference categorical palette, which stay
# distinguishable for every pair, colour-blind readers included. Each line also
# has its own marker, so colour is never the only cue.
STYLE = {
    "PRODIGY refitted": {"color": "#257de0", "marker": "o"},
    "FS1": {"color": "#f47230", "marker": "s"},
    "FS2": {"color": "#00b894", "marker": "^"},
}
INK, SECONDARY_INK, GRID = "#191919", "#666666", "#e7e7e7"


# ---------------------------------------------------------------- data

def load_data():
    """Training features for every model, the primary hold-out, and its measured dG."""
    training = (pd.read_csv(head_to_head.TRAINING)
                .merge(head_to_head.fs2_table("training"), left_on="PDB",
                       right_on="code", how="left"))
    if len(training) != FULL:
        sys.exit("the training table should hold 81 complexes")
    primary = head_to_head.load_primary(head_to_head.FEATURE_SETS["FS2"]["holdout"])
    return training, primary


def subsets() -> list[tuple[int, int | None, np.ndarray]]:
    """(size, seed, row positions) for every subset, the full set last."""
    drawn = []
    for size in SIZES:
        for seed in SUBSET_SEEDS:
            rows = np.random.default_rng(seed).choice(FULL, size=size, replace=False)
            drawn.append((size, seed, np.sort(rows)))
    drawn.append((FULL, None, np.arange(FULL)))
    return drawn


# ---------------------------------------------------------------- one subset

def scores(predicted: np.ndarray, measured: np.ndarray) -> dict:
    return {"MAE": METRICS["MAE"](predicted, measured), "R": METRICS["R"](predicted, measured)}


def run_subset(rows: np.ndarray, training: pd.DataFrame, primary: pd.DataFrame) -> list[dict]:
    """Fit every model on these training rows and score it on the primary hold-out."""
    measured = primary.dg_exp.to_numpy()
    y = training.DG_exp.to_numpy(dtype=float)[rows]
    results = []

    equation = LinearRegression().fit(
        training[PRODIGY_TERMS["training"]].to_numpy(dtype=float)[rows], y)
    predicted = equation.predict(primary[PRODIGY_TERMS["holdout"]].to_numpy(dtype=float))
    results.append({"model": "PRODIGY refitted", "feature_set": "", **scores(predicted, measured)})

    for set_name, columns in head_to_head.FEATURE_SETS.items():
        x = training[columns["training"]].to_numpy(dtype=float)[rows]
        x_test = primary[columns["holdout"]].to_numpy(dtype=float)
        for name in head_to_head.MODELS:
            predicted = head_to_head.tune(name, x, y).predict(x_test)
            results.append({"model": name, "feature_set": set_name,
                            **scores(predicted, measured)})
    return results


# ---------------------------------------------------------------- figure

def draw(table: pd.DataFrame, published: dict) -> None:
    """One row per model class, MAE on the left and R on the right."""
    # Each column shares one y scale, so the three classes can be compared by eye.
    fig, axes = plt.subplots(len(head_to_head.MODELS), 2, figsize=(10, 11),
                             sharex=True, sharey="col")
    sizes = [*SIZES, FULL]
    refit = table[table.model == "PRODIGY refitted"]

    for row, name in enumerate(head_to_head.MODELS):
        for col, metric in enumerate(("MAE", "R")):
            ax = axes[row, col]
            lines = [("PRODIGY refitted", refit)]
            for set_name in head_to_head.FEATURE_SETS:
                lines.append((set_name, table[(table.model == name)
                                              & (table.feature_set == set_name)]))
            for offset, (label, part) in zip((-1.2, 0, 1.2), lines):
                style = STYLE[label]
                # Each subset is one small point, nudged sideways so the three
                # lines do not hide each other; the median is the line.
                ax.scatter(part["size"] + offset, part[metric], s=14, alpha=0.45,
                           color=style["color"], marker=style["marker"], linewidths=0)
                medians = part.groupby("size")[metric].median().reindex(sizes)
                ax.plot(np.array(sizes) + offset, medians.to_numpy(), color=style["color"],
                        marker=style["marker"], markersize=6, linewidth=2,
                        label=label if label == "PRODIGY refitted" else f"{name}, {label}")
            ax.axhline(published[metric], color=SECONDARY_INK, linestyle="--", linewidth=1.2,
                       label="published PRODIGY")
            ax.set_title(f"{name}: {metric}", loc="left", fontsize=11, color=INK)
            ax.set_ylabel("MAE, kcal/mol" if metric == "MAE" else "Pearson R",
                          color=SECONDARY_INK)
            ax.set_xticks(sizes)
            ax.grid(axis="y", color=GRID, linewidth=0.8)
            ax.set_axisbelow(True)
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
            ax.tick_params(colors=SECONDARY_INK)
            if col == 0:
                ax.legend(fontsize=8, frameon=False, loc="upper right")
    for ax in axes[-1]:
        ax.set_xlabel("training complexes (81: one subset, no spread)", color=SECONDARY_INK)

    fig.suptitle("Learning curve on the 48 primary hold-out complexes (exploratory)",
                 x=0.02, ha="left", fontsize=13, color=INK)
    fig.text(0.02, 0.005, "Points: 20 subsets per size. Lines: medians. Lower MAE and "
             "higher R are better. Intervals at 81 are in results/part_b.csv.",
             fontsize=8, color=SECONDARY_INK)
    fig.tight_layout(rect=(0, 0.02, 1, 0.97))
    FIGURE.parent.mkdir(exist_ok=True)
    fig.savefig(FIGURE, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------- main

def main() -> int:
    training, primary = load_data()
    measured = primary.dg_exp.to_numpy()
    published = scores(primary.dg_pred.to_numpy(), measured)

    if "--plot-only" in sys.argv:
        draw(pd.read_csv(OUT), published)
        print(f"drawn: {FIGURE.relative_to(ROOT)}")
        return 0

    rows = []
    drawn = subsets()
    for i, (size, seed, subset) in enumerate(drawn, 1):
        for result in run_subset(subset, training, primary):
            rows.append({"size": size, "seed": "" if seed is None else seed, **result})
        print(f"  subset {i}/{len(drawn)}: size {size}, seed {seed}")

    table = pd.DataFrame(rows)
    table.to_csv(OUT, index=False)
    print(f"\nwritten: {OUT.relative_to(ROOT)}")

    print("\nmedian MAE on the primary hold-out by training size "
          f"(published PRODIGY: {published['MAE']:.3f})")
    label = table.model + table.feature_set.map(lambda s: f", {s}" if s else "")
    print(table.assign(label=label).pivot_table(index="label", columns="size",
                                                values="MAE", aggfunc="median")
          .round(3).to_string())

    draw(table, published)
    print(f"\ndrawn: {FIGURE.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
