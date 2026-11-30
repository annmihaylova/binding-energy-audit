"""Composition of PRODIGY's training set, and why the hold-out is split by it.

Produces the numbers quoted in PREREGISTRATION.md section 3.5: the spread of
measured affinities inside the antibody subgroup against the rest, with a
bootstrap interval on the ratio, plus the correlation on that subgroup shown
only to make clear why it is not used. It also gives the share of the total
error carried by the worst few complexes, quoted in DECISION 4.

Runs on the training set. No hold-out, no model fitting.

Usage:
    .venv/Scripts/python scripts/training_set_composition.py
"""

from __future__ import annotations

import csv
import math
import random
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TRAIN = ROOT / "data" / "raw" / "PRODIGY_dataset.csv"

SEED = 0
BOOTSTRAP_REPEATS = 10_000
# Classes A (antibody-antigen) and AB (antibody-antigen, bound antibody) in the
# benchmark's own annotation.
ANTIBODY_CLASSES = {"A", "AB"}
# Strata below this many complexes are not analysed; see CLAUDE.md.
STRATUM_FLOOR = 15
# How many of the worst-predicted complexes DECISION 4's error share counts.
WORST = 4


def sd(values: list[float]) -> float:
    mean = sum(values) / len(values)
    return math.sqrt(sum((v - mean) ** 2 for v in values) / (len(values) - 1))


def pearson(xs: list[float], ys: list[float]) -> float:
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    num = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    dx = sum((a - mx) ** 2 for a in xs)
    dy = sum((b - my) ** 2 for b in ys)
    return num / math.sqrt(dx * dy)


def percentile(sorted_values: list[float], p: float) -> float:
    return sorted_values[min(len(sorted_values) - 1, int(p * len(sorted_values)))]


def main() -> int:
    with TRAIN.open(newline="", encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh) if r.get("PDB")]

    # The paper works with absolute values of dG throughout.
    measured = [abs(float(r["DG"])) for r in rows]
    predicted = [abs(float(r["DG_pred"])) for r in rows]
    klass = [r["Functional_class"] for r in rows]

    antibody = [i for i, c in enumerate(klass) if c in ANTIBODY_CLASSES]
    rest = [i for i, c in enumerate(klass) if c not in ANTIBODY_CLASSES]

    print(f"training set: {len(rows)} complexes")
    print("functional classes:",
          {c: klass.count(c) for c in sorted(set(klass))})
    print(f"antibody share: {len(antibody)}/{len(rows)} = "
          f"{len(antibody) / len(rows):.0%}\n")

    print("--- measured |dG| by group ---")
    print(f"{'group':<18} {'n':>3} {'mean':>7} {'SD':>6} {'range':>14} {'mean |err|':>11}")
    for label, idx in (("antibody (A, AB)", antibody), ("everything else", rest)):
        vals = [measured[i] for i in idx]
        err = [abs(predicted[i] - measured[i]) for i in idx]
        print(f"{label:<18} {len(idx):>3} {sum(vals) / len(vals):>7.2f} {sd(vals):>6.2f} "
              f"{min(vals):>6.1f} - {max(vals):<5.1f} {sum(err) / len(err):>11.2f}")

    ab_vals = [measured[i] for i in antibody]
    rest_vals = [measured[i] for i in rest]
    ratio = sd(rest_vals) / sd(ab_vals)

    rng = random.Random(SEED)
    ratios = []
    for _ in range(BOOTSTRAP_REPEATS):
        a = [ab_vals[rng.randrange(len(ab_vals))] for _ in ab_vals]
        b = [rest_vals[rng.randrange(len(rest_vals))] for _ in rest_vals]
        sa = sd(a)
        if sa > 0:
            ratios.append(sd(b) / sa)
    ratios.sort()
    below_one = sum(1 for r in ratios if r < 1) / len(ratios)

    print(f"\n--- spread ratio, rest over antibody ---")
    print(f"  observed {ratio:.2f}   95% CI [{percentile(ratios, 0.025):.2f}, "
          f"{percentile(ratios, 0.975):.2f}]")
    print(f"  share of resamples below 1: {below_one:.4f}")
    print("  This is the statement the hold-out split rests on. A ratio is a")
    print("  statement about spread, which is estimated stably at this sample size.")

    # Shown deliberately: the same subgroup, a correlation instead of a spread.
    r_ab = pearson([predicted[i] for i in antibody], ab_vals)
    rs = []
    for _ in range(BOOTSTRAP_REPEATS):
        s = [antibody[rng.randrange(len(antibody))] for _ in antibody]
        try:
            rs.append(pearson([predicted[i] for i in s], [measured[i] for i in s]))
        except (ZeroDivisionError, ValueError):
            continue
    rs.sort()

    print(f"\n--- the same {len(antibody)} complexes, correlation instead ---")
    print(f"  R = {r_ab:.3f}   95% CI [{percentile(rs, 0.025):.2f}, "
          f"{percentile(rs, 0.975):.2f}]")
    print(f"  n = {len(antibody)} is below the {STRATUM_FLOOR}-complex floor, and the")
    print("  interval runs from negative to strong. This number is NOT used anywhere;")
    print("  it is computed here only to show why the design rests on the spread.")

    # DECISION 4: how much of RMSE and of MAE comes from a few complexes. The four
    # worst are the same either way, since squaring keeps the order.
    errors = sorted((abs(p - m) for p, m in zip(predicted, measured)), reverse=True)
    squares = [e * e for e in errors]
    print(f"\n--- share of the error from the {WORST} worst of {len(errors)} complexes ---")
    print(f"  squared error (RMSE)  {sum(squares[:WORST]) / sum(squares):.0%}")
    print(f"  absolute error (MAE)  {sum(errors[:WORST]) / sum(errors):.0%}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
