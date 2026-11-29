"""How much of PRODIGY's published accuracy is optimism, and the non-cognate finding.

Produces the numbers in PREREGISTRATION.md section 1.5 and the two items in
LIMITATIONS.md that rest on them:

  - the published R of 0.737 is an in-sample fit, with feature selection done on
    the same data, so part of any drop on a hold-out is optimism rather than
    failure to generalize;
  - non-cognate complexes are all predicted to bind more strongly than measured,
    which is recorded as a hypothesis for the hold-out, not as a finding.

Everything here is computed inside the training set. No hold-out is involved.

Usage:
    .venv/Scripts/python scripts/resample_training_fit.py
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
CV_REPEATS = 10
CV_FOLDS = 4

# Model 6's six terms, in the order the paper's Equation 2 lists them. "ICS" is a
# typo in the published column header, kept so the file parses.
FEATURES = [
    "ICs_charged-charged",
    "ICs_charged-apolar",
    "ICs_polar-polar",
    "ICS_polar-apolar",
    "NIS_apolar",
    "NIS_charged",
]


# ---------------------------------------------------------------- linear algebra

def solve(matrix: list[list[float]], rhs: list[float]) -> list[float]:
    """Gaussian elimination with partial pivoting."""
    n = len(matrix)
    m = [row[:] + [rhs[i]] for i, row in enumerate(matrix)]
    for col in range(n):
        pivot = max(range(col, n), key=lambda r: abs(m[r][col]))
        if abs(m[pivot][col]) < 1e-12:
            raise ValueError("singular matrix")
        m[col], m[pivot] = m[pivot], m[col]
        for r in range(n):
            if r == col:
                continue
            factor = m[r][col] / m[col][col]
            for c in range(col, n + 1):
                m[r][c] -= factor * m[col][c]
    return [m[i][n] / m[i][i] for i in range(n)]


def fit(rows: list[list[float]], targets: list[float]):
    """Ordinary least squares with an intercept."""
    n, p = len(rows), len(rows[0])
    design = [[1.0] + list(r) for r in rows]
    size = p + 1
    xtx = [[sum(design[i][a] * design[i][b] for i in range(n)) for b in range(size)]
           for a in range(size)]
    xty = [sum(design[i][a] * targets[i] for i in range(n)) for a in range(size)]
    coef = solve(xtx, xty)
    return coef[1:], coef[0]


def apply(weights: list[float], intercept: float, row: list[float]) -> float:
    return intercept + sum(w * x for w, x in zip(weights, row))


# ----------------------------------------------------------------- statistics

def pearson(xs: list[float], ys: list[float]) -> float:
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    num = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    dx = sum((a - mx) ** 2 for a in xs)
    dy = sum((b - my) ** 2 for b in ys)
    return num / math.sqrt(dx * dy)


def rmse(a: list[float], b: list[float]) -> float:
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)) / len(a))


def exact_two_sided_sign_test(successes: int, trials: int) -> float:
    """Sum the probabilities of every outcome no more likely than the observed one."""
    def pmf(k: int) -> float:
        return math.comb(trials, k) * 0.5 ** trials
    observed = pmf(successes)
    return sum(pmf(k) for k in range(trials + 1) if pmf(k) <= observed + 1e-15)


def main() -> int:
    with TRAIN.open(newline="", encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh) if r.get("PDB")]

    # The paper works with absolute values of dG.
    measured = [abs(float(r["DG"])) for r in rows]
    published = [abs(float(r["DG_pred"])) for r in rows]
    design = [[float(r[f]) for f in FEATURES] for r in rows]
    klass = [r["Functional_class"] for r in rows]
    n = len(rows)

    print(f"training complexes: {n}\n")

    print("--- how much of the published accuracy is optimism ---")
    r_published = pearson(published, measured)
    print(f"  published predictions, in-sample  R = {r_published:.3f}   "
          f"RMSE = {rmse(published, measured):.2f}")

    weights, intercept = fit(design, measured)
    refit = [apply(weights, intercept, row) for row in design]
    print(f"  same six terms refit, in-sample   R = {pearson(refit, measured):.3f}   "
          f"RMSE = {rmse(refit, measured):.2f}")

    loo = []
    for i in range(n):
        others = [j for j in range(n) if j != i]
        w, b = fit([design[j] for j in others], [measured[j] for j in others])
        loo.append(apply(w, b, design[i]))
    r_loo = pearson(loo, measured)
    print(f"  leave-one-out                     R = {r_loo:.3f}   "
          f"RMSE = {rmse(loo, measured):.2f}")

    rng = random.Random(SEED)
    fold_scores = []
    for _ in range(CV_REPEATS):
        order = list(range(n))
        rng.shuffle(order)
        out_of_fold = [0.0] * n
        for k in range(CV_FOLDS):
            test = set(order[k::CV_FOLDS])
            train_idx = [j for j in range(n) if j not in test]
            w, b = fit([design[j] for j in train_idx], [measured[j] for j in train_idx])
            for j in test:
                out_of_fold[j] = apply(w, b, design[j])
        fold_scores.append(pearson(out_of_fold, measured))
    r_cv = sum(fold_scores) / len(fold_scores)
    print(f"  {CV_FOLDS}-fold, repeated {CV_REPEATS}x          R = {r_cv:.3f}   "
          f"(repeats span {min(fold_scores):.3f} to {max(fold_scores):.3f})")
    print(f"\n  optimism, in-sample minus honest: "
          f"{r_published - r_loo:.3f} (LOO) to {r_published - r_cv:.3f} (4-fold)")
    print("  Note the published fit also selected its features on these same 81")
    print("  complexes by AIC stepwise regression, which this refit does not redo,")
    print("  so the optimism above is a lower bound.")

    # Positive signed error means the model predicts a stronger complex than measured.
    signed = [p - m for p, m in zip(published, measured)]
    cognate = [i for i in range(n) if klass[i] != "NC"]
    noncognate = [i for i in range(n) if klass[i] == "NC"]

    print(f"\n--- non-cognate complexes ---")
    print(f"  functional classes: "
          f"{ {c: klass.count(c) for c in sorted(set(klass))} }")
    overpredicted = sum(1 for i in noncognate if signed[i] > 0)
    print(f"  non-cognate: {len(noncognate)} "
          f"({', '.join(rows[i]['PDB'].replace('.pdb', '') for i in noncognate)})")
    print(f"  predicted stronger than measured: {overpredicted} of {len(noncognate)}")
    p_two = exact_two_sided_sign_test(overpredicted, len(noncognate))
    print(f"  exact two-sided sign test: p = {p_two:.4f}")

    # A generator of its own, so this interval does not depend on how many draws
    # the cross-validation above happened to consume.
    boot_rng = random.Random(SEED)
    diffs = []
    for _ in range(BOOTSTRAP_REPEATS):
        a = sum(signed[noncognate[boot_rng.randrange(len(noncognate))]]
                for _ in noncognate) / len(noncognate)
        b = sum(signed[cognate[boot_rng.randrange(len(cognate))]]
                for _ in cognate) / len(cognate)
        diffs.append(a - b)
    diffs.sort()
    lo = diffs[int(0.025 * len(diffs))]
    hi = diffs[int(0.975 * len(diffs))]
    mean_nc = sum(signed[i] for i in noncognate) / len(noncognate)
    mean_rest = sum(signed[i] for i in cognate) / len(cognate)
    print(f"  mean signed error: non-cognate {mean_nc:+.2f}, rest {mean_rest:+.2f}")
    # The point estimate is the observed difference; the bootstrap gives only
    # the interval around it.
    print(f"  difference: {mean_nc - mean_rest:+.2f}, bootstrap 95% CI [{lo:+.2f}, {hi:+.2f}]")

    classes = len(set(klass))
    print(f"\n  This was found by inspecting all {classes} functional classes rather than")
    print(f"  predicted in advance. A conservative Bonferroni bound is "
          f"{min(1.0, p_two * classes):.3f}.")
    print("  It is in-sample and is treated as a hypothesis for the hold-out.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
