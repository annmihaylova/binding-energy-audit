"""How much of PRODIGY's published accuracy is optimism, and the non-cognate finding.

Produces the numbers in PREREGISTRATION.md section 1.5 and the two items in
LIMITATIONS.md that rest on them:

  - the published R of 0.737 is an in-sample fit, with feature selection done on
    the same data, so part of any drop on a hold-out is optimism rather than
    failure to generalize;
  - non-cognate complexes are all predicted to bind more strongly than measured.
    It was first recorded as a hypothesis for the hold-out. DECISION 8a withdrew
    that: the NC class is the weaker member of a pair of closely related
    complexes (Kastritis 2011, Table II), so the finding follows largely from
    how the class is chosen. The pairs are printed at the end.

Everything here is computed inside the training set. No hold-out is involved.

Added 2026-12-26: the original paper reports its own cross-validation, in
Supplementary file 3 (doi 10.7554/eLife.07454.014): fourfold, repeated 10
times, mean R 0.74 on the training folds and 0.67 on the held-out folds, with a
standard deviation of 0.02 over the repeats. This project had not cited it. The
4-fold figure below was always the R of the four test folds' predictions pooled
into one vector; the supplement's layout suggests the authors averaged the R of
each fold instead, so that figure is now printed beside it. The splits the
authors drew are not published, so neither can match theirs exactly.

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

# Vangone and Bonvin 2015, Supplementary file 3, rows "Average" and "Standard
# deviation", column R prediction. Read from the file itself on 2026-12-26.
PUBLISHED_CV_R = 0.67
PUBLISHED_CV_SD = 0.02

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


def mae(a: list[float], b: list[float]) -> float:
    return sum(abs(x - y) for x, y in zip(a, b)) / len(a)


def scored_on(keep: list[int], predicted: list[float], measured: list[float]):
    """R, MAE and RMSE computed on a subset of the complexes.

    The fit is not changed by this; only the complexes the metric is computed on.
    Section 3.4 needs the figures on the 69 training complexes that are not
    antibody-antigen, because the primary hold-out group contains no antibody and
    no TCR-pMHC complex either.
    """
    p = [predicted[i] for i in keep]
    m = [measured[i] for i in keep]
    return pearson(p, m), mae(p, m), rmse(p, m)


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
    within_fold_scores = []
    cv_predictions = []
    for _ in range(CV_REPEATS):
        order = list(range(n))
        rng.shuffle(order)
        out_of_fold = [0.0] * n
        each_fold = []
        for k in range(CV_FOLDS):
            test = set(order[k::CV_FOLDS])
            train_idx = [j for j in range(n) if j not in test]
            w, b = fit([design[j] for j in train_idx], [measured[j] for j in train_idx])
            for j in test:
                out_of_fold[j] = apply(w, b, design[j])
            # The R of this one test fold, on its own 20 or 21 complexes.
            in_fold = sorted(test)
            each_fold.append(pearson([out_of_fold[j] for j in in_fold],
                                     [measured[j] for j in in_fold]))
        fold_scores.append(pearson(out_of_fold, measured))
        within_fold_scores.append(sum(each_fold) / len(each_fold))
        cv_predictions.append(list(out_of_fold))
    r_cv = sum(fold_scores) / len(fold_scores)
    r_within = sum(within_fold_scores) / len(within_fold_scores)
    print(f"  {CV_FOLDS}-fold, repeated {CV_REPEATS}x          R = {r_cv:.3f}   "
          f"(repeats span {min(fold_scores):.3f} to {max(fold_scores):.3f})")
    print(f"  the same folds, R of each fold averaged  R = {r_within:.3f}   "
          f"(repeats span {min(within_fold_scores):.3f} to {max(within_fold_scores):.3f})")
    print(f"  published by the authors, Supplementary file 3: R = {PUBLISHED_CV_R:.2f}, "
          f"SD {PUBLISHED_CV_SD:.2f} over their 10 repeats")
    print(f"\n  optimism, in-sample minus honest: "
          f"{r_published - r_loo:.3f} (LOO) to {r_published - r_cv:.3f} (4-fold)")
    print("  Note the published fit also selected its features on these same 81")
    print("  complexes by AIC stepwise regression, which this refit does not redo,")
    print("  so the optimism above is a lower bound.")

    # ---- the Part A comparator of section 3.4 ----------------------------------
    # DECISION 15 compares the hold-out against the leave-one-out figure measured
    # on the 69 training complexes outside functional classes A and AB, and
    # requires any verdict of degradation to hold against the 4-fold figure too.
    #
    # DECISION 15 called those 69 "non-antibody", which is not accurate: their
    # RCSB titles show that 1MLC and 2VIS, both filed as NC, are antibody-antigen
    # complexes. The preregistered comparator stays the 69. The 67 without those
    # two are printed as a disclosed check, because they would change Part A's
    # verdict, and a reader is entitled to see that.
    antibody_classes = {"A", "AB"}
    antibody_filed_as_nc = {"1MLC", "2VIS"}
    codes = [r["PDB"].replace(".pdb", "") for r in rows]
    outside_a_ab = [i for i in range(n) if klass[i] not in antibody_classes]
    subsets = {
        "all 81": list(range(n)),
        "69 outside classes A and AB (preregistered)": outside_a_ab,
        "67, also without 1MLC and 2VIS (disclosed check)":
            [i for i in outside_a_ab if codes[i] not in antibody_filed_as_nc],
    }

    print("\n--- Part A comparator (section 3.4) ---")
    print("                                      R      MAE     RMSE")
    for label, keep in subsets.items():
        print(f"  on {label} ({len(keep)} complexes):")
        for name, predicted in (("published, in-sample", published),
                                ("leave-one-out", loo)):
            r, a, s = scored_on(keep, predicted, measured)
            print(f"    {name:34s} {r:.3f}  {a:.3f}   {s:.3f}")
        # The 4-fold figure is the mean over repeats of the metric of each repeat,
        # not the metric of the pooled predictions, which is how r_cv above is
        # formed as well.
        per_repeat = [scored_on(keep, p, measured) for p in cv_predictions]
        r = sum(x[0] for x in per_repeat) / len(per_repeat)
        a = sum(x[1] for x in per_repeat) / len(per_repeat)
        s = sum(x[2] for x in per_repeat) / len(per_repeat)
        span = (min(x[0] for x in per_repeat), max(x[0] for x in per_repeat))
        print(f"    {f'{CV_FOLDS}-fold, repeated {CV_REPEATS}x':34s} {r:.3f}  {a:.3f}"
              f"   {s:.3f}   (R over repeats {span[0]:.3f} to {span[1]:.3f})")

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

    # ---- what the NC class is (DECISION 8a) -----------------------------------
    # Kastritis et al. 2011, Protein Science 20:482-491, Table II "Cognate vs.
    # Noncognate Complexes", lists nine pairs of closely related complexes and
    # labels the more affine member of each pair cognate. The NC class is the
    # less affine member. The pairs below are copied from that table (PMC3064828,
    # checked against the typeset article, page 485). 1AY7, the ninth noncognate
    # complex, is not among the 81.
    kastritis_pairs = [  # (cognate, noncognate)
        ("1EMV", "2WPT"), ("2PTC", "1CBW"), ("2PTC", "2TGP"), ("2PCC", "2PCB"),
        ("2VIR", "2VIS"), ("1P2C", "1MLC"), ("1EFN", "1AVZ"), ("3BZD", "2AQ3"),
    ]
    index = {code: i for i, code in enumerate(codes)}
    print("\n--- what the NC class is: the weaker member of a pair (DECISION 8a) ---")
    print("  Kastritis 2011 Table II; |dG| in kcal/mol, measured / predicted")
    print(f"  {'cognate':8s} {'measured':>9s} {'predicted':>9s}   "
          f"{'noncognate':10s} {'measured':>9s} {'predicted':>9s}")
    both_in = 0
    for cognate, noncognate in kastritis_pairs:
        j = index[noncognate]
        right = f"{noncognate:10s} {measured[j]:9.1f} {published[j]:9.1f}"
        if cognate in index:
            i = index[cognate]
            both_in += 1
            left = f"{cognate:8s} {measured[i]:9.1f} {published[i]:9.1f}"
        else:
            left = f"{cognate:8s} {'not in the 81':>19s}"
        print(f"  {left}   {right}")
    print(f"  Both members are in the training set for {both_in} of the "
          f"{len(kastritis_pairs)} pairs.")
    print("  The class is chosen by measured affinity, and the members of a pair form")
    print("  complexes of similar geometry, so a contact model gives them similar")
    print("  predictions: the weaker member is expected to be overpredicted, and the")
    print("  stronger one underpredicted, whatever else is true. The in-sample finding")
    print("  above is largely that, and DECISION 8a withdraws the hold-out test of it.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
