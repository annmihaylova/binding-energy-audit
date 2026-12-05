"""How strong a relationship Part C can detect, for DECISION 6 and section 5.7.

Part C's primary endpoint is a Spearman correlation: between the error the error
model predicts and the error PRODIGY actually makes. The power of a Spearman
correlation depends only on the sample size, so it can be computed before any
model is fitted and before any error is looked at.

The method is the usual one. Fisher's transformation z = arctanh(rho) is
approximately normal with variance 1 / (n - 3) for a Pearson correlation. A
Spearman correlation is slightly less efficient: Fieller, Hartley and Pearson
(1957) put the variance of its z at about 1.06 / (n - 3). The 1.06 multiplies
the variance, not the standard error, so SE = sqrt(1.06 / (n - 3)), which is
1.03 / sqrt(n - 3). Until 2026-12-05 this script multiplied the standard error
by 1.06, which made every figure about 3% too conservative.

Two sample sizes are reported for every group, because DECISION 14 resamples
whole clusters of near-identical complexes rather than single complexes:

  - the number of complexes, which is optimistic, since near-copies carry
    almost the same information;
  - the number of clusters, which is conservative, since a cluster of one
    complex is a whole complex.

The truth is between them, and both are printed so that neither can be quoted
alone.

The subset is the one DECISION 3 fixes for Part C: X-ray structures at 2.5 A or
better. The 3.0 A sensitivity subset is printed too.

From the hold-out this reads only code, resolution and structure method, and the
complex type and cluster from the analysis set. No affinity, no prediction and
no feature value is read, so this can be run before Part C exists.

The MAE table for the strata (DECISION 9a) also reads PRODIGY's training set and
uses the per-group MAE and RMSE that Part A had already reported, written in
below as constants. It reads nothing from the hold-out that was not published.

Usage:
    .venv/Scripts/python scripts/part_c_power.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
HOLDOUT = ROOT / "results" / "holdout.csv"
ANALYSIS = ROOT / "results" / "holdout_analysis_set.csv"

# DECISION 3: Part C uses B-factors, so 2.5 A, with 3.0 A as the sensitivity check.
PART_C_RESOLUTION = 2.5
SENSITIVITY_RESOLUTION = 3.0

# DECISION 6: one-sided, alpha 0.05, and the effect sizes worth tabulating.
ALPHA = 0.05
SIDES = 1
TARGET_POWER = 0.80
EFFECTS = (0.20, 0.25, 0.30, 0.40)

# The Spearman efficiency factor in Fisher's transformation: a factor on the
# variance of z (Fieller, Hartley and Pearson 1957).
SPEARMAN_FACTOR = 1.06


def standard_error(n: int) -> float:
    """Standard error of Fisher's z for a Spearman correlation on n points."""
    return float(np.sqrt(SPEARMAN_FACTOR / (n - 3)))


def power(rho: float, n: int) -> float:
    """Chance of rejecting rho = 0 when the true correlation is rho."""
    critical = stats.norm.ppf(1 - ALPHA / SIDES)
    return float(stats.norm.cdf(abs(np.arctanh(rho)) / standard_error(n) - critical))


def detectable(n: int, target: float = TARGET_POWER) -> float:
    """Smallest true rho found with probability `target`."""
    critical = stats.norm.ppf(1 - ALPHA / SIDES)
    return float(np.tanh(standard_error(n) * (critical + stats.norm.ppf(target))))


def difference_from_in_sample(n: int, in_sample_rho: float, in_sample_n: int) -> float:
    """Hold-out rho needed to differ from a known in-sample rho at 80% power.

    This is what option (b) of DECISION 6 would have required. Comparing two
    correlations carries the error of both, so the standard errors add in
    quadrature.
    """
    se = np.sqrt(standard_error(in_sample_n) ** 2 + standard_error(n) ** 2)
    critical = stats.norm.ppf(1 - ALPHA / SIDES)
    return float(np.tanh(np.arctanh(in_sample_rho)
                         + se * (critical + stats.norm.ppf(TARGET_POWER))))


def stratum_difference(n: int, target: float = TARGET_POWER) -> float:
    """Smallest difference in R between two strata of n each that can be seen.

    This is the figure section 7 and DECISION 9 quote. Two correlations are
    compared, so their standard errors add in quadrature, and the comparison is
    two-sided because a stratum can be worse or better than another with no
    direction stated in advance.
    """
    se = np.sqrt(2) * standard_error(n)
    critical = stats.norm.ppf(1 - 0.05 / 2)
    return float(np.tanh(se * (critical + stats.norm.ppf(target))))


def report_strata() -> None:
    """The table of section 7: what a stratum comparison can resolve."""
    print("\nDECISION 9 and section 7: difference in R between two strata of n each")
    print("  (two-sided, alpha 0.05, 80% power)")
    print(f"  {'n per stratum':>14s}   detectable difference in R")
    for n in (16, 24, 50, 126, 190):
        print(f"  {n:>14d}   {stratum_difference(n):.2f}")


# DECISION 9a compares strata in MAE rather than R. The power of a difference in
# MAE depends on how much the absolute error varies, which R's power does not.
# Two estimates of that spread are used, and both are printed:
#
#   - the training set: PRODIGY's published predictions on its 81 complexes,
#     which reads no hold-out value at all, but understates the spread, since
#     PRODIGY's error on the hold-out is larger;
#   - Part A: the SD of the absolute error follows from the MAE and RMSE that
#     Part A already reported, since RMSE^2 = MAE^2 + SD^2 (with SD taken over
#     n rather than n - 1). No hold-out quantity is read here that Part A had not
#     already published.
#
# Tertiles are assigned within each complex type (DECISION 9a), so every tertile
# holds about a third of each group. Its spread is that of a mixture of the
# three groups, which is larger than any one group's.
TRAIN = ROOT / "data" / "raw" / "PRODIGY_dataset.csv"
PART_A = {  # complex type: (complexes, MAE, RMSE), as scripts/part_a_holdout.py reports
    "primary": (48, 2.2578, 2.7856),
    "antibody": (277, 2.0268, 2.5776),
    "tcr_pmhc": (54, 4.6400, 5.0656),
}


def mixture_sd(groups: dict) -> float:
    """SD of the absolute error in a tertile holding a third of every group."""
    weights = np.array([n for n, _, _ in groups.values()], dtype=float)
    weights /= weights.sum()
    means = np.array([mae for _, mae, _ in groups.values()])
    sds = np.sqrt(np.array([rmse ** 2 - mae ** 2 for _, mae, rmse in groups.values()]))
    second_moment = float(np.sum(weights * (sds ** 2 + means ** 2)))
    return float(np.sqrt(second_moment - np.sum(weights * means) ** 2))


def mae_difference(n: int, sd: float, target: float = TARGET_POWER) -> float:
    """Smallest difference in MAE between two strata of n each, two-sided 0.05."""
    se = sd * np.sqrt(2 / n)
    return float(se * (stats.norm.ppf(1 - 0.05 / 2) + stats.norm.ppf(target)))


def report_strata_mae(total_complexes: int, total_clusters: int) -> None:
    """The MAE version of section 7's table, for DECISION 9a."""
    train = pd.read_csv(TRAIN).dropna(subset=["PDB"])
    training_sd = float(np.abs(train.DG_pred - train.DG).std(ddof=1))
    part_a_sd = mixture_sd(PART_A)
    per_tertile = (total_complexes // 3, total_clusters // 3)

    print("\nDECISION 9a: difference in MAE between the top and bottom tertile")
    print("  (two-sided, alpha 0.05, 80% power; tertiles of the analysis set,")
    print(f"  {per_tertile[0]} complexes or about {per_tertile[1]} clusters each)")
    print(f"  {'SD of |error| from':28s} {'SD':>5s}   {'complexes':>9s}   {'clusters':>8s}")
    for label, sd in (("training set (understates)", training_sd),
                      ("Part A, mixed tertile", part_a_sd)):
        print(f"  {label:28s} {sd:5.2f}   {mae_difference(per_tertile[0], sd):9.2f}"
              f"   {mae_difference(per_tertile[1], sd):8.2f}")


def load() -> pd.DataFrame:
    """The analysis set with the three metadata columns Part C's subset needs."""
    holdout = pd.read_csv(HOLDOUT,
                          usecols=["code", "resolution", "structure_method"])
    analysis = pd.read_csv(ANALYSIS)
    return analysis.merge(holdout, on="code", how="left")


def subset(table: pd.DataFrame, resolution: float) -> pd.DataFrame:
    """X-ray structures at or below a resolution threshold.

    DECISION 3 excludes NMR and cryo-EM, where a B-factor is either absent or
    not the same physical quantity.
    """
    is_xray = table.structure_method.fillna("").str.upper().str.contains("X-RAY")
    return table[is_xray & (table.resolution <= resolution)]


def group_sizes(part: pd.DataFrame) -> list[tuple[str, int]]:
    """(label, n) for every group whose power is worth reporting."""
    rows = [("pooled, complexes", len(part)),
            ("pooled, clusters", int(part.cluster.nunique()))]
    for kind in ("primary", "antibody", "tcr_pmhc"):
        one = part[part.complex_type == kind]
        rows.append((f"{kind}, complexes", len(one)))
        rows.append((f"{kind}, clusters", int(one.cluster.nunique())))
    return rows


def report(part: pd.DataFrame, title: str) -> None:
    print(f"\n{title}")
    print(f"  {len(part)} complexes in {part.cluster.nunique()} clusters")
    for kind in ("antibody", "primary", "tcr_pmhc"):
        one = part[part.complex_type == kind]
        print(f"    {kind:9s} {len(one):4d} complexes in {one.cluster.nunique():4d} clusters")

    header = "  ".join(f"rho={e:.2f}" for e in EFFECTS)
    print(f"\n  {'group':22s} {'n':>5s}  {header}   rho for {TARGET_POWER:.0%} power")
    for label, n in group_sizes(part):
        if n <= 4:
            print(f"  {label:22s} {n:5d}  too few to compute")
            continue
        cells = "  ".join(f"{power(e, n):8.2f}" for e in EFFECTS)
        print(f"  {label:22s} {n:5d}  {cells}   {detectable(n):.2f}")


def main() -> int:
    table = load()
    print(f"analysis set: {len(table)} complexes")
    print(f"one-sided test, alpha {ALPHA}, Spearman efficiency factor {SPEARMAN_FACTOR}")

    part_c = subset(table, PART_C_RESOLUTION)
    report(part_c, f"Part C subset (DECISION 3): X-ray, resolution <= {PART_C_RESOLUTION} A")

    sensitivity = subset(table, SENSITIVITY_RESOLUTION)
    report(sensitivity,
           f"sensitivity subset: X-ray, resolution <= {SENSITIVITY_RESOLUTION} A")

    # What option (b) of DECISION 6 would have needed, which is why it was not chosen.
    # The in-sample figure is Spearman(i_rmsd, absolute error) = 0.034 on the
    # 79-complex subset of the training set that carries i_rmsd.
    print("\noption (b) of DECISION 6, not chosen: hold-out rho needed to differ")
    print("from the in-sample 0.034 (79 complexes) at 80% power")
    for label, n in group_sizes(part_c):
        if n <= 4:
            continue
        print(f"  {label:22s} {n:5d}  rho {difference_from_in_sample(n, 0.034, 79):.2f}")

    # DECISION 6a ranks the complexes within each of the three complex types, which
    # costs roughly one degree of freedom per group. The pooled rows of the table
    # recomputed at n - 3, to show how little that moves.
    print("\nDECISION 6a, within-type ranks: pooled rows at n - 3")
    pooled = (("pooled, complexes", len(part_c)),
              ("pooled, clusters", int(part_c.cluster.nunique())))
    for label, n in pooled:
        powers = "  ".join(f"{power(rho, n - 3):.2f}" for rho in (0.20, 0.25, 0.30, 0.40))
        print(f"  {label:18s} n-3 = {n - 3:4d}   power at rho 0.20/0.25/0.30/0.40:"
              f" {powers}   80% power at rho {detectable(n - 3):.2f}")

    report_strata()
    report_strata_mae(len(table), int(table.cluster.nunique()))

    print("\nNo hold-out affinity, prediction or feature value was read; the MAE")
    print("table uses only the group MAE and RMSE that Part A had already reported.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
