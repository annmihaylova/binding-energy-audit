"""How strong a relationship Part C can detect, for DECISION 6 and section 5.7.

Part C's primary endpoint is a Spearman correlation: between the error the error
model predicts and the error PRODIGY actually makes. The power of a Spearman
correlation depends only on the sample size, so it can be computed before any
model is fitted and before any error is looked at.

The method is the usual one. Fisher's transformation z = arctanh(rho) is
approximately normal with standard error 1 / sqrt(n - 3) for a Pearson
correlation. A Spearman correlation is slightly less efficient, which is handled
by the standard factor 1.06, so SE = 1.06 / sqrt(n - 3).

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

# The Spearman efficiency factor in Fisher's transformation.
SPEARMAN_FACTOR = 1.06


def standard_error(n: int) -> float:
    """Standard error of Fisher's z for a Spearman correlation on n points."""
    return SPEARMAN_FACTOR / np.sqrt(n - 3)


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

    print("\nNo affinity, no prediction and no feature value was read.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
