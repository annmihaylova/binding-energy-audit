"""Part C, section 5.8: does a measured entropic penalty go with PRODIGY's error?

Part C tested the entropy hypothesis through structural proxies only. This
script tests it once more with a measured quantity, on the complexes of the
analysis set whose affinity was measured by isothermal titration calorimetry
(ITC). Everything below was fixed in PREREGISTRATION.md before it was written:

  - the quantity (DECISION 17, point 1): -T*dS = dG_exp - dH, with dH read from
    the paper the affinity record cites (data/itc_enthalpy.csv);
  - the set (point 2): every ITC complex of the analysis set, no structural
    filter; the single TCR-pMHC complex is dropped and logged, because a type
    of one has no within-type rank;
  - the temperature rule (point 4): a complex whose dH was measured more than
    2 K away from the temperature behind its dG_exp is excluded and logged;
  - missing values (point 5): no dH in the paper, or one that cannot be used,
    excludes the complex; if fewer than 25 complexes survive, no correlation
    is reported at all;
  - the extraction rules (DECISION 17a): a dH printed only as a curve does
    not count; a doubtful dH (rule 3) is left out of the endpoint and added
    back in one sensitivity run, which decides nothing;
  - the endpoint (point 3): -T*dS, the absolute error |dG_pred - dG_exp| and
    dG_exp are ranked inside each complex type and the ranks divided by the
    size of the type, as in the Part C endpoint. The endpoint is the partial
    correlation of -T*dS with the error, holding dG_exp fixed, on those ranks.
    It is positive if the 5th percentile of its cluster bootstrap is above
    zero (one-sided, 0.05). Shown beside it, deciding nothing: the same
    correlation without the control, and the correlation of dG_exp with the
    error.

Why the control: -T*dS is built from dG_exp, and so is the error. A plain
correlation between them could come from dG_exp alone. The partial correlation
asks whether -T*dS still goes with the error among complexes of the same
dG_exp rank.

The status is exploratory (DECISION 10). Every bootstrap resamples whole
clusters of near-copies (DECISION 14), 10 000 times with seed 0, as in Part A
and the rest of Part C.

Usage:
    .venv/Scripts/python scripts/part_c_entropy.py

Writes results/part_c_entropy.csv (the figures) and
results/part_c_entropy_log.csv (every ITC complex and what happened to it).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from part_a_holdout import ANALYSIS, HOLDOUT  # noqa: E402
from part_c_error_model import cluster_draws, summary, within_type_ranks  # noqa: E402
from part_c_power import detectable  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
ENTHALPY = ROOT / "data" / "itc_enthalpy.csv"
OUT = ROOT / "results" / "part_c_entropy.csv"
LOG_OUT = ROOT / "results" / "part_c_entropy_log.csv"

# DECISION 17, points 4 and 5.
TOLERANCE_K = 2.0
FLOOR = 25

REASONS = {
    "graphical_only": "excluded: dH shown only as a curve (DECISION 17a rule 1)",
    "not_reported": "excluded: the cited paper reports no dH (DECISION 17 point 5)",
    "not_itc": "excluded: the cited paper measured by SPR, not ITC (DECISION 17 point 5)",
}


# ---------------------------------------------------------------- data

def load_itc() -> pd.DataFrame:
    """Every ITC complex of the analysis set, with PRODIGY's error and its dH record."""
    holdout = pd.read_csv(HOLDOUT, usecols=["code", "method", "temperature_k",
                                            "temperature_status", "dg_exp", "dg_pred"])
    table = pd.read_csv(ANALYSIS).merge(holdout, on="code", how="left")
    itc = table[table.method == "ITC"].copy()
    itc["error"] = (itc.dg_pred - itc.dg_exp).abs()

    enthalpy = pd.read_csv(ENTHALPY, usecols=["code", "outcome", "dh_kcal_mol",
                                              "t_dh_k", "flag"])
    # data/itc_enthalpy.csv must hold exactly the ITC complexes that can be
    # ranked: all of them except the TCR-pMHC complex.
    rankable = set(itc.code[itc.complex_type != "tcr_pmhc"])
    if set(enthalpy.code) != rankable:
        raise SystemExit("data/itc_enthalpy.csv does not match the ITC complexes of the"
                         f" analysis set: {sorted(set(enthalpy.code) ^ rankable)}")
    itc = itc.merge(enthalpy, on="code", how="left")
    itc["minus_tds"] = itc.dg_exp - itc.dh_kcal_mol
    return itc.sort_values("code").reset_index(drop=True)


def decide(row: pd.Series) -> str:
    """What happens to one ITC complex, in the order of DECISION 17 and 17a."""
    if row.complex_type == "tcr_pmhc":
        return "dropped: the only TCR-pMHC complex has no within-type rank (DECISION 17 point 2)"
    if row.outcome in REASONS:
        return REASONS[row.outcome]
    gap = abs(row.temperature_k - row.t_dh_k)
    if gap > TOLERANCE_K:
        return (f"excluded: dH at {row.t_dh_k:g} K, dG_exp at {row.temperature_k:g} K,"
                f" {gap:.2f} K apart (DECISION 17 point 4)")
    if row.outcome == "flagged":
        return f"sensitivity only: {row.flag} (DECISION 17a rule 3)"
    if row.outcome == "found":
        return "endpoint"
    raise ValueError(f"{row.code}: unknown outcome {row.outcome!r}")


# ---------------------------------------------------------------- correlations

def rank_correlation(x: np.ndarray, y: np.ndarray, types: np.ndarray) -> float:
    """Pearson correlation of within-type ranks, as in the Part C endpoint."""
    return float(np.corrcoef(within_type_ranks(x, types), within_type_ranks(y, types))[0, 1])


def partial_rank_correlation(x: np.ndarray, y: np.ndarray, z: np.ndarray,
                             types: np.ndarray) -> float:
    """Correlation of x with y holding z fixed, all three as within-type ranks.

    The textbook formula for one control variable:
        r_xy.z = (r_xy - r_xz * r_yz) / sqrt((1 - r_xz^2) * (1 - r_yz^2))
    It equals the correlation of what is left of x and of y after each has
    been fitted on z by a straight line.
    """
    rx, ry, rz = (within_type_ranks(v, types) for v in (x, y, z))
    r = np.corrcoef([rx, ry, rz])
    r_xy, r_xz, r_yz = r[0, 1], r[0, 2], r[1, 2]
    return float((r_xy - r_xz * r_yz) / np.sqrt((1 - r_xz ** 2) * (1 - r_yz ** 2)))


def figures(part: pd.DataFrame) -> dict[str, tuple[float, list[float]]]:
    """The endpoint and the two figures beside it, each with its bootstrap values."""
    tds = part.minus_tds.to_numpy()
    error = part.error.to_numpy()
    dg = part.dg_exp.to_numpy()
    types = part.complex_type.to_numpy()
    quantities = {
        "endpoint: partial correlation of -TdS with error, dG_exp held fixed":
            lambda rows: partial_rank_correlation(tds[rows], error[rows], dg[rows], types[rows]),
        "beside it: correlation of -TdS with error, no control":
            lambda rows: rank_correlation(tds[rows], error[rows], types[rows]),
        "beside it: correlation of dG_exp with error":
            lambda rows: rank_correlation(dg[rows], error[rows], types[rows]),
    }
    everyone = np.arange(len(part))
    draws = cluster_draws(part.cluster.to_numpy())
    with np.errstate(invalid="ignore", divide="ignore"):
        return {name: (f(everyone), [f(d) for d in draws]) for name, f in quantities.items()}


# ---------------------------------------------------------------- report

def report(part: pd.DataFrame, run_name: str, rows_out: list[dict]) -> None:
    n, k = len(part), part.cluster.nunique()
    counts = part.groupby("complex_type").agg(n=("code", "size"), k=("cluster", "nunique"))
    print(f"\n=== {run_name}: {n} complexes in {k} clusters ("
          + ", ".join(f"{t} {r['n']} in {r['k']}" for t, r in counts.iterrows()) + ") ===")

    base = {"run": run_name, "n": n, "clusters": k}
    if n < FLOOR:
        print(f"  fewer than {FLOOR} complexes: underpowered, no correlation is reported"
              " (DECISION 17 point 5)")
        rows_out.append({**base, "quantity": "check", "note": "underpowered: not reported"})
        return

    # The same call section 5.8's power figures came from.
    power_note = (f"80% power at rho {detectable(n - 3):.2f} ({n} complexes)"
                  f" to {detectable(k - 3):.2f} ({k} clusters)")
    for name, (point, values) in figures(part).items():
        result = summary(point, values)
        line = (f"  {name}\n    {result['value']:+.3f}   5th percentile {result['p05']:+.3f}"
                f"   95% interval [{result['low']:+.3f}, {result['high']:+.3f}]")
        note = ""
        if name.startswith("endpoint"):
            positive = result["p05"] > 0
            note = "positive" if positive else "not positive"
            line += (f"\n    -> {note.upper()}: the 5th percentile is"
                     f" {'above' if positive else 'not above'} zero. {power_note}.")
        if result["undefined"]:
            line += f"\n    ({result['undefined']} resamples undefined and left out)"
        print(line)
        rows_out.append({**base, "quantity": name,
                         **{key: round(v, 4) if isinstance(v, float) else v
                            for key, v in result.items()}, "note": note})
    rows_out.append({**base, "quantity": "power", "note": power_note})


def main() -> int:
    itc = load_itc()
    itc["decision"] = itc.apply(decide, axis=1)

    print(f"ITC complexes in the analysis set: {len(itc)} in {itc.cluster.nunique()} clusters")
    for decision, group in itc.groupby("decision", sort=False):
        print(f"  {len(group):2d}  {decision}: {', '.join(group.code)}")

    in_endpoint = itc.decision == "endpoint"
    in_sensitivity = in_endpoint | itc.decision.str.startswith("sensitivity only")
    rows: list[dict] = []
    report(itc[in_endpoint].reset_index(drop=True), "endpoint set", rows)
    report(itc[in_sensitivity].reset_index(drop=True),
           "sensitivity run: doubtful values added back (decides nothing)", rows)
    print("\n  Status: exploratory (DECISION 10).")

    pd.DataFrame(rows).to_csv(OUT, index=False)
    itc[["code", "complex_type", "cluster", "temperature_k", "temperature_status",
         "t_dh_k", "dh_kcal_mol", "dg_exp", "minus_tds", "dg_pred", "error", "decision"]
        ].round(4).to_csv(LOG_OUT, index=False)
    print(f"\ntables: {OUT.relative_to(ROOT)}, {LOG_OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
