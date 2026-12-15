"""Part A: how PRODIGY does on the leakage-free hold-out.

This is the first script in the project that computes a metric on the hold-out.
Everything it needs was fixed in PREREGISTRATION.md before it was written:

  - which complexes (DECISION 1 to 1c, 3, 12a, 13, 14; the analysis set);
  - how they are grouped (DECISION 11a: antibody-antigen, TCR-pMHC, primary);
  - that every interval is a bootstrap resampled by whole clusters, never by
    single complexes (DECISION 14);
  - what the result is compared against, and in which metric (DECISION 15);
  - that PRODIGY-CRYSTAL is a sensitivity analysis and not a filter
    (DECISION 12).

The headline is the primary group: 48 complexes in 42 clusters, none of them a
near-copy of anything PRODIGY was fitted on. Antibody-antigen and TCR-pMHC are
reported separately and never pooled into one correlation, because DECISION 11
forbids that: their measured affinities span a much narrower range, which moves
a correlation on its own.

Both dg_exp and dg_pred are negative here, where the paper works with |dG|.
Pearson R, Spearman rho, MAE and RMSE are all unchanged by flipping the sign of
both, so the figures are directly comparable with the training-set ones.

DECISION 20 asks for the figures on the structures as RCSB deposits them to be
kept beside the primary ones. `--structures deposited` reads
results/holdout_as_deposited.csv instead of results/holdout.csv and writes
results/part_a_as_deposited.csv instead of results/part_a.csv. Nothing else
differs: the same complexes, the same clusters, the same seed.

Usage:
    .venv/Scripts/python scripts/part_a_holdout.py
    .venv/Scripts/python scripts/part_a_holdout.py --structures deposited
"""

from __future__ import annotations

import argparse
import csv
import random
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
ANALYSIS = ROOT / "results" / "holdout_analysis_set.csv"
# Other scripts import this name: the renumbered scoring, the one every result uses.
HOLDOUT = ROOT / "results" / "holdout.csv"

# The default is the renumbered scoring of DECISION 20; "deposited" is the
# scoring of the files as RCSB serves them. Each reads its own hold-out table
# and writes its own result table.
INPUTS = {
    "renumbered": (HOLDOUT,
                   ROOT / "results" / "part_a.csv"),
    "deposited": (ROOT / "results" / "holdout_as_deposited.csv",
                  ROOT / "results" / "part_a_as_deposited.csv"),
}

SEED = 0
BOOTSTRAP_REPEATS = 10_000

# DECISION 15 fixes the comparator. These numbers are not recomputed here: a
# preregistered value is fixed, and recomputing it would let it drift. They are
# printed by scripts/resample_training_fit.py and recorded in section 1.5, both
# measured on the 69 training complexes outside functional classes A and AB.
COMPARATOR = {
    "leave-one-out (DECISION 15 headline)": {"R": 0.642, "MAE": 1.631},
    "4-fold, repeated 10x (must also hold)": {"R": 0.622, "MAE": 1.668},
}

# DECISION 15 called the 69 "non-antibody". Two of them are not: 1MLC and 2VIS,
# filed as NC, are antibody-antigen complexes by their RCSB titles. Without them
# the comparator is the one below, and it changes the verdict. The author kept
# the preregistered 69; this is printed as a disclosed check and never as the
# verdict. resample_training_fit.py prints these numbers too.
DISCLOSED_CHECK = {
    "leave-one-out on the 67": {"R": 0.656, "MAE": 1.611},
    "4-fold, repeated 10x on the 67": {"R": 0.637, "MAE": 1.646},
}

# Section 3.5, training set, the 69 complexes outside classes A and AB.
# Needed to read verdict 2 of DECISION 15a, which turns on whether the
# hold-out's affinities vary as much as the training set's.
TRAINING_SPREAD_SD = 2.87

GROUPS = ("primary", "antibody", "tcr_pmhc")


# --------------------------------------------------------------------- metrics

def pearson(predicted: np.ndarray, measured: np.ndarray) -> float:
    return float(np.corrcoef(predicted, measured)[0, 1])


def spearman(predicted: np.ndarray, measured: np.ndarray) -> float:
    return float(stats.spearmanr(predicted, measured).statistic)


def mae(predicted: np.ndarray, measured: np.ndarray) -> float:
    return float(np.mean(np.abs(predicted - measured)))


def rmse(predicted: np.ndarray, measured: np.ndarray) -> float:
    return float(np.sqrt(np.mean((predicted - measured) ** 2)))


METRICS = {"R": pearson, "rho": spearman, "MAE": mae, "RMSE": rmse}


# ------------------------------------------------------------------- bootstrap

def cluster_bootstrap(frame: pd.DataFrame, metric, repeats: int, seed: int):
    """Percentile 95% interval for a metric, resampling whole clusters.

    DECISION 14 groups hold-out complexes that are near-copies of each other and
    requires every bootstrap to draw whole groups. Drawing single complexes
    would treat 16 variants of one complex as 16 independent observations and
    make every interval too narrow.

    A resample can happen to contain almost identical measured values, which
    leaves a correlation undefined. Those resamples are counted and dropped
    rather than being silently treated as zero.
    """
    by_cluster = [part.index.to_numpy()
                  for _, part in frame.groupby("cluster", sort=True)]
    predicted = frame.dg_pred.to_numpy()
    measured = frame.dg_exp.to_numpy()
    position = {label: i for i, label in enumerate(frame.index)}

    rng = random.Random(seed)
    values, undefined = [], 0
    for _ in range(repeats):
        drawn = [by_cluster[rng.randrange(len(by_cluster))]
                 for _ in range(len(by_cluster))]
        rows = np.concatenate(drawn)
        take = np.array([position[label] for label in rows])
        with np.errstate(invalid="ignore", divide="ignore"):
            value = metric(predicted[take], measured[take])
        if np.isfinite(value):
            values.append(value)
        else:
            undefined += 1
    low, high = np.percentile(values, [2.5, 97.5])
    return float(low), float(high), undefined


# ---------------------------------------------------------------------- report

def describe(frame: pd.DataFrame, label: str, rows: list[dict]) -> dict:
    """Print every metric for one group, with its interval, and collect the rows."""
    predicted = frame.dg_pred.to_numpy()
    measured = frame.dg_exp.to_numpy()
    clusters = frame.cluster.nunique()
    print(f"\n  {label}: {len(frame)} complexes in {clusters} clusters")
    print(f"    measured dG: mean {measured.mean():.2f}, SD {measured.std(ddof=1):.2f},"
          f" range {measured.min():.1f} to {measured.max():.1f}")

    computed = {}
    for name, metric in METRICS.items():
        value = metric(predicted, measured)
        low, high, undefined = cluster_bootstrap(frame, metric,
                                                 BOOTSTRAP_REPEATS, SEED)
        computed[name] = (value, low, high)
        note = f"   ({undefined} resamples undefined)" if undefined else ""
        print(f"    {name:5s} {value:7.3f}   95% CI [{low:.3f}, {high:.3f}]{note}")
        rows.append({"subset": label, "n": len(frame), "clusters": clusters,
                     "metric": name, "value": round(value, 4),
                     "ci_low": round(low, 4), "ci_high": round(high, 4),
                     "undefined_resamples": undefined})
    return computed


def verdict(computed: dict, comparators: dict, heading: str) -> str:
    """Compare against two comparators and apply DECISION 15a's three verdicts.

    DECISION 15 fixes the comparators and makes R primary with MAE beside it.
    DECISION 15a says how the pair is read:

      degradation       the whole R interval lies below both comparators AND the
                        whole MAE interval lies above both;
      effect of spread  R clears both and MAE does not;
      mixed             everything else, written up neither as degradation nor
                        as its absence.

    The interval used is the hold-out's own. The comparator is a fixed number
    and its own resampling spread is not folded in, which is the generous
    direction and is stated in DECISION 15.

    The same function reads the disclosed check, so that the two cannot be
    computed by different rules.
    """
    print(f"\n  {heading}")

    r_value, _, r_high = computed["R"]
    mae_value, mae_low, _ = computed["MAE"]

    r_clears_all, mae_clears_all = True, True
    for name, reference in comparators.items():
        r_clears = r_high < reference["R"]
        mae_clears = mae_low > reference["MAE"]
        r_clears_all = r_clears_all and r_clears
        mae_clears_all = mae_clears_all and mae_clears
        print(f"    {name}")
        print(f"      R   {reference['R']:.3f} -> {r_value:.3f}"
              f"   drop {reference['R'] - r_value:+.3f}"
              f"   {'interval excludes it' if r_clears else 'interval includes it'}")
        print(f"      MAE {reference['MAE']:.3f} -> {mae_value:.3f}"
              f"   rise {mae_value - reference['MAE']:+.3f}"
              f"   {'interval excludes it' if mae_clears else 'interval includes it'}")

    if r_clears_all and mae_clears_all:
        label = "degradation"
        text = ["DEGRADATION. Both intervals clear both comparators: the",
                "correlation falls and the error rises, and both are certain."]
    elif r_clears_all:
        label = "effect of spread"
        text = ["EFFECT OF SPREAD, not degradation. R clears both comparators",
                "while MAE does not, so the correlation fell because the target",
                "varies less, not because the predictions got worse."]
    else:
        label = "mixed"
        text = ["MIXED. The two metrics do not agree in certainty, so this is",
                "written up neither as degradation nor as its absence. No",
                "equivalence threshold exists in this design, so it cannot be",
                "concluded that PRODIGY holds up either."]
    print("    -> " + "\n       ".join(text))
    return label


def spread_alone(r_reference: float, sd_holdout: float, sd_reference: float) -> float:
    """The R expected if the only change were a narrower spread of the target.

    This is the standard correction for restriction of range (Thorndike's case
    2): if a correlation r holds over a population whose target has SD s, and
    the target is restricted to SD u * s, the correlation becomes

        r * u / sqrt(1 - r^2 + r^2 * u^2).

    It is printed so that the claim "the fall in R is (or is not) an effect of
    spread" can be checked by number rather than asserted. It is not part of
    any preregistered test: DECISION 10 labels everything added after the
    preregistration exploratory, and so is this.
    """
    u = sd_holdout / sd_reference
    return r_reference * u / np.sqrt(1 - r_reference ** 2 + r_reference ** 2 * u ** 2)


def main() -> int:
    parser = argparse.ArgumentParser(description="Part A: PRODIGY on the hold-out.")
    parser.add_argument("--structures", choices=sorted(INPUTS), default="renumbered",
                        help="which scoring of the hold-out to read (DECISION 20)")
    args = parser.parse_args()
    holdout_path, out_path = INPUTS[args.structures]

    holdout = pd.read_csv(holdout_path, usecols=["code", "dg_exp", "dg_pred",
                                            "interface_class", "p_bio"])
    analysis = pd.read_csv(ANALYSIS)
    table = analysis.merge(holdout, on="code", how="left")
    assert table.dg_pred.notna().all(), "a complex of the analysis set has no prediction"

    print(f"Part A: PRODIGY on the hold-out analysis set"
          f" ({args.structures} structures, {holdout_path.name})")
    print(f"{len(table)} complexes in {table.cluster.nunique()} clusters, "
          f"bootstrap {BOOTSTRAP_REPEATS} resamples of whole clusters, seed {SEED}")

    rows: list[dict] = []

    print("\n=== primary analysis, by complex type (DECISION 11a) ===")
    print("No pooled correlation is computed: DECISION 11 forbids it, because the")
    print("groups differ in how much their measured affinities vary.")
    computed = {}
    for group in GROUPS:
        part = table[table.complex_type == group].reset_index(drop=True)
        computed[group] = describe(part, group, rows)

    primary = table[table.complex_type == "primary"]
    n_primary, k_primary = len(primary), int(primary.cluster.nunique())

    print("\n=== the headline: the primary group ===")
    label = verdict(computed["primary"], COMPARATOR,
                    "VERDICT under DECISION 15a, against the preregistered comparator"
                    " (69 training complexes outside classes A and AB):")
    rows.append({"subset": "primary", "n": n_primary, "clusters": k_primary,
                 "metric": "verdict (DECISION 15a)", "value": label,
                 "ci_low": "", "ci_high": "", "undefined_resamples": ""})

    # Disclosed, not decided: the same rule against the comparator DECISION 15
    # meant to describe. Printed because it gives a different verdict.
    check = verdict(computed["primary"], DISCLOSED_CHECK,
                    "DISCLOSED CHECK, not the verdict: the same rule against the 67"
                    " left when 1MLC and 2VIS, antibody-antigen complexes filed"
                    " as NC, are taken out:")
    if check != label:
        print(f"    This differs from the verdict above ({label} -> {check}).")
        print("    The author kept the preregistered comparator; see DECISION 15.")
    rows.append({"subset": "primary", "n": n_primary, "clusters": k_primary,
                 "metric": "disclosed check, comparator on 67 (not the verdict)",
                 "value": check, "ci_low": "", "ci_high": "",
                 "undefined_resamples": ""})

    # Exploratory: how much of each group's fall in R a narrower target alone
    # would produce. This replaces an assertion made without the number.
    print("\n=== exploratory: R expected from a narrower spread alone ===")
    print(f"Reference: R {COMPARATOR['leave-one-out (DECISION 15 headline)']['R']:.3f}"
          f" with SD {TRAINING_SPREAD_SD:.2f} (69 training complexes outside A and AB).")
    reference_r = COMPARATOR["leave-one-out (DECISION 15 headline)"]["R"]
    for group in GROUPS:
        part = table[table.complex_type == group]
        sd = float(part.dg_exp.std(ddof=1))
        expected = spread_alone(reference_r, sd, TRAINING_SPREAD_SD)
        observed = computed[group]["R"][0]
        print(f"  {group:9s} SD {sd:.2f}   expected from spread alone {expected:.3f}"
              f"   observed {observed:.3f}")
        rows.append({"subset": group, "n": len(part),
                     "clusters": int(part.cluster.nunique()),
                     "metric": "R expected from spread alone (exploratory)",
                     "value": round(expected, 4), "ci_low": "", "ci_high": "",
                     "undefined_resamples": ""})

    # Exploratory: the direction of the error. MAE says how large the errors are
    # but not whether PRODIGY over- or underestimates. The sign follows
    # scripts/resample_training_fit.py: positive means PRODIGY predicts a
    # stronger complex than was measured. Here dG is negative, so "stronger" is
    # a more negative prediction, and the signed error is dg_exp - dg_pred,
    # which equals |dg_pred| - |dg_exp| when both are negative.
    print("\n=== exploratory: direction of the error ===")
    print("Positive signed error: predicted to bind more strongly than measured.")
    for group in GROUPS:
        part = table[table.complex_type == group].reset_index(drop=True)
        signed = part.dg_exp - part.dg_pred
        stronger = int((signed > 0).sum())
        value = float(signed.mean())
        low, high, _ = cluster_bootstrap(
            part, lambda predicted, measured: float(np.mean(measured - predicted)),
            BOOTSTRAP_REPEATS, SEED)
        print(f"  {group:9s} mean signed error {value:+.2f} kcal/mol"
              f"   95% CI [{low:+.2f}, {high:+.2f}]"
              f"   predicted stronger: {stronger} of {len(part)}")
        rows.append({"subset": group, "n": len(part),
                     "clusters": int(part.cluster.nunique()),
                     "metric": "mean signed error (exploratory)",
                     "value": round(value, 4), "ci_low": round(low, 4),
                     "ci_high": round(high, 4), "undefined_resamples": 0})
        rows.append({"subset": group, "n": len(part),
                     "clusters": int(part.cluster.nunique()),
                     "metric": "complexes predicted stronger (exploratory)",
                     "value": stronger, "ci_low": "", "ci_high": "",
                     "undefined_resamples": ""})

    # DECISION 12: PRODIGY-CRYSTAL is recorded, not applied as a filter, and the
    # primary analysis is repeated on the subset it calls biological. DECISION 10
    # labels this exploratory.
    print("\n=== pre-specified sensitivity analysis (DECISION 12) ===")
    print("The same figures on the interfaces PRODIGY-CRYSTAL calls biological.")
    print("Exploratory under DECISION 10; it never replaces the primary result.")
    biological = table[table.interface_class == "BIO"]
    for group in GROUPS:
        part = biological[biological.complex_type == group].reset_index(drop=True)
        if part.cluster.nunique() < 15:
            print(f"\n  {group}: {len(part)} complexes in {part.cluster.nunique()}"
                  f" clusters, below the floor of 15 clusters; not analysed")
            rows.append({"subset": f"{group}, BIO only", "n": len(part),
                         "clusters": int(part.cluster.nunique()), "metric": "",
                         "value": "", "ci_low": "", "ci_high": "",
                         "undefined_resamples": ""})
            continue
        describe(part, f"{group}, BIO only", rows)

    fields = ["subset", "n", "clusters", "metric", "value", "ci_low", "ci_high",
              "undefined_resamples"]
    with out_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    print(f"\ntable: {out_path.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
