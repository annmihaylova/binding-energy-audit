"""Section 3.7: does interface size account for the TCR-pMHC offset?

Section 3.6 found that PRODIGY predicts TCR-pMHC complexes to bind about 4.6
kcal/mol more strongly than they do, and that one constant per complex type
removes it. This script asks where that offset comes from. Everything below was
fixed in `DECISION 19` before it ran:

  - the quantity being explained uses no model output. PRODIGY's prediction is
    a linear function of its contact counts, so regressing its error on
    contacts would rediscover the model's own equation. Both axes carry
    measured quantities instead: interface contacts counted from the structure,
    and dG measured in the laboratory. `dg_pred` enters this script in one
    place only, as the denominator of the fraction below, which is Part A's
    measured offset; it never touches the line or the offset the line predicts;
  - the line: ordinary least squares of measured dG on total interface
    contacts, fitted on PRODIGY's 81 training complexes, using the contact
    counts this project computed for them rather than the published ones, since
    the hold-out's come from the same code. That line is the relationship the
    model was fitted on;
  - the quantity: the mean of dg_exp - dG_line over the TCR-pMHC complexes of
    the analysis set, in the sign convention of Part A, so positive means the
    complex binds more weakly than its interface size would suggest;
  - the endpoint: that offset, and the fraction it is of the offset Part A
    measured, each with a cluster bootstrap (`DECISION 14`, 10 000 resamples,
    seed 0). Every draw resamples the TCR-pMHC clusters and the 81 training
    complexes together, so the numerator and the denominator move together and
    the ratio's interval accounts for both. No threshold is set and no verdict
    is attached;
  - the range check: the share of TCR-pMHC complexes whose contact count lies
    inside the training set's range is reported first, and the endpoint is
    repeated on that subset, because a line says nothing reliable outside the
    range it was fitted on;
  - antibody-antigen and primary are reported beside it with no verdict. The
    primary group's offset should be near zero if the method is sound, since
    Part A found that group has almost no bias.

Status: exploratory (`DECISION 10`). Not a primary test.

Usage:
    .venv/Scripts/python scripts/part_a_mechanism.py

Writes results/part_a_mechanism.csv.
"""

from __future__ import annotations

import random
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from part_a_holdout import ANALYSIS, BOOTSTRAP_REPEATS, HOLDOUT, SEED  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
TRAINING = ROOT / "results" / "reproduction_training_set.csv"
OUT = ROOT / "results" / "part_a_mechanism.csv"

TYPES = ("tcr_pmhc", "antibody", "primary")
ENDPOINT_TYPE = "tcr_pmhc"

# The six contact classes as this project computes them.
TRAINING_CONTACTS = ["ICs_charged-charged_got", "ICs_charged-polar_got",
                     "ICs_charged-apolar_got", "ICs_polar-polar_got",
                     "ICS_polar-apolar_got", "ICs_apolar-apolar_got"]


def load_training() -> pd.DataFrame:
    """The 81 training complexes: total contacts and measured dG."""
    table = pd.read_csv(TRAINING)
    table["contacts"] = table[TRAINING_CONTACTS].sum(axis=1)
    out = table[["PDB", "contacts", "DG_exp"]].rename(columns={"DG_exp": "dg_exp"})
    assert len(out) == 81 and out.notna().all().all()
    return out.reset_index(drop=True)


def load_holdout() -> pd.DataFrame:
    """The analysis set: contacts, measured dG, and Part A's signed error."""
    holdout = pd.read_csv(HOLDOUT, usecols=["code", "dg_exp", "dg_pred", "ics_total"])
    table = pd.read_csv(ANALYSIS).merge(holdout, on="code", how="left")
    assert table[["dg_exp", "dg_pred", "ics_total"]].notna().all().all()
    # Part A: positive means predicted to bind more strongly than measured.
    table["measured_offset"] = table.dg_exp - table.dg_pred
    return table.rename(columns={"ics_total": "contacts"}).reset_index(drop=True)


def fit(contacts: np.ndarray, dg: np.ndarray) -> tuple[float, float]:
    """Ordinary least squares: dG = slope * contacts + intercept."""
    slope, intercept = np.polyfit(contacts, dg, 1)
    return float(slope), float(intercept)


def offset(part: pd.DataFrame, slope: float, intercept: float) -> float:
    """Mean of dg_exp - dG_line; positive is weaker than its size suggests."""
    line = slope * part.contacts.to_numpy() + intercept
    return float(np.mean(part.dg_exp.to_numpy() - line))


def paired_draws(clusters: np.ndarray, n_training: int):
    """Resamples of whole hold-out clusters and of the training complexes.

    One generator drives both sides, so a draw yields a numerator and a
    denominator from the same resample. That is what makes the ratio's interval
    honest (`DECISION 19`); fixing the line would make it narrower and wrong.
    """
    members = [np.flatnonzero(clusters == label) for label in sorted(set(clusters))]
    rng = random.Random(SEED)
    for _ in range(BOOTSTRAP_REPEATS):
        rows = np.concatenate([members[rng.randrange(len(members))]
                               for _ in range(len(members))])
        picked = [rng.randrange(n_training) for _ in range(n_training)]
        yield rows, picked


def interval(values: list[float]) -> tuple[float, float, int]:
    array = np.asarray(values, dtype=float)
    defined = array[np.isfinite(array)]
    low, high = np.percentile(defined, [2.5, 97.5])
    return float(low), float(high), int(len(array) - len(defined))


def measure(part: pd.DataFrame, training: pd.DataFrame, label: str,
            rows_out: list[dict], with_fraction: bool) -> None:
    """The offset for one group, with its bootstrap, and the fraction if asked."""
    part = part.reset_index(drop=True)
    slope, intercept = fit(training.contacts.to_numpy(), training.dg_exp.to_numpy())
    point = offset(part, slope, intercept)

    offsets: list[float] = []
    fractions: list[float] = []
    for rows, picked in paired_draws(part.cluster.to_numpy(), len(training)):
        drawn_training = training.iloc[picked]
        s, b = fit(drawn_training.contacts.to_numpy(), drawn_training.dg_exp.to_numpy())
        drawn = part.iloc[rows]
        value = offset(drawn, s, b)
        offsets.append(value)
        if with_fraction:
            measured = float(np.mean(drawn.measured_offset.to_numpy()))
            fractions.append(value / measured if measured else np.nan)

    low, high, undefined = interval(offsets)
    n, k = len(part), part.cluster.nunique()
    tag = "[ENDPOINT]" if with_fraction else "[reported beside it, no verdict]"
    print(f"=== {label}: {n} complexes in {k} clusters   {tag}")
    print(f"  offset predicted by interface size alone: {point:+.3f}"
          f"   95% [{low:+.3f}, {high:+.3f}] kcal/mol")
    rows_out.append({"group": label, "n": n, "clusters": k,
                     "quantity": "offset predicted by interface size",
                     "value": round(point, 4), "low": round(low, 4),
                     "high": round(high, 4), "undefined": undefined})

    if with_fraction:
        measured = float(np.mean(part.measured_offset.to_numpy()))
        share = point / measured
        f_low, f_high, f_undefined = interval(fractions)
        print(f"  offset PRODIGY actually makes (Part A): {measured:+.3f}")
        print(f"  fraction accounted for: {share:.0%}   95% [{f_low:.0%}, {f_high:.0%}]"
              "   (no threshold, no verdict)")
        rows_out.append({"group": label, "n": n, "clusters": k,
                         "quantity": "offset PRODIGY makes (Part A)",
                         "value": round(measured, 4)})
        rows_out.append({"group": label, "n": n, "clusters": k,
                         "quantity": "fraction of the measured offset",
                         "value": round(share, 4), "low": round(f_low, 4),
                         "high": round(f_high, 4), "undefined": f_undefined,
                         "note": "no threshold, no verdict (DECISION 19)"})
    print()


def main() -> int:
    training = load_training()
    table = load_holdout()
    slope, intercept = fit(training.contacts.to_numpy(), training.dg_exp.to_numpy())
    low, high = training.contacts.min(), training.contacts.max()

    print(f"line fitted on the {len(training)} training complexes:"
          f" dG = {slope:+.5f} * contacts {intercept:+.3f}")
    print(f"  their contacts run {low:.0f} to {high:.0f}, measured dG"
          f" {training.dg_exp.min():.1f} to {training.dg_exp.max():.1f}\n")

    rows: list[dict] = []
    for name in TYPES:
        part = table[table.complex_type == name]
        inside = part[(part.contacts >= low) & (part.contacts <= high)]
        print(f"{name}: contacts {part.contacts.min():.0f} to {part.contacts.max():.0f},"
              f" {len(inside)} of {len(part)} inside the training range")
        measure(part, training, name, rows, with_fraction=name == ENDPOINT_TYPE)
        if name == ENDPOINT_TYPE and len(inside) < len(part):
            measure(inside, training, f"{name}, inside the training range",
                    rows, with_fraction=True)

    pd.DataFrame(rows).to_csv(OUT, index=False)
    print("  Status: exploratory (DECISION 10). Not a primary test.")
    print(f"\ntable: {OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
