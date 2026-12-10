"""Do the TCR-pMHC conclusions survive grouping peptide variants together?

`DECISION 14b`. `DECISION 14a` puts peptide variants in separate groups, because
a nine-residue peptide with one substitution matches at 8/9 = 89%, under the 90%
threshold. For measured affinity that is right: two complexes presenting
different antigens have different affinities, and seeing that was the point of
the repair. For PRODIGY's prediction it may be wrong, because the tool sees
almost the same interface whichever peptide sits in the groove, so the two
predictions are not independent even though the two measurements are. The
bootstrap exists to account for dependence, and here the dependence is in the
prediction.

So this script builds one alternative grouping and reports the TCR-pMHC figures
again under it, each beside the figure the primary grouping gives:

  - from Part A: MAE, R, rho and the mean signed error;
  - from section 3.6: the reduction in MAE the per-type constant buys;
  - from section 3.7: the offset interface size alone predicts, and the fraction
    of the measured offset it accounts for.

The alternative grouping merges two TCR-pMHC complexes when every chain of 12
residues or more on each side finds a partner on the other side at 90% identity
or better, so that only a chain shorter than 12 residues may differ. Single
linkage, both directions tested, exactly as `DECISION 14a`. Merging can only
reduce the number of groups, so the intervals can only widen: a conclusion that
survives is safe against this objection, and one that does not is not refuted
but is shown to rest on treating peptide variants as independent.

Every figure is computed by the same functions the primary analyses use, with
only the cluster column swapped, and each primary figure is checked against the
committed table before its counterpart is reported. Nothing here replaces a
primary result and no verdict is restated from it (`DECISION 10`).

Note that the grouping also enters section 3.6 through the cross-validation
split, which is drawn by cluster over the whole analysis set. That is intended:
the alternative grouping is applied wherever the primary one is used.

Usage:
    .venv/Scripts/python scripts/tcr_cluster_robustness.py

Reads results/holdout.csv, results/holdout_analysis_set.csv, the deposited
structures and the three committed tables; writes
results/tcr_cluster_robustness.csv.
"""

from __future__ import annotations

import csv
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_sequence_overlap import chain_sequences, identity        # noqa: E402
from part_a_holdout import (ANALYSIS, BOOTSTRAP_REPEATS, HOLDOUT,   # noqa: E402
                            SEED, mae, pearson, spearman)
from part_c_error_model import cluster_draws                        # noqa: E402
import part_a_mechanism as mechanism                                # noqa: E402
import part_a_offset as offset_module                               # noqa: E402

STRUCTURES = ROOT / "data" / "structures" / "holdout"   # deposited: sequences only
OUT = ROOT / "results" / "tcr_cluster_robustness.csv"
PART_A = ROOT / "results" / "part_a.csv"

GROUP = "tcr_pmhc"
LONG_CHAIN = 12          # a chain this long or longer is not a peptide
THRESHOLD = 0.9


# ------------------------------------------------------------------- grouping

def alternative_groups(codes: list[str], chains: dict[str, set[str]],
                       primary: dict[str, str]) -> dict[str, str]:
    """Primary group label -> merged label, by single linkage over the pairs.

    A pair is merged when every chain of LONG_CHAIN residues or more, on either
    complex, finds a chain on the other at THRESHOLD identity or better. The
    short chains are read but never required to match, which is the whole point.
    """
    long_sequences: dict[str, list[str]] = {}
    for code in codes:
        seqs = chain_sequences(STRUCTURES / f"{code}.pdb", chains[code])
        long_sequences[code] = [s for s in seqs.values() if len(s) >= LONG_CHAIN]

    def matched(a: str, b: str) -> bool:
        one, two = long_sequences[a], long_sequences[b]
        if not one or not two:
            return False
        for query in one:
            if max((identity(query, t) for t in two), default=0.0) < THRESHOLD:
                return False
        for query in two:
            if max((identity(query, t) for t in one), default=0.0) < THRESHOLD:
                return False
        return True

    parent = {label: label for label in set(primary.values())}

    def root(label: str) -> str:
        while parent[label] != label:
            label = parent[label]
        return label

    pairs = 0
    for a, b in combinations(sorted(codes), 2):
        if primary[a] == primary[b] or not matched(a, b):
            continue
        pairs += 1
        ra, rb = root(primary[a]), root(primary[b])
        if ra != rb:
            parent[ra] = rb
    print(f"pairs in different primary groups whose every chain of >= {LONG_CHAIN} "
          f"residues matches at {THRESHOLD:.0%}: {pairs}")
    return {label: root(label) for label in parent}


# -------------------------------------------------------------------- reporting

def signed_mean(predicted: np.ndarray, measured: np.ndarray) -> float:
    """Part A's convention: positive means predicted to bind more strongly."""
    return float(np.mean(measured - predicted))


def bootstrap(point: float, draws, quantity) -> tuple[float, float, int]:
    values = np.asarray([quantity(d) for d in draws], dtype=float)
    defined = values[np.isfinite(values)]
    low, high = np.percentile(defined, [2.5, 97.5])
    return float(low), float(high), int(len(values) - len(defined))


def committed(metric: str) -> float:
    """What results/part_a.csv records for the TCR-pMHC group."""
    table = pd.read_csv(PART_A)
    row = table[(table.subset == GROUP) & (table.metric == metric)]
    if len(row) != 1:
        sys.exit(f"results/part_a.csv has {len(row)} rows for {GROUP}/{metric}")
    return float(row.value.iloc[0])


def line(label: str, kind: str, primary_value, primary_ci,
         merged_value, merged_ci, rows_out: list[dict], fmt: str = "+.3f") -> None:
    pl, ph = primary_ci
    ml, mh = merged_ci
    print(f"  {label:<34}{primary_value:{fmt}} [{pl:{fmt}}, {ph:{fmt}}]"
          f"   ->  {merged_value:{fmt}} [{ml:{fmt}}, {mh:{fmt}}]")
    rows_out.append({"quantity": label, "source": kind,
                     "primary_value": round(primary_value, 4),
                     "primary_low": round(pl, 4), "primary_high": round(ph, 4),
                     "merged_value": round(merged_value, 4),
                     "merged_low": round(ml, 4), "merged_high": round(mh, 4),
                     "widened": round((mh - ml) / (ph - pl), 3) if ph != pl else ""})


def main() -> int:
    holdout = pd.read_csv(HOLDOUT, usecols=["code", "ligand", "receptor",
                                            "dg_exp", "dg_pred", "ics_total"])
    analysis = pd.read_csv(ANALYSIS).merge(holdout, on="code", how="left")
    part = analysis[analysis.complex_type == GROUP].reset_index(drop=True)
    codes = part.code.tolist()
    chains = {r.code: set(str(r.ligand).split(",")) | set(str(r.receptor).split(","))
              for _, r in part.iterrows()}
    primary = dict(zip(part.code, part.cluster))

    mapping = alternative_groups(codes, chains, primary)
    merged = part.cluster.map(mapping)
    print(f"{GROUP}: {len(part)} complexes, "
          f"{part.cluster.nunique()} primary groups -> {merged.nunique()} merged\n")
    if merged.nunique() == part.cluster.nunique():
        print("No group merged, so there is nothing to check.")
        return 0

    rows_out: list[dict] = []
    predicted = part.dg_pred.to_numpy()
    measured = part.dg_exp.to_numpy()
    rows = np.arange(len(part))
    draws_primary = list(cluster_draws(part.cluster.to_numpy()))
    draws_merged = list(cluster_draws(merged.to_numpy()))

    print("Part A, primary grouping -> merged grouping")
    for name, func in (("MAE", mae), ("R", pearson), ("rho", spearman)):
        point = func(predicted, measured)
        recorded = committed(name)
        if abs(round(point, 3) - round(recorded, 3)) > 1e-9:
            sys.exit(f"{name}: recomputed {point:.4f} disagrees with the committed "
                     f"{recorded:.4f}; the wiring here is wrong")
        pci = bootstrap(point, draws_primary, lambda d: func(predicted[d], measured[d]))
        mci = bootstrap(point, draws_merged, lambda d: func(predicted[d], measured[d]))
        line(name, "Part A", point, pci[:2], point, mci[:2], rows_out)

    point = signed_mean(predicted, measured)
    pci = bootstrap(point, draws_primary,
                    lambda d: signed_mean(predicted[d], measured[d]))
    mci = bootstrap(point, draws_merged,
                    lambda d: signed_mean(predicted[d], measured[d]))
    line("mean signed error", "Part A", point, pci[:2], point, mci[:2], rows_out)

    # ---------------------------------------- section 3.6, the per-type constant
    print("\nSection 3.6, the reduction in MAE from one constant per type")
    table = offset_module.load()
    reductions = {}
    for tag, cluster_column in (("primary", table.cluster),
                                ("merged", table.cluster.map(
                                    lambda c: mapping.get(c, c)))):
        swapped = table.assign(cluster=cluster_column)
        corrected = np.empty((len(offset_module.CV_SEEDS), len(swapped)))
        for i, seed in enumerate(offset_module.CV_SEEDS):
            corrected[i], _ = offset_module.corrected_once(swapped, seed)
        here = np.flatnonzero(swapped.complex_type.to_numpy() == GROUP)
        truth = swapped.dg_exp.to_numpy()
        guess = swapped.dg_pred.to_numpy()

        def reduction(rows_in: np.ndarray) -> float:
            before = mae(guess[rows_in], truth[rows_in])
            after = float(np.mean([mae(c[rows_in], truth[rows_in]) for c in corrected]))
            return before - after

        drawn = [here[d] for d in cluster_draws(swapped.cluster.to_numpy()[here])]
        reductions[tag] = (reduction(here),
                           bootstrap(0.0, drawn, reduction)[:2])
    line("MAE reduction", "section 3.6",
         reductions["primary"][0], reductions["primary"][1],
         reductions["merged"][0], reductions["merged"][1], rows_out)

    # ------------------------------------------- section 3.7, the mechanism line
    print("\nSection 3.7, the offset interface size alone predicts")
    training = mechanism.load_training()
    holdout_mech = mechanism.load_holdout()
    for tag in ("primary", "merged"):
        here = holdout_mech[holdout_mech.complex_type == GROUP].copy()
        if tag == "merged":
            here["cluster"] = here.cluster.map(lambda c: mapping.get(c, c))
        captured: list[dict] = []
        mechanism.measure(here, training, f"{GROUP} ({tag} grouping)",
                          captured, with_fraction=True)
        rows_out.extend({**r, "source": "section 3.7", "grouping": tag}
                        for r in captured)

    OUT.parent.mkdir(exist_ok=True)
    fields: list[str] = []
    for row in rows_out:
        for key in row:
            if key not in fields:
                fields.append(key)
    with OUT.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows_out)

    print("Merging can only reduce the number of groups, so an interval here can only\n"
          "widen. Nothing above replaces a primary figure and no verdict follows from\n"
          "it (DECISION 14b, exploratory under DECISION 10).")
    print(f"\ntable: {OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
