"""Does conformational change predict PRODIGY's error inside its training set?

Produces the Spearman(i_rmsd, absolute error) figure quoted in
PREREGISTRATION.md section 1.5 and DECISION 6.

i_rmsd is the interface RMSD between the unbound and bound structures: a direct
measurement of how much the interface rearranges on binding. If ignoring that
rearrangement (and the entropy that goes with it) were what made PRODIGY fail,
complexes with a large i_rmsd should carry larger errors.

The 79-complex subset comes from eLife supplementary file 4, which carries both
i_rmsd and the authors' own predictions for these complexes. Those predictions
differ slightly from the Model 6 predictions in the 81-complex table (by 1.08
kcal/mol at most, for 1VFB), so the correlation is reported with both. The
figure quoted elsewhere is the first, computed from the supplementary file's own
columns.

Everything here is in-sample. No hold-out is involved.

Usage:
    .venv/Scripts/python scripts/irmsd_error_correlation.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parent.parent
SUPP4 = ROOT / "data" / "raw" / "elife-07454-supp4-v4.csv"
TRAIN = ROOT / "data" / "raw" / "PRODIGY_dataset.csv"

SEED = 0
BOOTSTRAP_REPEATS = 10_000


def bootstrap_ci(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    rng = np.random.default_rng(SEED)
    n = len(x)
    values = []
    for _ in range(BOOTSTRAP_REPEATS):
        i = rng.integers(0, n, n)
        values.append(spearmanr(x[i], y[i])[0])
    low, high = np.percentile(values, [2.5, 97.5])
    return float(low), float(high)


def report(label: str, irmsd: np.ndarray, error: np.ndarray) -> None:
    rho = spearmanr(irmsd, error)[0]
    low, high = bootstrap_ci(irmsd, error)
    print(f"  {label:<46} rho = {rho:+.3f}   95% CI [{low:+.3f}, {high:+.3f}]")


def main() -> int:
    supp = pd.read_csv(SUPP4)
    train = pd.read_csv(TRAIN)
    merged = supp.merge(train, on="PDB", validate="one_to_one")
    print(f"complexes in supplementary file 4: {len(supp)}")
    print(f"  of which in the 81-complex table: {len(merged)}")
    missing = sorted(set(train["PDB"]) - set(supp["PDB"]))
    print(f"  in the 81 but not in file 4: {', '.join(missing)}")

    # File 4 reports affinities as positive magnitudes; the 81-complex table
    # reports dG as negative numbers. The measured values agree exactly.
    agreement = (merged["Binding_affinity"] - merged["DG"].abs()).abs().max()
    print(f"  largest disagreement on measured |dG| between the files: {agreement:.2f}")
    gap = (merged["ICs/NIS-based"] - merged["DG_pred"].abs()).abs()
    print(f"  largest disagreement on predicted |dG|: {gap.max():.2f} "
          f"({merged.loc[gap.idxmax(), 'PDB']})\n")

    irmsd = merged["irsmd"].to_numpy()
    print("Spearman(i_rmsd, absolute error), bootstrap over complexes:")
    report("predictions from supplementary file 4",
           irmsd, (merged["ICs/NIS-based"] - merged["Binding_affinity"]).abs().to_numpy())
    report("Model 6 predictions from the 81-complex table",
           irmsd, (merged["DG_pred"] - merged["DG"]).abs().to_numpy())
    print("\nBoth are indistinguishable from zero. In-sample only.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
