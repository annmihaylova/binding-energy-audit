"""Survey PPB-Affinity as a candidate pool for the hold-out.

Produces the counts quoted in PREREGISTRATION.md DECISION 1: how many complexes
survive the filters this project needs, and how badly measurement method is
confounded with source dataset.

This does not build the hold-out and runs no model. It only counts what is
available, which is what DECISION 1 was settled on.

Usage:
    .venv/Scripts/python scripts/survey_holdout_source.py
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
POOL = ROOT / "data" / "raw" / "PPB-Affinity.xlsx"
TRAIN = ROOT / "data" / "raw" / "PRODIGY_dataset.csv"
RESULTS = ROOT / "results"

PDB, MUT, METHOD, SRC = "PDB", "Mutations", "Affinity Method", "Source Data Set"
TEMP, RES = "Temperature(K)", "Resolution(Å)"

# The four methods PRODIGY's authors kept. PPB-Affinity uses its own
# abbreviations: SP is read as the spectroscopy family, and stopped-flow has no
# code of its own here. BLI is deliberately absent -- see DECISION 1a.
RELIABLE = {"SPR", "ITC", "SP"}

# A PDB code is four characters, first one a digit.
CODE_PATTERN = r"([0-9][A-Za-z0-9]{3})"


def load_training_codes() -> set[str]:
    with TRAIN.open(newline="", encoding="utf-8") as fh:
        return {row["PDB"].replace(".pdb", "").upper()
                for row in csv.DictReader(fh) if row.get("PDB")}


def main() -> int:
    if not POOL.exists():
        sys.exit(f"{POOL} is missing. Run scripts/download_data.py first.")

    df = pd.read_excel(POOL, sheet_name="Sheet1")
    train = load_training_codes()
    codes = (df[PDB].astype("string")
             .str.extract(CODE_PATTERN, expand=False).str.upper())

    print(f"pool: {len(df)} rows, {codes.nunique()} unique PDB codes")
    print(f"training set held locally: {len(train)} complexes\n")

    # pandas 3 keeps missing values missing through astype("string"), so test
    # for absence with isna() rather than comparing against the text "nan".
    wild = df[MUT].isna()
    method_known = (df[METHOD].notna()
                    & (df[METHOD].astype("string").str.upper() != "UNKNOWN"))
    in_train = codes.isin(train).fillna(False)
    reliable = df[METHOD].astype("string").str.upper().isin(RELIABLE).fillna(False)

    print("--- unique complexes surviving each filter, cumulatively ---")
    mask = pd.Series(True, index=df.index)
    previous = codes[mask].nunique()
    print(f"  {'start':<34} {previous:>5}")
    for label, condition in [
        ("wild type only", wild),
        ("affinity method recorded", method_known),
        ("not among the PRODIGY 81", ~in_train),
        ("method on PRODIGY's reliable list", reliable),
    ]:
        mask &= condition
        n = codes[mask].nunique()
        print(f"  {label:<34} {n:>5}   -{previous - n}")
        previous = n
    print("\n  Structural filters are not applied here: dimers only, at least 30")
    print("  residues per chain, PRODIGY-CRYSTAL screening and the non-standard")
    print("  residue check all need the structures. This count is an upper bound.")

    # Confounding between method and source. This is what forced the secondary
    # comparison in DECISION 1 to be cut within SKEMPI rather than across the pool.
    candidates = wild & method_known & ~in_train
    sub = df[candidates].copy()
    sub["code"] = codes[candidates]
    table = sub.pivot_table(index=METHOD, columns=SRC, values="code",
                            aggfunc="nunique", fill_value=0)
    print("\n--- measurement method against source dataset, unique complexes ---")
    print(table.to_string())
    print("\n  Rows do not sum to a pool-wide total: a complex present in two")
    print("  source datasets is counted once in each column.")

    print("\n--- metadata completeness over the candidate rows ---")
    for label, column in [("temperature", TEMP), ("resolution", RES)]:
        present = df.loc[candidates, column].notna().sum()
        print(f"  {label:<12} {present}/{candidates.sum()} rows")

    print("\n--- contamination check ---")
    present = len(set(codes.dropna()) & train)
    from_bench = df[SRC].astype("string").str.contains("Benchmark", case=False, na=False)
    via_bench = len(set(codes[from_bench].dropna()) & train)
    print(f"  training complexes present in the pool: {present}/{len(train)}")
    print(f"  of those, reachable via Affinity Benchmark rows: {via_bench}")
    print("  Exclusion must be done by PDB code. Filtering on the source label")
    print(f"  would leave {present - via_bench} training complexes in the hold-out.")

    RESULTS.mkdir(exist_ok=True)
    out = RESULTS / "holdout_source_survey.csv"
    table.to_csv(out, encoding="utf-8")
    print(f"\nmethod-by-source table written to {out.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
