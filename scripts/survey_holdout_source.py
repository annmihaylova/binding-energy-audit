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
EXCLUSION = ROOT / "data" / "kastritis2011_exclusion_set.txt"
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

    if not EXCLUSION.exists():
        sys.exit(f"{EXCLUSION} is missing. Run scripts/build_exclusion_set.py first.")

    df = pd.read_excel(POOL, sheet_name="Sheet1")
    train = load_training_codes()
    # The hold-out excludes the whole 144-entry benchmark, not only the 81 the
    # model was fit on; see PREREGISTRATION.md section 3.1.
    exclusion = {line.strip().upper()
                 for line in EXCLUSION.read_text(encoding="utf-8").splitlines()
                 if line.strip()}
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
    in_exclusion = codes.isin(exclusion).fillna(False)
    reliable = df[METHOD].astype("string").str.upper().isin(RELIABLE).fillna(False)

    print("--- unique complexes surviving each filter, cumulatively ---")
    mask = pd.Series(True, index=df.index)
    previous = codes[mask].nunique()
    print(f"  {'start':<34} {previous:>5}")
    for label, condition in [
        ("wild type only", wild),
        ("affinity method recorded", method_known),
        ("not in the Kastritis benchmark", ~in_exclusion),
        ("method on PRODIGY's reliable list", reliable),
    ]:
        mask &= condition
        n = codes[mask].nunique()
        print(f"  {label:<34} {n:>5}   -{previous - n}")
        previous = n
    print("\n  Neither the resolution threshold nor the structural filters are applied")
    print("  here: at least 30 residues per side and the modified-residue check need")
    print("  the structures. This count is an upper bound.")

    # Confounding between method and source. This is what forced the secondary
    # comparison in DECISION 1 to be cut within SKEMPI rather than across the pool.
    candidates = wild & method_known & ~in_exclusion
    sub = df[candidates].copy()
    sub["code"] = codes[candidates]
    table = sub.pivot_table(index=METHOD, columns=SRC, values="code",
                            aggfunc="nunique", fill_value=0)
    print("\n--- measurement method against source dataset, unique complexes ---")
    print(table.to_string())
    print("\n  Rows do not sum to a pool-wide total: a complex present in two")
    print("  source datasets is counted once in each column.")

    # SKEMPI's own method groups at the hold-out's resolution threshold. This is
    # metadata only, before the structural filters, which can only lower it.
    skempi = candidates & (df[SRC] == "SKEMPI v2.0")
    resolution_all = pd.to_numeric(df[RES], errors="coerce")
    at_limit = skempi & (resolution_all <= 3.0)
    by_method = (df[at_limit].assign(code=codes[at_limit])
                 .groupby(METHOD)["code"].nunique().sort_values(ascending=False))
    print("\n--- SKEMPI method groups at <= 3.0 A (DECISION 3), unique complexes ---")
    print("  " + ", ".join(f"{m} {n}" for m, n in by_method.items()))
    print("  Before the structural filters, which can only lower these counts.")

    print("\n--- metadata completeness over the candidate rows ---")
    # PPB-Affinity writes "298(assumed)" where SKEMPI had no temperature from the
    # paper, so a non-empty cell is not the same as a reported temperature.
    temp_text = df.loc[candidates, TEMP].astype("string").str.strip()
    assumed = temp_text.str.contains("assumed", na=False)
    print(f"  temperature  {(temp_text.notna() & ~assumed).sum()} reported, "
          f"{assumed.sum()} '298(assumed)', {temp_text.isna().sum()} empty, "
          f"of {candidates.sum()} rows")
    print(f"  resolution   {df.loc[candidates, RES].notna().sum()}/{candidates.sum()} rows")

    # Resolution: what DECISION 3's two thresholds cost, and why the hold-out
    # threshold is not stricter than the training set the model was fit on.
    resolution = pd.to_numeric(df[RES], errors="coerce")

    train_res = (df[in_train].assign(code=codes[in_train])
                 .groupby("code")[RES].first().astype(float))
    print("\n--- resolution of the training set the model was fit on ---")
    print(f"  known for {train_res.notna().sum()}/{len(train)}   "
          f"median {train_res.median():.2f} A   worst {train_res.max():.2f} A")
    for threshold in (2.0, 2.5, 2.8, 3.0):
        keep = train_res <= threshold
        print(f"  <= {threshold} A: {keep.sum():>3} of {len(train_res)} "
              f"({keep.mean():.0%})")
    print("  A hold-out filtered more strictly than this would be cleaner than the")
    print("  set the model was fit on, which is a mismatch in its own right.")

    reliable_candidates = candidates & reliable
    rel_sub = df[reliable_candidates].assign(code=codes[reliable_candidates],
                                             res=resolution[reliable_candidates])
    best = rel_sub.groupby("code")["res"].min()
    # Source is not complex type: SKEMPI carries antibody and TCR complexes of
    # its own. "From SAbDab" is therefore a lower bound on the antibody count;
    # the actual types come from scripts/classify_complex_type.py (DECISION 11a).
    from_sabdab = rel_sub.groupby("code")[SRC].apply(
        lambda s: s.astype("string").str.contains("SAbDab", na=False).any())

    print("\n--- what each resolution threshold leaves, reliable methods only ---")
    print(f"  {'threshold':<14} {'total':>6} {'from SAbDab':>12} {'not from SAbDab':>16}")
    for threshold in (2.0, 2.5, 2.8, 3.0, None):
        keep = best.notna() if threshold is None else best <= threshold
        label = "no threshold" if threshold is None else f"<= {threshold} A"
        print(f"  {label:<14} {keep.sum():>6} {(keep & from_sabdab).sum():>12} "
              f"{(keep & ~from_sabdab).sum():>16}")
    print("  DECISION 3 takes 3.0 A for the hold-out and 2.5 A for the Part C subset.")
    print("  The SAbDab share stays near 60% at every threshold, so resolution does")
    print("  not address the composition problem; DECISION 11 does.")

    # DECISION 1a: how much admitting BLI would actually add.
    bli = candidates & (df[METHOD].astype("string").str.upper() == "BLI")
    bsub = df[bli].assign(code=codes[bli], res=resolution[bli])
    bbest = bsub.groupby("code")["res"].min()
    bab = bsub.groupby("code")[SRC].apply(
        lambda s: s.astype("string").str.contains("SAbDab", na=False).any())
    at_threshold = bbest <= 3.0
    print(f"\n--- BLI, which DECISION 1a excludes from the primary set ---")
    print(f"  complexes with a known resolution: {bbest.notna().sum()}")
    print(f"  at <= 3.0 A: {at_threshold.sum()} total, "
          f"{(at_threshold & bab).sum()} from SAbDab, "
          f"{(at_threshold & ~bab).sum()} not from SAbDab")
    print(f"  not from SAbDab: {', '.join(sorted(bbest[at_threshold & ~bab].index))}")
    print("  DECISION 1a checks these by hand: none is an antibody or TCR complex,")
    print("  so excluding BLI costs the primary set that last figure.")

    # DECISION 12a: a PDB code can appear with several ligand/receptor pairings.
    # Whether those are separate complexes or copies of one decides the unit of
    # analysis, and with it the width of every bootstrap interval in the project.
    final = candidates & reliable & (resolution <= 3.0)
    fin = df[final].assign(code=codes[final])

    def chain_set(value: str) -> frozenset:
        return frozenset(c.strip() for c in str(value).split(",") if c.strip())

    fin["pairing"] = [
        (chain_set(lig), chain_set(rec))
        for lig, rec in zip(fin["Ligand Chains"], fin["Receptor Chains"])
    ]
    per_code = fin.groupby("code")["pairing"].nunique()
    repeated = per_code[per_code > 1]
    rows_involved = fin[fin["code"].isin(repeated.index)]

    print("\n--- codes carrying more than one chain pairing ---")
    print(f"  {len(repeated)} of {per_code.size} codes, over {len(rows_involved)} rows")

    def kd_ratio(series: pd.Series) -> float:
        values = pd.to_numeric(series, errors="coerce").dropna()
        return 1.0 if len(values) < 2 else values.max() / values.min()

    ratios = rows_involved.groupby("code")["KD(M)"].apply(kd_ratio)
    buckets = [
        ("identical KD", (ratios == 1).sum()),
        ("within 2x", ((ratios > 1) & (ratios <= 2)).sum()),
        ("2x to 10x", ((ratios > 2) & (ratios <= 10)).sum()),
        ("more than 10x", (ratios > 10).sum()),
    ]
    print("  spread of KD across a code's own rows:")
    for label, count in buckets:
        print(f"    {label:<16} {count:>4}")
    print("  Rows of one code are copies of one complex, not separate complexes:")
    print("  asymmetric-unit copies, differing database annotations, repeated")
    print("  measurements. DECISION 12a therefore takes one entry per PDB code,")
    print("  with a code excluded outright if its rows span more than 10x in KD.")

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
