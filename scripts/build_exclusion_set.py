"""Derive the hold-out exclusion set from the Kastritis 2011 benchmark table.

PREREGISTRATION.md section 3.1 excludes every complex of that benchmark from the
hold-out, not only the 81 PRODIGY was fit on, because all 144 passed through the
model development process.

This writes data/kastritis2011_exclusion_set.txt, which is the list the hold-out
is filtered against, and checks it against the training set we hold.

Usage:
    .venv/Scripts/python scripts/build_exclusion_set.py
"""

from __future__ import annotations

import csv
import math
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BENCHMARK = ROOT / "data" / "raw" / "kastritis2011_benchmark.tsv"
TRAIN = ROOT / "data" / "raw" / "PRODIGY_dataset.csv"
OUT = ROOT / "data" / "kastritis2011_exclusion_set.txt"

EXPECTED_ROWS = 144
# The four methods the PRODIGY authors kept when they cut 122 down to 81.
RELIABLE = {"spr", "itc", "spectroscopy", "stoppedflow"}

GAS_CONSTANT = 1.987204e-3      # kcal / (mol K), as in build_holdout.py
ROUNDING = 0.05                 # the table prints dG to one decimal


def normalise_method(raw: str) -> str:
    """The table hyphenates across line breaks: 'spectro-scopy', 'Stopped-flow'."""
    return raw.strip().lower().replace("-", "").replace(" ", "")


def main() -> int:
    if not BENCHMARK.exists():
        sys.exit(f"{BENCHMARK} is missing. See scripts/download_data.py: this one "
                 f"has to be retrieved by hand.")

    with BENCHMARK.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    codes = [r["pdb"].strip().upper() for r in rows]
    unique = sorted(set(codes))

    print(f"benchmark rows: {len(rows)}")
    print(f"unique PDB codes: {len(unique)}")
    repeated = [c for c in unique if codes.count(c) > 1]
    if repeated:
        print(f"codes appearing more than once: {repeated}")
        print("  (the same structure entered the benchmark with two different chain")
        print("   pairings; it is one code for exclusion purposes)")

    if len(rows) != EXPECTED_ROWS:
        print(f"\nWARNING: expected {EXPECTED_ROWS} rows, found {len(rows)}. "
              f"The table is incomplete; do not build a hold-out from it.")
        return 1

    # The decisive check. Every complex PRODIGY was fit on must be in the
    # benchmark it was drawn from; if any is missing, the table lost rows.
    with TRAIN.open(newline="", encoding="utf-8") as fh:
        train = {r["PDB"].replace(".pdb", "").upper()
                 for r in csv.DictReader(fh) if r.get("PDB")}
    missing = sorted(train - set(unique))
    print(f"\ntraining complexes found in the benchmark: "
          f"{len(train & set(unique))}/{len(train)}")
    if missing:
        print(f"MISSING: {missing}")
        print("The extraction dropped rows. Do not use this file.")
        return 1

    # Independent corroboration: the paper names three entries removed for a
    # non-unique dG. They should be exactly the rows with a bounded Kd.
    ambiguous = sorted(r["pdb"] for r in rows
                       if "<" in r["kd_M"] or ">" in r["dg_kcal_mol"])
    print(f"entries with a bounded (non-unique) Kd: {ambiguous}")
    print("  the paper names 1IQD, 1NSN and 1UUG as removed for this reason")

    methods = Counter(normalise_method(r["method"]) for r in rows)
    reliable = sum(v for k, v in methods.items() if k in RELIABLE)
    print(f"\nmethods across all {len(rows)} entries:")
    for name, count in methods.most_common():
        mark = " *" if name in RELIABLE else ""
        print(f"  {name:<32} {count}{mark}")
    print(f"\n  on PRODIGY's reliable list: {reliable}")
    print(f"  other methods:              {len(rows) - reliable}")
    print("  The published chain 144 -> 122 -> 81 needs 13 reliable and 9 other")
    print("  entries to drop between 144 and 122 (bounded Kd and interface gaps")
    print("  together), which leaves 81 and 41.")
    print("  Per-method names differ slightly between the benchmark table and the")
    print("  eLife paper's prose, so only the totals are treated as checked.")

    # Which temperature the benchmark's dG uses. This fixes the convention the
    # hold-out follows (PREREGISTRATION.md section 3.2): the rule under which
    # the table's own Kd and dG agree to the rounding of its dG column.
    point = []
    for r in rows:
        try:
            kd, dg = float(r["kd_M"]), float(r["dg_kcal_mol"])
        except ValueError:
            continue                                  # the three bounded entries
        # The table writes "ambient" or nothing where the paper gave no number;
        # both are read as not reported, and so as 25 C.
        try:
            temp_c = float(r["temp_C"])
        except ValueError:
            temp_c = 25.0
        point.append((r["pdb"], kd, dg, temp_c))
    def agrees(kelvin_of) -> list[str]:
        """Codes whose |RT ln Kd| matches the table's dG within its rounding."""
        return [code for code, kd, dg, t in point
                if abs(-GAS_CONSTANT * kelvin_of(t) * math.log(kd) - dg) <= ROUNDING]
    own = agrees(lambda t: t + 273.15)
    uniform = agrees(lambda t: 298.15)
    print(f"\npoint-Kd entries whose Kd and dG agree to rounding ({ROUNDING} kcal/mol):")
    print(f"  dG at each measurement's temperature, 25 C if none: {len(own)} of {len(point)}")
    print(f"  dG at 25 C for every entry:                        {len(uniform)} of {len(point)}")
    print(f"  disagreeing under the first rule: "
          f"{', '.join(sorted(set(c for c, *_ in point) - set(own)))}")

    OUT.write_text("\n".join(unique) + "\n", encoding="utf-8")
    print(f"\nwrote {OUT.relative_to(ROOT)} with {len(unique)} codes")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
