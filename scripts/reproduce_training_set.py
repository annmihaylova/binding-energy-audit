"""Part A, step 2: reproduce PRODIGY on its own training set.

Runs PRODIGY over the 81 complexes of the cleaned dataset and checks the result
against the values published by the authors, using the seven criteria fixed in
PREREGISTRATION.md section 3.3 before this script was ever run.

This is a pipeline check, not a result. If it fails, the bug is assumed to be
here, not in the published model.

Usage:
    .venv/Scripts/python scripts/reproduce_training_set.py
"""

from __future__ import annotations

import csv
import os
import re
import subprocess
import sys
import tarfile
from pathlib import Path

# Contacts are defined at a 5.5 A cut-off. The paper's Table 1 uses 4.0 A, but
# every result from Figure 2 onward -- Model 6 included -- uses 5.5 A, which is
# also prodigy-prot's default. Do not change this without changing the
# preregistration.
CONTACT_CUTOFF_ANGSTROM = 5.5

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw"
WORK = ROOT / "data" / "structures"
RESULTS = ROOT / "results"

TABLE = RAW / "PRODIGY_dataset.csv"
ARCHIVE = RAW / "PRODIGYdataset.tgz"

# Published column name -> the label prodigy prints on stdout.
CONTACT_COLUMNS = {
    "ICs_charged-charged": "charged-charged",
    "ICs_charged-polar": "charged-polar",
    "ICs_charged-apolar": "charged-apolar",
    "ICs_polar-polar": "polar-polar",
    "ICS_polar-apolar": "apolar-polar",   # "ICS" is a typo in the published file
    "ICs_apolar-apolar": "apolar-apolar",
}
# All three NIS values are checked, as criterion 3 says. PRODIGY prints the
# polar one only with -s (--showall). The three sum to 100, but checking two is
# not enough: each can sit within 1 point while the third is off by nearly 2.
NIS_COLUMNS = {"NIS_polar": "Polar", "NIS_apolar": "apolar", "NIS_charged": "charged"}

# Thresholds, from PREREGISTRATION.md section 3.3. Fixed before this ran.
C1_MIN_EXACT_FRACTION = 0.90      # share of complexes with all six classes exact
C2_MAX_CONTACT_DIFF = 2           # worst disagreement on any one contact class
C3_MAX_NIS_DIFF = 1.0             # percentage points, any NIS value
C4_MAX_MEDIAN_DG_DIFF = 0.15      # kcal/mol, median over the 81
C5_MAX_WORST_DG_DIFF = 0.5        # kcal/mol, worst complex
C6_MAX_FAILURES = 0               # complexes that will not run at all
C7_MAX_R_DIFF = 0.01              # |R - 0.737|
C7_EXPECTED_R = 0.737


def prodigy_executable() -> Path:
    """The prodigy CLI that belongs to the interpreter running this script."""
    name = "prodigy.exe" if os.name == "nt" else "prodigy"
    exe = Path(sys.executable).parent / name
    if not exe.exists():
        sys.exit(f"prodigy not found at {exe}. Run this with the venv interpreter.")
    return exe


def extract_structures() -> Path:
    """Unpack the structure archive once, into its own directory."""
    target = WORK / "PRODIGYdataset"
    if target.is_dir() and len(list(target.glob("[!._]*.pdb"))) == 81:
        return target
    WORK.mkdir(parents=True, exist_ok=True)
    with tarfile.open(ARCHIVE) as tar:
        # filter="data" refuses absolute paths and paths escaping the target.
        tar.extractall(WORK, filter="data")
    return target


def read_published_table() -> list[dict]:
    with TABLE.open(newline="", encoding="utf-8") as fh:
        return [row for row in csv.DictReader(fh) if row.get("PDB")]


NUMBER = r"(-?\d+(?:\.\d+)?)"


def parse_prodigy_output(text: str) -> dict:
    """Pull the nine numbers out of prodigy's stdout. Raises if any is missing."""
    found = {}
    for column, label in CONTACT_COLUMNS.items():
        m = re.search(rf"No\. of {re.escape(label)} contacts:\s*{NUMBER}", text)
        if not m:
            raise ValueError(f"no line for {label} contacts")
        found[column] = float(m.group(1))
    for column, label in NIS_COLUMNS.items():
        m = re.search(rf"Percentage of {label} NIS residues:\s*{NUMBER}", text)
        if not m:
            raise ValueError(f"no line for {label} NIS")
        found[column] = float(m.group(1))
    m = re.search(rf"Predicted binding affinity \(kcal\.mol-1\):\s*{NUMBER}", text)
    if not m:
        raise ValueError("no predicted binding affinity line")
    found["DG_pred"] = float(m.group(1))
    return found


def run_one(exe: Path, pdb: Path) -> dict:
    # The same call as scripts/build_holdout.py makes, down to the encoding.
    # PRODIGY prints a degree sign, and without a UTF-8 stdout it crashes on a
    # Windows console code page; leaving the encoding to the shell would also
    # mean this script and the build could read the same tool differently.
    env = {**os.environ, "PYTHONIOENCODING": "utf-8"}
    proc = subprocess.run(
        [str(exe), str(pdb), "--selection", "A", "B",
         "--distance-cutoff", str(CONTACT_CUTOFF_ANGSTROM), "-s"],
        capture_output=True, text=True, encoding="utf-8", errors="replace",
        env=env, timeout=300,
    )
    if proc.returncode != 0:
        raise RuntimeError(proc.stderr.strip() or f"exit code {proc.returncode}")
    return parse_prodigy_output(proc.stdout)


def pearson(xs: list[float], ys: list[float]) -> float:
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    num = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    dx = sum((a - mx) ** 2 for a in xs)
    dy = sum((b - my) ** 2 for b in ys)
    return num / (dx * dy) ** 0.5


def median(values: list[float]) -> float:
    s = sorted(values)
    n = len(s)
    return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2


def main() -> int:
    exe = prodigy_executable()
    structures = extract_structures()
    published = read_published_table()
    print(f"complexes in the published table: {len(published)}")
    print(f"contact cut-off: {CONTACT_CUTOFF_ANGSTROM} A (prodigy-prot default)")
    print()

    rows, failures = [], []
    for i, pub in enumerate(published, 1):
        code = pub["PDB"].replace(".pdb", "")
        pdb_path = structures / f"{code}.pdb"
        if not pdb_path.exists():
            failures.append((code, "structure file missing from the archive"))
            continue
        try:
            got = run_one(exe, pdb_path)
        except Exception as exc:                      # noqa: BLE001 - reported, not swallowed
            failures.append((code, str(exc)))
            continue

        row = {"PDB": code}
        for column in CONTACT_COLUMNS:
            row[f"{column}_pub"] = float(pub[column])
            row[f"{column}_got"] = got[column]
            row[f"{column}_diff"] = got[column] - float(pub[column])
        for column in NIS_COLUMNS:
            row[f"{column}_pub"] = float(pub[column])
            row[f"{column}_got"] = got[column]
            row[f"{column}_diff"] = got[column] - float(pub[column])
        row["DG_pub"] = float(pub["DG_pred"])
        row["DG_got"] = got["DG_pred"]
        row["DG_diff"] = got["DG_pred"] - float(pub["DG_pred"])
        row["DG_exp"] = float(pub["DG"])
        rows.append(row)
        print(f"  [{i:>2}/{len(published)}] {code}  dG {row['DG_got']:+.1f} "
              f"(published {row['DG_pub']:+.1f})")

    RESULTS.mkdir(exist_ok=True)
    out = RESULTS / "reproduction_training_set.csv"
    if rows:
        with out.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        print(f"\nper-complex comparison written to {out.relative_to(ROOT)}")

    # ---- the seven preregistered criteria ----
    print("\n" + "=" * 68)
    print("REPRODUCTION CRITERIA (PREREGISTRATION.md section 3.3)")
    print("=" * 68)

    verdicts = []

    exact = sum(
        1 for r in rows
        if all(abs(r[f"{c}_diff"]) < 1e-9 for c in CONTACT_COLUMNS)
    )
    # Out of every complex in the table, not only those that ran: a complex
    # that failed is not one whose contacts matched.
    total = len(published)
    frac = exact / total if total else 0.0
    verdicts.append((
        "1. all six contact classes exact",
        f"{exact}/{total} = {frac:.1%}",
        f">= {C1_MIN_EXACT_FRACTION:.0%}",
        frac >= C1_MIN_EXACT_FRACTION,
    ))

    worst_contact = max(
        (abs(r[f"{c}_diff"]) for r in rows for c in CONTACT_COLUMNS), default=0.0
    )
    verdicts.append((
        "2. worst contact-class disagreement",
        f"{worst_contact:.0f} contacts",
        f"<= {C2_MAX_CONTACT_DIFF}",
        worst_contact <= C2_MAX_CONTACT_DIFF,
    ))

    worst_nis = max(
        (abs(r[f"{c}_diff"]) for r in rows for c in NIS_COLUMNS), default=0.0
    )
    verdicts.append((
        "3. worst NIS disagreement",
        f"{worst_nis:.2f} pct pts",
        f"<= {C3_MAX_NIS_DIFF}",
        worst_nis <= C3_MAX_NIS_DIFF,
    ))

    med_dg = median([abs(r["DG_diff"]) for r in rows]) if rows else 0.0
    verdicts.append((
        "4. median dG disagreement",
        f"{med_dg:.3f} kcal/mol",
        f"<= {C4_MAX_MEDIAN_DG_DIFF}",
        med_dg <= C4_MAX_MEDIAN_DG_DIFF,
    ))

    worst_dg = max((abs(r["DG_diff"]) for r in rows), default=0.0)
    verdicts.append((
        "5. worst dG disagreement",
        f"{worst_dg:.3f} kcal/mol",
        f"<= {C5_MAX_WORST_DG_DIFF}",
        worst_dg <= C5_MAX_WORST_DG_DIFF,
    ))

    verdicts.append((
        "6. complexes that failed to run",
        f"{len(failures)}",
        f"<= {C6_MAX_FAILURES}",
        len(failures) <= C6_MAX_FAILURES,
    ))

    if rows:
        # Signed: on absolute dG a working pipeline correlates positively, and
        # taking abs() of R would let an anticorrelated one pass.
        r_value = pearson([abs(r["DG_got"]) for r in rows],
                          [abs(r["DG_exp"]) for r in rows])
        ok7 = abs(r_value - C7_EXPECTED_R) <= C7_MAX_R_DIFF
    else:
        r_value, ok7 = 0.0, False
    verdicts.append((
        "7. overall Pearson R",
        f"{r_value:.3f}",
        f"|R - {C7_EXPECTED_R}| <= {C7_MAX_R_DIFF}",
        ok7,
    ))

    for name, observed, threshold, ok in verdicts:
        print(f"  {'PASS' if ok else 'FAIL'}  {name:<36} {observed:<22} {threshold}")

    if failures:
        print("\n  complexes that did not run:")
        for code, why in failures:
            print(f"    {code}: {why}")

    all_ok = all(v[3] for v in verdicts)
    print("\n" + ("REPRODUCED: all seven criteria pass."
                  if all_ok else
                  "NOT REPRODUCED. Debug top to bottom; the first failing level "
                  "localizes the fault.\n"
                  "  contacts -> chain selection or parsing\n"
                  "  NIS      -> SASA engine\n"
                  "  dG with contacts and NIS both agreeing -> wrong coefficients "
                  "(Table 3 instead of Equation 2)"))
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
