"""How much do modified residues away from the interface shift PRODIGY's prediction?

DECISION 13 keeps a complex whose modified residues all lie outside PRODIGY's
5.5 A contact cut-off of the other side. Such a residue cannot change the
contact count, but PRODIGY skips it entirely, so it is also missing from the
non-interacting surface over which %NIS is computed. This script measures that
residual directly, on exactly the complexes the rule keeps.

For each kept complex carrying a modified residue, it writes a copy of the
structure in which every modified residue on the selected chains is replaced
by its standard parent amino acid, as named in the file's own MODRES record
(pyroglutamate by GLU or GLN, and so on), keeping those of its atoms that the
parent also has. PRODIGY is run on both versions with the same selection and
cut-off, and the difference in predicted dG is the bias the rule accepts.

It reads the renumbered structures (`DECISION 20`), the same files the build
scores, because its own check requires the dG it recomputes to match the dG the
build recorded. That is safe here: of the MODRES records across the hold-out,
every one names a residue that has coordinates, so renumbering them cannot make
a lookup miss or land on the wrong residue. `crystal_substitutions.py`, which
reads SEQADV rather than MODRES, stays on the deposited files for the opposite
reason, stated there.

Run after scripts/build_holdout.py and scripts/renumber_structures.py. It
computes no metric against measured affinity; only predictions are compared
with predictions.

Usage:
    .venv/Scripts/python scripts/measure_modified_residue_bias.py
"""

from __future__ import annotations

import csv
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
# Run with -I the script's own folder is not on the import path, so it is added.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_holdout import selected_chains  # noqa: E402

TABLE = ROOT / "results" / "holdout.csv"
# The renumbered copies, so that the baseline PRODIGY run here reproduces the
# build's own dg_pred. See the note in the module docstring.
STRUCTURES = ROOT / "data" / "structures" / "holdout_renumbered"
OUT = ROOT / "results" / "modified_residue_bias.csv"
CUTOFF = "5.5"

# Heavy atoms of the 20 standard amino acids, PDB names.
BACKBONE = {"N", "CA", "C", "O", "OXT"}
SIDE_CHAIN = {
    "ALA": {"CB"}, "ARG": {"CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"},
    "ASN": {"CB", "CG", "OD1", "ND2"}, "ASP": {"CB", "CG", "OD1", "OD2"},
    "CYS": {"CB", "SG"}, "GLN": {"CB", "CG", "CD", "OE1", "NE2"},
    "GLU": {"CB", "CG", "CD", "OE1", "OE2"}, "GLY": set(),
    "HIS": {"CB", "CG", "ND1", "CD2", "CE1", "NE2"},
    "ILE": {"CB", "CG1", "CG2", "CD1"}, "LEU": {"CB", "CG", "CD1", "CD2"},
    "LYS": {"CB", "CG", "CD", "CE", "NZ"}, "MET": {"CB", "CG", "SD", "CE"},
    "PHE": {"CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "PRO": {"CB", "CG", "CD"}, "SER": {"CB", "OG"}, "THR": {"CB", "OG1", "CG2"},
    "TRP": {"CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"},
    "TYR": {"CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"},
    "VAL": {"CB", "CG1", "CG2"},
}

# PRODIGY prints dG to one decimal, too coarse for a shift of a few hundredths.
# So dG is recomputed from the features it prints at full precision, with
# Model 6 as given in Equation 2 of the paper (PREREGISTRATION.md section 1.2).
MODEL_6 = {
    "charged-charged": 0.09459, "charged-apolar": 0.10007,
    "polar-polar": -0.19577, "apolar-polar": 0.22671,
    "apolar NIS": -0.18681, "charged NIS": -0.13810,
}
INTERCEPT = 15.9433
FEATURE = {
    "charged-charged": r"No\. of charged-charged contacts:\s*([\d.]+)",
    "charged-apolar": r"No\. of charged-apolar contacts:\s*([\d.]+)",
    "polar-polar": r"No\. of polar-polar contacts:\s*([\d.]+)",
    "apolar-polar": r"No\. of apolar-polar contacts:\s*([\d.]+)",
    "apolar NIS": r"Percentage of apolar NIS residues:\s*([\d.]+)",
    "charged NIS": r"Percentage of charged NIS residues:\s*([\d.]+)",
    # Not in Model 6, read only to check that no contact moved.
    "total contacts": r"No\. of intermolecular contacts:\s*([\d.]+)",
    "charged-polar": r"No\. of charged-polar contacts:\s*([\d.]+)",
    "apolar-apolar": r"No\. of apolar-apolar contacts:\s*([\d.]+)",
}


def read_modres(text: str) -> dict[tuple[str, str, str], str]:
    """(residue name, chain, number with insertion code) -> standard parent."""
    parents = {}
    for line in text.splitlines():
        if line.startswith("MODRES"):
            name, chain, number = line[12:15].strip(), line[16], line[18:23].strip()
            parent = line[24:27].strip()
            if parent in SIDE_CHAIN:
                parents[(name, chain, number)] = parent
    return parents


def standardize(text: str, chains: set[str], pca_parent: str) -> tuple[str, list[str]]:
    """Replace modified residues on the selected chains by their parents.

    The parent comes from the file's MODRES record, except for pyroglutamate
    (PCA). It forms from either glutamine or glutamate, depositors name both
    (across the downloaded hold-out structures, MODRES records name GLN ten
    times and GLU four), and many recent files carry no MODRES record for it at
    all: 9 of the 17 kept complexes carrying PCA have none. So PCA is replaced by `pca_parent`
    whatever the file says, and the caller runs both choices.
    """
    parents = read_modres(text)
    out, converted = [], set()
    for line in text.splitlines():
        if line.startswith("HETATM") and line[21] in chains:
            name, chain, number = line[17:20].strip(), line[21], line[22:27].strip()
            parent = pca_parent if name == "PCA" else parents.get((name, chain, number))
            if parent:
                atom = line[12:16].strip()
                field = line[12:16]
                # Pyroglutamate names its side-chain oxygen OE, a name neither
                # parent has. It is the oxygen both parents call OE1, so it is
                # renamed rather than dropped.
                if name == "PCA" and atom == "OE":
                    atom, field = "OE1", " OE1"
                converted.add(f"{name}{chain}{number}>{parent}")
                if atom in BACKBONE | SIDE_CHAIN[parent]:
                    out.append("ATOM  " + line[6:12] + field + line[16]
                               + f"{parent:>3}" + line[20:])
                continue
            # A hetero group with no parent: a ligand, ion or water, left as it
            # is. A modified residue among them is reported in main.
        out.append(line)
    return "\n".join(out) + "\n", sorted(converted)


def predict(path: Path, ligand: str, receptor: str) -> tuple[float, dict] | None:
    env = {**os.environ, "PYTHONIOENCODING": "utf-8"}
    exe = Path(sys.executable).parent / ("prodigy.exe" if os.name == "nt" else "prodigy")
    proc = subprocess.run(
        [str(exe), str(path), "--distance-cutoff", CUTOFF,
         "--selection", ligand, receptor],
        capture_output=True, text=True, encoding="utf-8", errors="replace",
        env=env, timeout=900)
    found = {k: re.search(p, proc.stdout) for k, p in FEATURE.items()}
    if not all(found.values()):
        return None
    values = {k: float(m.group(1)) for k, m in found.items()}
    # Equation 2 gives the magnitude; PRODIGY reports dG with a negative sign.
    return -(INTERCEPT + sum(w * values[k] for k, w in MODEL_6.items())), values


def main() -> int:
    with TABLE.open(newline="", encoding="utf-8") as fh:
        kept = [r for r in csv.DictReader(fh)
                if r["outcome"] == "ok" and r["modified_residues"] not in ("", "0")]
    print(f"kept complexes carrying a modified residue: {len(kept)}")
    print("dG recomputed from PRODIGY's features with Model 6; change = "
          "standardized minus as deposited\n")
    print(f"  {'code':<6}{'residues':<12}{'as deposited':>13}"
          f"{'PCA as GLN':>12}{'PCA as GLU':>12}   note")

    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        for r in kept:
            source = STRUCTURES / f"{r['code']}.pdb"
            chains = set(r["ligand"].split(",")) | set(r["receptor"].split(","))
            # Both versions are cut down to the two partners, as the build does
            # before running PRODIGY, so the baseline is the build's own input.
            text = source.read_text(encoding="latin-1")
            deposited = Path(tmp) / f"{r['code']}_deposited.pdb"
            deposited.write_text(selected_chains(text, chains), encoding="latin-1")
            original = predict(deposited, r["ligand"], r["receptor"])
            if original is None:
                sys.exit(f"{r['code']}: PRODIGY produced no features")
            before, f_before = original
            # The recomputed dG must round to what the build recorded, or the
            # equation here is not Model 6.
            if abs(round(before, 1) - float(r["dg_pred"])) > 0.1 + 1e-9:
                sys.exit(f"{r['code']}: recomputed dG {before:.3f} disagrees with "
                         f"the build's {r['dg_pred']}")

            n_modified = int(r["modified_residues"])
            row = {"code": r["code"], "modified_names": r["modified_names"],
                   "modified_residues": n_modified,
                   "dg_pred_as_deposited": round(before, 3)}
            notes = []
            for pca_parent in ("GLN", "GLU"):
                # MODRES records sit in the header, so the parents are read from
                # the full file before it is cut down to the selected chains.
                standard_text, converted = standardize(text, chains, pca_parent)
                fixed = Path(tmp) / f"{r['code']}_{pca_parent}.pdb"
                fixed.write_text(selected_chains(standard_text, chains), encoding="latin-1")
                standard = predict(fixed, r["ligand"], r["receptor"])
                if standard is None:
                    sys.exit(f"{r['code']}: PRODIGY produced no features")
                after, f_after = standard
                # The contacts must not move, or the residue was at the
                # interface after all and DECISION 13 should have removed it.
                moved = [k for k in FEATURE if "NIS" not in k and f_before[k] != f_after[k]]
                if moved:
                    notes.append(f"CONTACTS CHANGED with PCA as {pca_parent}: "
                                 + ", ".join(moved))
                key = pca_parent.lower()
                row[f"change_pca_as_{key}"] = round(after - before, 3)
                row[f"converted_pca_as_{key}"] = len(converted)
                row[f"contacts_changed_pca_as_{key}"] = ";".join(moved)
            # Same set converted under both choices; only PCA's parent differs.
            row["fully_converted"] = row["converted_pca_as_gln"] == n_modified
            if not row["fully_converted"]:
                notes.append(f"only {row['converted_pca_as_gln']} of {n_modified} "
                             "have a standard parent; not measured")
            rows.append(row)
            print(f"  {r['code']:<6}{r['modified_names']:<12}{before:>13.3f}"
                  f"{row['change_pca_as_gln']:>+12.3f}{row['change_pca_as_glu']:>+12.3f}"
                  + ("   " + "; ".join(notes) if notes else ""))

    OUT.parent.mkdir(exist_ok=True)
    with OUT.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    # Only complexes in which every modified residue could be replaced count as
    # measured. Averaging in the rest would add zeros that mean "not replaced",
    # not "no effect".
    measured = [r for r in rows if r["fully_converted"]]
    print(f"\nmeasured on {len(measured)} of {len(rows)} complexes "
          f"(the rest carry a residue with no standard parent):")
    for key in ("gln", "glu"):
        changes = [r[f"change_pca_as_{key}"] for r in measured]
        absolute = [abs(c) for c in changes]
        print(f"  PCA as {key.upper()}:  mean |change| {sum(absolute) / len(absolute):.3f}"
              f"   max |change| {max(absolute):.3f}"
              f"   signed mean {sum(changes) / len(changes):+.3f} kcal/mol")
    print("  positive change: the standardized structure is predicted to bind more weakly")
    moved = [r["code"] for r in rows
             if r["contacts_changed_pca_as_gln"] or r["contacts_changed_pca_as_glu"]]
    print(f"  complexes whose contacts changed: {len(moved)} {moved if moved else ''}")
    print(f"table: {OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
