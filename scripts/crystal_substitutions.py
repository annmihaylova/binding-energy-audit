"""Every substitution a crystal carries, and how far it sits from the interface.

A PDB file records in its SEQADV lines each place where the crystallized protein
differs from the reference sequence in UniProt. Some of those differences are
engineered mutations; others are expression tags or database conflicts.

A measured affinity belongs to the structure only if the protein that was
measured is the protein that was crystallized. A substitution buried on the far
side of the molecule cannot change the interface PRODIGY sees; one sitting in
the interface can. This script states, for every complex, where each
substitution is, so that the rule can be applied by distance and not by eye.

The distance reported is the shortest distance from any heavy atom of the
substituted residue to any heavy atom of the other side of the complex. The
cut-off that counts as "in the interface" is PRODIGY's own contact cut-off,
5.5 A, the same one DECISION 13 already uses for modified residues.

This script reads the structures as they were deposited, not the renumbered
copies of `DECISION 20`, and must keep doing so. Many SEQADV lines name a
residue that the crystal never resolved, an expression tag above all: 2586 of
them across the hold-out. Renumbering cannot give those a residue to point at,
and for 897 of them the number they carry happens to be the new number of some
other residue, which would make this script report a substitution at a place
that has none. The numbers printed here are also the deposited ones, so a
reader can check any row against the PDB entry itself.

Nothing here reads an affinity or a prediction.

Usage:
    .venv/Scripts/python scripts/crystal_substitutions.py
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy
import pandas as pd
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.Polypeptide import is_aa

ROOT = Path(__file__).resolve().parent.parent
HOLDOUT = ROOT / "results" / "holdout.csv"
ANALYSIS = ROOT / "results" / "holdout_analysis_set.csv"
# Deposited, not renumbered, and deliberately. See the module docstring.
STRUCTURES = ROOT / "data" / "structures" / "holdout"
OUT = ROOT / "results" / "crystal_substitutions.csv"

# PRODIGY's contact cut-off, as in build_holdout.py.
CONTACT_CUTOFF_ANGSTROM = 5.5

# SEQADV comments that mean the crystallized residue replaces a different one.
# An expression tag or a cloning artifact is an addition at a terminus, not a
# replacement, and has no reference residue to compare against.
SUBSTITUTION_COMMENTS = ("ENGINEERED MUTATION", "VARIANT", "CONFLICT",
                         "MUTATION", "SEE REMARK 999", "MODIFIED RESIDUE")


def read_seqadv(path: Path) -> list[dict]:
    """The SEQADV lines that replace one residue by another."""
    out = []
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith("SEQADV"):
            continue
        reference = line[39:42].strip()
        comment = line[49:70].strip()
        # No reference residue means nothing was replaced.
        if not reference:
            continue
        if not any(key in comment for key in SUBSTITUTION_COMMENTS):
            continue
        out.append({
            "crystal_residue": line[12:15].strip(),
            "chain": line[16].strip(),
            "number": line[18:22].strip(),
            "insertion": line[22].strip(),
            "reference_residue": reference,
            "comment": comment,
        })
    return out


def structure_of(code: str):
    path = STRUCTURES / f"{code}.pdb"
    if path.exists():
        return PDBParser(QUIET=True).get_structure(code, path), path
    path = STRUCTURES / f"{code}.cif"
    if path.exists():
        return MMCIFParser(QUIET=True).get_structure(code, path), path
    return None, None


def side_atoms(model, chains: list[str]) -> list:
    """Heavy atoms of the amino acids on one side of the complex."""
    out = []
    for chain_id in chains:
        if chain_id not in model:
            continue
        for residue in model[chain_id]:
            if not is_aa(residue, standard=False):
                continue
            out.extend(a for a in residue if a.element != "H")
    return out


def main() -> int:
    # Only the three columns that say which chains form the complex. The
    # affinity and the prediction in this file are not read.
    holdout = pd.read_csv(HOLDOUT, usecols=["code", "ligand", "receptor"])
    analysis = pd.read_csv(ANALYSIS)
    wanted = analysis.merge(holdout, on="code", how="left")

    rows = []
    for entry in wanted.itertuples():
        structure, path = structure_of(entry.code)
        if structure is None:
            rows.append({"code": entry.code, "complex_type": entry.complex_type,
                         "outcome": "structure file not found"})
            continue
        model = next(iter(structure))
        ligand = str(entry.ligand).split(",")
        receptor = str(entry.receptor).split(",")
        ligand = [c.strip() for c in ligand if c.strip()]
        receptor = [c.strip() for c in receptor if c.strip()]

        substitutions = read_seqadv(path)
        if not substitutions:
            rows.append({"code": entry.code, "complex_type": entry.complex_type,
                         "outcome": "no substitution"})
            continue

        coordinates = {}
        for side, chains in (("ligand", ligand), ("receptor", receptor)):
            atoms = side_atoms(model, chains)
            coordinates[side] = (numpy.array([a.coord for a in atoms])
                                 if atoms else None)

        for item in substitutions:
            chain = item["chain"]
            # The other side is whichever side this chain is not on.
            if chain in ligand:
                other = "receptor"
            elif chain in receptor:
                other = "ligand"
            else:
                other = None

            distance = ""
            note = ""
            if other is None:
                note = "chain is not part of the complex"
            elif coordinates[other] is None:
                note = "the other side has no atoms in the file"
            elif not item["number"].lstrip("-").isdigit():
                note = "no residue number in the SEQADV line"
            else:
                key = (" ", int(item["number"]), item["insertion"] or " ")
                if chain not in model or key not in model[chain]:
                    note = "residue not modelled"
                else:
                    atoms = [a.coord for a in model[chain][key]
                             if a.element != "H"]
                    gaps = [numpy.linalg.norm(coordinates[other] - a, axis=1).min()
                            for a in atoms]
                    distance = round(float(min(gaps)), 1)

            rows.append({
                "code": entry.code,
                "complex_type": entry.complex_type,
                "chain": chain,
                "reference_residue": item["reference_residue"],
                "number": item["number"] + item["insertion"],
                "crystal_residue": item["crystal_residue"],
                "comment": item["comment"],
                "distance_to_other_side": distance,
                "in_interface": ("" if distance == ""
                                 else distance <= CONTACT_CUTOFF_ANGSTROM),
                "outcome": note or "measured",
            })

    fields = ["code", "complex_type", "chain", "reference_residue", "number",
              "crystal_residue", "comment", "distance_to_other_side",
              "in_interface", "outcome"]
    with OUT.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})

    measured = [r for r in rows if r["outcome"] == "measured"]
    inside = [r for r in measured if r["in_interface"] is True]
    codes_inside = sorted({r["code"] for r in inside})
    print(f"complexes read: {len(wanted)}")
    print(f"substitutions measured: {len(measured)}")
    print(f"within {CONTACT_CUTOFF_ANGSTROM} A of the other side: {len(inside)}"
          f" in {len(codes_inside)} complexes")
    for complex_type in sorted({r["complex_type"] for r in inside}):
        codes = sorted({r["code"] for r in inside
                        if r["complex_type"] == complex_type})
        print(f"  {complex_type}: {len(codes)}  {' '.join(codes)}")
    print(f"written: {OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
