"""The two extra features of DECISION 7's ten-feature sensitivity set.

`DECISION 7` names contact cluster count and contact density but did not say how
to compute either. The addition of 15 December 2026 does, and this script is that
addition in code. It was written after the definitions were pushed and before any
value it produces had been seen.

For every complex of the analysis set it computes three numbers:

  bsa              buried surface area, in A^2:
                       SASA(ligand side) + SASA(receptor side) - SASA(complex)
                   with freesasa, which is the engine PRODIGY itself uses, and the
                   NACCESS radii and 1.4 A probe PRODIGY uses, so the surface is
                   measured the way the model measures it;
  contact_density  ics_total / (bsa / 100): interface contacts per 100 A^2 of
                   buried surface;
  cluster_count    the number of patches the interface falls into. An interface
                   residue is one that has at least one contact (any heavy-atom
                   pair of the two sides within 5.5 A, PRODIGY's own definition).
                   Take the C-alpha atoms of the interface residues of both sides
                   together, join two residues whose C-alpha atoms are within 8 A,
                   and count the connected groups. The 8 A is a convention, not a
                   measurement, and no other cutoff is run.

The structure read is exactly the one the scoring read: the renumbered file of
`DECISION 20`, cut down to the two partners (`build_holdout.selected_chains`),
parsed and cleaned by PRODIGY's own parser, and the contacts come from PRODIGY's
own contact routine. As a check, the number of contacts found here must equal
`ics_total` in results/holdout.csv. Any complex where it does not, or where
something cannot be computed, is written to the table with a status other than
"ok" and counted in the printout, not dropped silently.

Nothing here looks at an error or at dG_exp; the output holds features only.

Usage:
    .venv/Scripts/python scripts/sensitivity_features.py

Writes results/sensitivity_features.csv.
"""

from __future__ import annotations

import sys
import tempfile
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB.Model import Model
from Bio.PDB.Structure import Structure
from freesasa import Classifier, calc, structureFromBioPDB
from prodigy_prot import NACCESS_CONFIG
from prodigy_prot.modules.parsers import parse_structure
from prodigy_prot.modules.prodigy import Prodigy
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parent.parent
# Run with -I the script's own folder is not on the import path, so it is added.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_holdout import selected_chains  # noqa: E402

HOLDOUT = ROOT / "results" / "holdout.csv"
ANALYSIS = ROOT / "results" / "holdout_analysis_set.csv"
STRUCTURES = ROOT / "data" / "structures" / "holdout_renumbered"
OUT = ROOT / "results" / "sensitivity_features.csv"

PATCH_CUTOFF = 8.0          # A, between C-alpha atoms (DECISION 7, addition of 2026-12-15)
CONTACT_CUTOFF = 5.5        # A, PRODIGY's own

CLASSIFIER = Classifier(str(NACCESS_CONFIG))


def total_sasa(model: Model, chains: set[str]) -> float:
    """Solvent-accessible area of the chosen chains of a model, as if alone.

    A copy of each chain is put into a new model, so that the area of one side
    is measured without the other side being there to cover it.
    """
    part = Model(0)
    for chain in model:
        if chain.id in chains:
            part.add(chain.copy())
    holder = Structure("part")
    holder.add(part)
    return float(calc(structureFromBioPDB(holder, CLASSIFIER)).totalArea())


def patch_count(residues: list) -> int:
    """Connected groups of residues whose C-alpha atoms are within PATCH_CUTOFF."""
    points = np.array([residue["CA"].coord for residue in residues])
    pairs = np.array(sorted(cKDTree(points).query_pairs(PATCH_CUTOFF)))
    if len(pairs) == 0:
        return len(residues)
    n = len(residues)
    graph = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
    return int(connected_components(graph, directed=False)[0])


def features(code: str, ligand: str, receptor: str, ics_total: float) -> dict:
    """The three numbers for one complex, and a status saying whether to trust them."""
    row = {"code": code, "bsa": np.nan, "contact_density": np.nan,
           "cluster_count": np.nan, "interface_residues": np.nan,
           "contacts_found": np.nan, "status": "ok"}

    chains = set(ligand.split(",")) | set(receptor.split(","))
    text = selected_chains((STRUCTURES / f"{code}.pdb").read_text(encoding="latin-1"),
                           chains)
    with tempfile.TemporaryDirectory() as folder:
        cut = Path(folder) / f"{code}.pdb"
        cut.write_text(text, encoding="latin-1")
        models, _, _ = parse_structure(str(cut))
    model = models[0]

    prodigy = Prodigy(model, name=code, selection=[ligand, receptor])
    prodigy.predict(distance_cutoff=CONTACT_CUTOFF)
    row["contacts_found"] = len(prodigy.ic_network)
    if len(prodigy.ic_network) != round(ics_total):
        row["status"] = (f"contacts differ: {len(prodigy.ic_network)} here, "
                         f"{ics_total:.0f} in holdout.csv")

    # The interface residues, each once, in a fixed order.
    seen = {}
    for first, second in prodigy.ic_network:
        for residue in (first, second):
            seen[(residue.get_parent().id, residue.id)] = residue
    interface = [seen[key] for key in sorted(seen)]
    row["interface_residues"] = len(interface)
    if not all("CA" in residue for residue in interface):
        row["status"] = "an interface residue has no C-alpha"
        return row
    row["cluster_count"] = patch_count(interface)

    apart = (total_sasa(model, set(ligand.split(",")))
             + total_sasa(model, set(receptor.split(","))))
    row["bsa"] = apart - total_sasa(model, chains)
    if row["bsa"] > 0:
        row["contact_density"] = ics_total / (row["bsa"] / 100.0)
    else:
        row["status"] = "buried surface is not positive"
    return row


def main() -> int:
    warnings.filterwarnings("ignore")
    holdout = pd.read_csv(HOLDOUT)
    wanted = pd.read_csv(ANALYSIS)[["code"]]
    table = wanted.merge(holdout[["code", "ligand", "receptor", "ics_total"]],
                         on="code", how="left")
    assert table.ligand.notna().all(), "an analysis-set complex has no scored row"

    print(f"sensitivity features for {len(table)} complexes of the analysis set")
    rows = []
    for number, entry in enumerate(table.itertuples(), 1):
        try:
            rows.append(features(entry.code, entry.ligand, entry.receptor,
                                 float(entry.ics_total)))
        except Exception as problem:                       # noqa: BLE001
            rows.append({"code": entry.code,
                         "status": f"failed: {type(problem).__name__}: {problem}"[:120]})
        if number % 50 == 0:
            print(f"  {number}/{len(table)}", flush=True)

    result = pd.DataFrame(rows).sort_values("code").reset_index(drop=True)
    result.to_csv(OUT, index=False, float_format="%.4f")

    ok = result.status == "ok"
    print(f"\n{int(ok.sum())} of {len(result)} computed and checked")
    for status, count in result.loc[~ok, "status"].str.slice(0, 40).value_counts().items():
        print(f"  not ok ({count}): {status}")
    for name in ("bsa", "contact_density", "cluster_count"):
        values = result.loc[ok, name]
        print(f"  {name:16s} min {values.min():8.2f}  median {values.median():8.2f}"
              f"  max {values.max():8.2f}")
    print(f"\ntable: {OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
