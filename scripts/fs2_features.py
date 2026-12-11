"""The FS2 features of DECISION 16, point 3, for the training set and the hold-out.

FS2 is FS1 plus five properties of the interface: how mobile it is, how much of
it is loop, the resolution of the structure, and how many hydrogen bonds and
salt bridges cross it. This script measures them; it fits no model and reports
no metric.

Every feature is computed in the same way on both sets, on the same structure
files PRODIGY scored:
  - training set: the authors' archive (data/structures/PRODIGYdataset), whose
    two partners are always chains A and B;
  - hold-out: the files cut down to the two partners
    (data/structures/holdout_selected), with the chains of results/holdout.csv.

Two features need what those files lack. Resolution and secondary structure
(HELIX and SHEET records) are read from the full PDB file from RCSB. For the
hold-out that file is already in data/structures/holdout.

The hold-out needs one more step because of `DECISION 20`. The files PRODIGY
scored, and so the files holdout_selected is cut from, are renumbered; HELIX
and SHEET were deliberately left with the numbering they were deposited under.
Each interface residue is therefore translated back to its deposited label,
through the map renumber_structures.py writes, before those records are tested.
Without that step loop_fraction is quietly wrong for every renumbered file: it
was wrong for 114 of the 379 hold-out complexes until this was found. For the 81 training
complexes it is downloaded to data/structures/training_rcsb, and every residue
of the archive is matched to a residue of the RCSB file (see match_archive).
If any residue cannot be matched, the script stops; it does not guess.

Definitions (DECISION 16, point 3):
  interface      the amino-acid residues with any heavy atom within 5.5 A of a
                 heavy atom of the other partner
  b_ratio        mean B of the heavy atoms of the interface residues, divided by
                 mean B of the heavy atoms of all amino-acid residues of both
                 partners (DECISION 3); atoms with occupancy 0 are left out of
                 both means
  loop_fraction  share of interface residues, both partners together, that lie
                 in no HELIX and no SHEET record
  hbonds         pairs of a N or O atom of one partner and a N or O atom of the
                 other within 3.5 A, no angle tested
  salt_bridges   pairs of residues, one per partner, in which an Asp or Glu
                 carboxylate oxygen lies within 4.0 A of a Lys NZ or an Arg NE,
                 NH1 or NH2; each pair of residues counts once
  resolution     in angstroms, from REMARK 2 of the RCSB file

Usage:
    .venv/Scripts/python scripts/fs2_features.py
    .venv/Scripts/python scripts/fs2_features.py --limit 5    # quick test

Writes results/fs2_features.csv.
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.Align import PairwiseAligner
from Bio.PDB import NeighborSearch, PDBParser, Superimposer
from Bio.PDB.Polypeptide import is_aa
from Bio.SeqUtils import seq1

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw"
STRUCTURES = ROOT / "data" / "structures"
ARCHIVE = STRUCTURES / "PRODIGYdataset"
TRAINING_RCSB = STRUCTURES / "training_rcsb"
HOLDOUT_FULL = STRUCTURES / "holdout"
HOLDOUT_SELECTED = STRUCTURES / "holdout_selected"
RENUMBERING_MAP = STRUCTURES / "holdout_renumbered" / "renumbering_map.csv"
TRAINING_TABLE = RAW / "PRODIGY_dataset.csv"
KASTRITIS = RAW / "kastritis2011_benchmark.tsv"
HOLDOUT_TABLE = ROOT / "results" / "holdout.csv"
ANALYSIS_SET = ROOT / "results" / "holdout_analysis_set.csv"
OUT = ROOT / "results" / "fs2_features.csv"

RCSB = "https://files.rcsb.org/download/{code}.pdb"

INTERFACE_CUTOFF = 5.5      # PRODIGY's own contact cut-off
HBOND_CUTOFF = 3.5
SALT_BRIDGE_CUTOFF = 4.0    # Barlow and Thornton 1983
ACID_OXYGENS = {"ASP": {"OD1", "OD2"}, "GLU": {"OE1", "OE2"}}
BASE_NITROGENS = {"LYS": {"NZ"}, "ARG": {"NE", "NH1", "NH2"}}

# An archive structure is the RCSB one if its alpha carbons superimpose onto
# the RCSB ones this closely. PDB files store three decimals, so the same
# coordinates, rotated and rounded again, give an RMSD of about 0.001 A.
MAX_RMSD = 0.01

PARSER = PDBParser(QUIET=True)


# ---------------------------------------------------------------- structures

def first_model(path: Path):
    return next(iter(PARSER.get_structure(path.stem, path)))


def is_amino_acid(residue) -> bool:
    """A standard amino acid, or a modified one that keeps a peptide backbone.

    The second test is the one build_holdout.py uses: a hetero group with N, CA
    and C is a modified amino acid, while water, ions and ligands are not.
    """
    if residue.id[0] == " ":
        return is_aa(residue, standard=True)
    return residue.id[0].startswith("H_") and all(a in residue for a in ("N", "CA", "C"))


def heavy_atoms(residue) -> list:
    # Three archive files carry hydrogens and most files carry none, so
    # hydrogens are left out everywhere. The archive has no element column;
    # Biopython then reads the element from the atom name.
    return [atom for atom in residue if atom.element not in ("H", "D")]


def side_residues(model, chains: list[str]) -> list:
    return [residue for chain in chains if chain in model
            for residue in model[chain] if is_amino_acid(residue)]


# ---------------------------------------------------------------- the features

def interface_residues(side_a: list, side_b: list) -> list:
    """Residues of either side with a heavy atom within 5.5 A of the other side."""
    found = []
    for mine, other in ((side_a, side_b), (side_b, side_a)):
        search = NeighborSearch([atom for residue in other for atom in heavy_atoms(residue)])
        for residue in mine:
            if any(search.search(atom.coord, INTERFACE_CUTOFF) for atom in heavy_atoms(residue)):
                found.append(residue)
    return found


def observed(residue) -> list:
    """Heavy atoms that were seen in the electron density.

    An atom with occupancy 0 was placed in the model but not observed, and some
    files give it B = 0, which would read as a perfectly rigid atom. It is left
    out of the B ratio only (DECISION 16, amended 2026-12-06); it still counts
    for the interface and the other features, as it does in PRODIGY's contacts.
    """
    return [atom for atom in heavy_atoms(residue) if atom.get_occupancy() > 0]


def b_ratio(interface: list, side_a: list, side_b: list) -> float:
    inside = [atom.get_bfactor() for residue in interface for atom in observed(residue)]
    everywhere = [atom.get_bfactor() for residue in side_a + side_b
                  for atom in observed(residue)]
    return float(np.mean(inside) / np.mean(everywhere))


def hydrogen_bonds(side_a: list, side_b: list) -> int:
    polar_b = [atom for residue in side_b for atom in heavy_atoms(residue)
               if atom.element in ("N", "O")]
    search = NeighborSearch(polar_b)
    count = 0
    for residue in side_a:
        for atom in heavy_atoms(residue):
            if atom.element in ("N", "O"):
                count += len(search.search(atom.coord, HBOND_CUTOFF))
    return count


def charged_atoms(residues: list, names: dict[str, set[str]]) -> list:
    return [atom for residue in residues if residue.get_resname() in names
            for atom in residue if atom.get_id() in names[residue.get_resname()]]


def salt_bridges(side_a: list, side_b: list) -> int:
    pairs = set()
    for acid_side, base_side in ((side_a, side_b), (side_b, side_a)):
        search = NeighborSearch(charged_atoms(base_side, BASE_NITROGENS))
        for oxygen in charged_atoms(acid_side, ACID_OXYGENS):
            for nitrogen in search.search(oxygen.coord, SALT_BRIDGE_CUTOFF):
                # One entry per pair of residues, however many atom pairs it has.
                pairs.add((oxygen.get_parent().get_full_id(),
                           nitrogen.get_parent().get_full_id()))
    return len(pairs)


# ---------------------------------------------------------------- RCSB header

def resolution(path: Path) -> float:
    for line in path.read_text(encoding="latin-1").splitlines():
        if line.startswith("REMARK   2 RESOLUTION."):
            match = re.search(r"(\d+\.\d+)\s+ANGSTROM", line)
            if match:
                return float(match.group(1))
            sys.exit(f"{path.name}: no resolution in {line.strip()!r}")
    sys.exit(f"{path.name}: no REMARK 2 resolution line")


def residue_key(seq: int, icode: str) -> tuple[int, str]:
    # Insertion codes sort after the plain number: 82 < 82A < 82B < 83.
    return seq, icode.strip()


def renumbering_map() -> dict[str, dict[tuple[str, int], tuple[int, str]]]:
    """For every rewritten hold-out file, new residue number -> deposited label.

    `DECISION 20` renumbered the hold-out coordinates and left HELIX and SHEET
    as deposited, so a residue read out of a renumbered file has to be
    translated back before those records can be tested. Files that carried no
    insertion code were copied unchanged and are absent from the map: for them
    the two numberings are the same.
    """
    if not RENUMBERING_MAP.exists():
        sys.exit(f"{RENUMBERING_MAP.relative_to(ROOT)} is missing. Run "
                 f"scripts/renumber_structures.py first (DECISION 20).")
    back: dict[str, dict[tuple[str, int], tuple[int, str]]] = {}
    with RENUMBERING_MAP.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            key = (row["chain"], int(row["new_resseq"]))
            back.setdefault(row["code"], {})[key] = (int(row["old_resseq"]),
                                                     row["old_icode"] or " ")
    return back


def deposited_label(code: str, back: dict, chain: str, residue) -> tuple[int, str]:
    """The number and insertion code this residue was deposited under."""
    if not back:
        return residue.id[1], residue.id[2]      # the file was never renumbered
    key = (chain, residue.id[1])
    if key not in back:
        sys.exit(f"{code}: residue {chain} {residue.id[1]} of the renumbered file "
                 f"is not in {RENUMBERING_MAP.name}; rerun "
                 f"scripts/renumber_structures.py")
    return back[key]


def secondary_structure(path: Path) -> list[tuple[str, tuple, tuple]]:
    """Every HELIX and SHEET record as (chain, first residue, last residue).

    Column positions are those of the PDB format, version 3.3.
    """
    ranges = []
    for line in path.read_text(encoding="latin-1").splitlines():
        if line.startswith("HELIX "):
            ranges.append((line[19], residue_key(int(line[21:25]), line[25]),
                           residue_key(int(line[33:37]), line[37])))
        elif line.startswith("SHEET "):
            ranges.append((line[21], residue_key(int(line[22:26]), line[26]),
                           residue_key(int(line[33:37]), line[37])))
    return ranges


def in_helix_or_sheet(chain: str, seq: int, icode: str, ranges) -> bool:
    key = residue_key(seq, icode)
    return any(chain == c and first <= key <= last for c, first, last in ranges)


def download(code: str) -> Path:
    """The RCSB file of a training complex, fetched once and kept."""
    TRAINING_RCSB.mkdir(parents=True, exist_ok=True)
    path = TRAINING_RCSB / f"{code}.pdb"
    if path.exists() and path.stat().st_size > 0:
        return path
    partial = path.with_name(path.name + ".part")
    try:
        with urllib.request.urlopen(RCSB.format(code=code), timeout=120) as response:
            partial.write_bytes(response.read())
    except OSError as exc:
        partial.unlink(missing_ok=True)
        sys.exit(f"{code}: download failed ({exc}); re-run when the network is back")
    partial.replace(path)
    return path


# ---------------------------------------------------------------- training set

def residue_letters(residues: list) -> str:
    return "".join(seq1(residue.get_resname()) for residue in residues)


def align(archive_residues: list, rcsb_residues: list) -> list | None:
    """Pair each archive residue with an RCSB residue of the same name, in order.

    A global alignment of the two sequences. The archive may lack residues the
    RCSB file has, so gaps are allowed, but a mismatch is not. Returns None if
    any archive residue is left unpaired or paired with a different residue.
    """
    aligner = PairwiseAligner(mode="global", match_score=1, mismatch_score=-100,
                              open_gap_score=-2, extend_gap_score=-0.1, end_gap_score=0)
    alignment = next(iter(aligner.align(residue_letters(archive_residues),
                                        residue_letters(rcsb_residues))))
    pairs = []
    for (a_start, a_end), (r_start, _) in zip(*alignment.aligned):
        for offset in range(a_end - a_start):
            pairs.append((archive_residues[a_start + offset], rcsb_residues[r_start + offset]))
    complete = len(pairs) == len(archive_residues)
    same = all(a.get_resname() == r.get_resname() for a, r in pairs)
    return pairs if complete and same else None


def anchor_atoms(pairs: list) -> tuple[list, list] | None:
    """The alpha carbons of each pair, or the first atom of a residue cut short."""
    archive_atoms, rcsb_atoms = [], []
    for a, r in pairs:
        name = "CA" if "CA" in a else heavy_atoms(a)[0].get_id()
        if name not in r:
            return None
        archive_atoms.append(a[name])
        rcsb_atoms.append(r[name])
    return archive_atoms, rcsb_atoms


def match_archive(code: str, archive, rcsb, label: str) -> dict:
    """Map each archive residue to (chain, number, insertion code) in the RCSB file.

    The Kastritis label names the RCSB chains of each partner, for example
    C:AB. The archive renames the partners A and B, may renumber them, and in at
    least one case (4CPA) has moved the whole complex to another frame, so
    neither names, numbers nor raw coordinates can be compared directly.
    Instead, two checks must both pass:
      1. sequence: each archive chain aligns to one partner's chains with every
         residue paired to a residue of the same name;
      2. structure: the paired alpha carbons of both chains together superimpose
         onto the RCSB ones with an RMSD under 0.01 A, which is what the same
         coordinates moved by one rotation and rounded give.
    Both ways round (A to the first partner or to the second) are tried, and
    exactly one must pass. Otherwise the script stops; it does not guess.
    """
    # A partner's chains are taken in the order the RCSB file lists them, not the
    # order of the label: the archive joined them in file order (1BJ1, 1JPS and
    # 1WEJ are labelled HL, but L comes first in the file and in the archive).
    partners = [[residue for chain in rcsb if chain.id in side
                 for residue in chain if is_amino_acid(residue)]
                for side in label.split(":")]
    chains = {name: [r for r in archive[name] if is_amino_acid(r)] for name in ("A", "B")}

    passed = []
    for first, second in ((0, 1), (1, 0)):
        pairs_a = align(chains["A"], partners[first])
        pairs_b = align(chains["B"], partners[second])
        if pairs_a is None or pairs_b is None:
            continue
        atoms = anchor_atoms(pairs_a + pairs_b)
        if atoms is None:
            continue
        superimposer = Superimposer()
        superimposer.set_atoms(atoms[1], atoms[0])
        if superimposer.rms < MAX_RMSD:
            passed.append(pairs_a + pairs_b)

    if len(passed) != 1:
        sys.exit(f"{code}: the archive matches {len(passed)} ways of reading {label} "
                 f"in the RCSB file, not one; stopping rather than guessing")
    return {(a.get_parent().id, a.id): (r.get_parent().id, r.id[1], r.id[2])
            for a, r in passed[0]}


def training_rows(limit: int | None) -> list[dict]:
    table = pd.read_csv(TRAINING_TABLE)
    kastritis = pd.read_csv(KASTRITIS, sep="\t")
    labels = dict(zip(kastritis.pdb, kastritis.complex.str.split("_").str[1]))
    codes = [name.removesuffix(".pdb") for name in table.PDB]
    if limit:
        codes = codes[:limit]

    rows = []
    for i, code in enumerate(codes, 1):
        archive = first_model(ARCHIVE / f"{code}.pdb")
        full = download(code)
        rcsb = first_model(full)
        mapping = match_archive(code, archive, rcsb, labels[code])

        side_a, side_b = side_residues(archive, ["A"]), side_residues(archive, ["B"])
        interface = interface_residues(side_a, side_b)
        ranges = secondary_structure(full)
        loops = 0
        for residue in interface:
            chain, seq, icode = mapping[(residue.get_parent().id, residue.id)]
            loops += not in_helix_or_sheet(chain, seq, icode, ranges)

        rows.append(features("training", code, side_a, side_b, interface, loops,
                             resolution(full), len(mapping)))
        if i % 20 == 0 or i == len(codes):
            print(f"  training {i}/{len(codes)}")
    return rows


# ---------------------------------------------------------------- hold-out

def chain_list(value: str) -> list[str]:
    return [c.strip() for c in str(value).split(",") if c.strip()]


def holdout_rows(limit: int | None) -> tuple[list[dict], list[str]]:
    table = pd.read_csv(HOLDOUT_TABLE).set_index("code")
    codes = list(pd.read_csv(ANALYSIS_SET).code)
    if limit:
        codes = codes[:limit]

    rows, disagreements = [], []
    all_labels = renumbering_map()
    for i, code in enumerate(codes, 1):
        entry = table.loc[code]
        selected = first_model(HOLDOUT_SELECTED / f"{code}.pdb")
        full = HOLDOUT_FULL / f"{code}.pdb"
        side_a = side_residues(selected, chain_list(entry.ligand))
        side_b = side_residues(selected, chain_list(entry.receptor))
        interface = interface_residues(side_a, side_b)
        # The selected file keeps the chain names of the full one, but after
        # DECISION 20 not the residue numbers, so each interface residue is
        # translated back to the label it was deposited under before the HELIX
        # and SHEET records of the full file are tested against it.
        ranges = secondary_structure(full)
        back = all_labels.get(code, {})
        loops = 0
        for residue in interface:
            chain = residue.get_parent().id
            seq, icode = deposited_label(code, back, chain, residue)
            if not in_helix_or_sheet(chain, seq, icode, ranges):
                loops += 1

        header = resolution(full)
        if not pd.isna(entry.resolution) and abs(header - float(entry.resolution)) > 0.005:
            disagreements.append(f"{code}: header {header}, table {entry.resolution}")
        rows.append(features("holdout", code, side_a, side_b, interface, loops, header, ""))
        if i % 50 == 0 or i == len(codes):
            print(f"  hold-out {i}/{len(codes)}")
    return rows, disagreements


# ---------------------------------------------------------------- output

def features(dataset, code, side_a, side_b, interface, loops, res, matched) -> dict:
    if not interface:
        sys.exit(f"{code}: no interface residues at {INTERFACE_CUTOFF} A")
    return {
        "set": dataset,
        "code": code,
        "interface_residues": len(interface),
        "b_ratio": round(b_ratio(interface, side_a, side_b), 4),
        "loop_fraction": round(loops / len(interface), 4),
        "hbonds": hydrogen_bonds(side_a, side_b),
        "salt_bridges": salt_bridges(side_a, side_b),
        "resolution": res,
        "archive_residues_matched": matched,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--limit", type=int, help="only the first N of each set, to test")
    args = parser.parse_args()

    print("training set: archive structures, RCSB headers")
    rows = training_rows(args.limit)
    print("hold-out analysis set: selected structures, RCSB headers")
    holdout, disagreements = holdout_rows(args.limit)
    rows += holdout

    print(f"\nresolution: header and results/holdout.csv disagree for "
          f"{len(disagreements)} hold-out complexes")
    for line in disagreements:
        print(f"  {line}")

    frame = pd.DataFrame(rows)
    print("\nmedians by set")
    print(frame.groupby("set")[["interface_residues", "b_ratio", "loop_fraction",
                                "hbonds", "salt_bridges", "resolution"]]
          .median().round(3).to_string())

    if args.limit:
        print("\n--limit: nothing written")
        return 0
    frame.to_csv(OUT, index=False)
    print(f"\nwritten: {OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
