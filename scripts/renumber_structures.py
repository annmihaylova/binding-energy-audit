"""Rewrite hold-out structures so that no residue carries an insertion code.

`DECISION 20`. PRODIGY 2.5.1 silently deletes every residue whose PDB insertion
code is not blank (`prodigy_prot/modules/parsers.py`, lines 98-102). The 81
training structures come from the authors' renumbered archive and have none; the
hold-out comes from RCSB and does, which means the model was fitted on whole
interfaces and scored here on truncated ones.

This script removes the asymmetry by renumbering, and nothing else. It edits the
PDB text in place by column, rather than parsing and re-writing the file, so that
every other record and every other field survives byte for byte:

  - columns 23-26 (resSeq) are replaced by a counter that runs 1..n within each
    chain, in the order residues appear;
  - column 27 (iCode) is blanked;
  - ATOM, HETATM and ANISOU records are touched; everything else is copied
    through unchanged. TER is deliberately left alone: it marks the end of a
    chain, its residue fields are redundant, and neither PRODIGY nor Biopython
    reads them, so rewriting it would risk more than it fixes;
  - the counter restarts at each MODEL record and at each new chain.

The residues themselves are untouched: none is added, removed or reordered, and
no coordinate changes. Only the labels change, which is exactly enough to stop
PRODIGY throwing residues away.

Usage:
    .venv/Scripts/python scripts/renumber_structures.py

Reads data/structures/holdout, writes data/structures/holdout_renumbered and
results/renumbering_log.csv.
"""

from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SOURCE = ROOT / "data" / "structures" / "holdout"
TARGET = ROOT / "data" / "structures" / "holdout_renumbered"
LOG = ROOT / "results" / "renumbering_log.csv"

TOUCHED = ("ATOM  ", "HETATM", "ANISOU")


def renumber(text: str) -> tuple[str, int, int]:
    """Return the rewritten file, the residues seen, and those with an insertion code."""
    out: list[str] = []
    numbering: dict[str, int] = {}      # chain -> last number handed out
    current: dict[str, tuple[str, str]] = {}   # chain -> its (resSeq, iCode) now
    residues = inserted = 0

    for line in text.splitlines(keepends=True):
        record = line[:6]
        if record == "MODEL ":
            numbering.clear()
            current.clear()
            out.append(line)
            continue
        if record not in TOUCHED or len(line.rstrip("\r\n")) < 27:
            out.append(line)
            continue

        chain = line[21]
        key = (line[22:26], line[26])
        if current.get(chain) != key:
            # A residue we have not numbered yet. An ANISOU line repeats its
            # ATOM's labels, so it matches and keeps the number just given.
            numbering[chain] = numbering.get(chain, 0) + 1
            current[chain] = key
            residues += 1
            if key[1] != " ":
                inserted += 1
        out.append(f"{line[:22]}{numbering.get(chain, 1):>4} {line[27:]}")

    return "".join(out), residues, inserted


def count_insertion_codes(text: str) -> int:
    seen, n = set(), 0
    for line in text.splitlines():
        if line[:6] in ("ATOM  ", "HETATM") and len(line) >= 27 and line[26] != " ":
            key = (line[21], line[22:27])
            if key not in seen:
                seen.add(key)
                n += 1
    return n


def main() -> int:
    if not SOURCE.is_dir():
        raise SystemExit(f"{SOURCE} is missing. Run scripts/build_holdout.py first.")
    TARGET.mkdir(parents=True, exist_ok=True)

    rows, changed, total_inserted = [], 0, 0
    files = sorted(p for p in SOURCE.glob("*.pdb") if not p.name.startswith("._"))
    for path in files:
        text = path.read_text(encoding="latin-1")
        before = count_insertion_codes(text)
        rewritten, residues, inserted = renumber(text)
        after = count_insertion_codes(rewritten)
        if after != 0:
            raise SystemExit(f"{path.name}: {after} insertion codes survived the rewrite")
        (TARGET / path.name).write_text(rewritten, encoding="latin-1", newline="")
        rows.append({"code": path.stem, "residues": residues,
                     "insertion_codes_before": before, "insertion_codes_after": after})
        changed += before > 0
        total_inserted += before

    LOG.parent.mkdir(exist_ok=True)
    with LOG.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    print(f"{len(files)} structures read from {SOURCE.relative_to(ROOT)}")
    print(f"{changed} carried insertion codes, {total_inserted} residues in all")
    print(f"written to {TARGET.relative_to(ROOT)}; none of them now carries one")
    print(f"log: {LOG.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
