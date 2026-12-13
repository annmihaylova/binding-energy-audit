"""Rewrite hold-out structures so that no residue carries an insertion code.

`DECISION 20`. PRODIGY 2.5.1 silently deletes residues whose PDB insertion code
is not blank (`prodigy_prot/modules/parsers.py`, lines 98-102), though not all of
them: the loop removes items from the list it is walking, so the neighbour of each
deleted residue is skipped and survives. The 81 training structures come from the
authors' renumbered archive and have no insertion codes; the hold-out comes from
RCSB and does, which means the model was fitted on whole interfaces and scored
here on partly truncated ones.

This script removes the asymmetry by renumbering, and nothing else.

A structure that carries no insertion code is copied byte for byte and never
touched, so only the files that need changing are changed. For the rest the PDB
text is edited in place by column, rather than parsed and re-written, so that
every other record and every other field survives byte for byte:

  - columns 23-26 (resSeq) of ATOM, HETATM and ANISOU are replaced by a counter
    that runs 1..n within each chain, in the order residues appear, and column
    27 (iCode) is blanked;
  - the same mapping is applied to the residue that MODRES and SEQADV point at,
    in their own columns 19-22 and 23, so that those records still name the
    residues they describe. `measure_modified_residue_bias.py` reads MODRES and
    `crystal_substitutions.py` reads SEQADV, and both look residues up by
    number; leaving them stale would make those lookups miss in silence;
  - every other record is copied through unchanged. TER is left alone on
    purpose: it marks the end of a chain, its residue fields are redundant,
    nothing here reads them, and short TER lines would otherwise be treated
    differently from padded ones;
  - the counter restarts at each MODEL record and at each new chain.

Records this script does **not** remap: HELIX, SHEET, SITE, SSBOND, LINK,
CISPEP and DBREF. In a rewritten file they still carry the deposited numbering
and no longer agree with the coordinates. PRODIGY ignores them, but a script
that reads one of them has to either read `data/structures/holdout`, the
deposited copy, or translate each residue back to the label it was deposited
under. So that it can, the mapping this script uses is written out beside the
structures as `renumbering_map.csv`: one row per residue of every rewritten
file, giving the chain, the deposited number, the deposited insertion code and
the new number. `fs2_features.py` reads HELIX and SHEET and uses it. Files
copied unchanged are absent from the map, because for them the two numberings
are the same (`LIMITATIONS.md`).

The residues themselves are untouched: none is added, removed or reordered, and
no coordinate changes. Only the labels change, which is exactly enough to stop
PRODIGY throwing residues away.

Usage:
    .venv/Scripts/python scripts/renumber_structures.py

Reads data/structures/holdout, writes data/structures/holdout_renumbered (the
structures and renumbering_map.csv) and results/renumbering_log.csv.
"""

from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SOURCE = ROOT / "data" / "structures" / "holdout"
TARGET = ROOT / "data" / "structures" / "holdout_renumbered"
MAP = TARGET / "renumbering_map.csv"
LOG = ROOT / "results" / "renumbering_log.csv"

COORDINATES = ("ATOM  ", "HETATM", "ANISOU")
POINTERS = ("MODRES", "SEQADV")          # records that name a residue by number


def renumber(text: str) -> tuple[str, dict, list[tuple[str, int, str, int]]]:
    """Return the rewritten file, what the rewrite did, and the mapping.

    One pass numbers the coordinate records and records the mapping; a second
    applies it to the records that point at residues. The mapping is returned
    as well, so that a script which reads a record this one leaves stale can
    translate a residue back to the label it was deposited under.
    """
    mapping: dict[tuple[str, str], int] = {}   # (chain, old label) -> new number
    order: list[tuple[str, int, str, int]] = []  # chain, old number, old iCode, new
    numbering: dict[str, int] = {}
    current: dict[str, str] = {}
    residues = inserted = 0

    for line in text.splitlines():
        if line[:6] == "MODEL ":
            numbering.clear()
            current.clear()
            continue
        if line[:6] not in COORDINATES or len(line) < 27:
            continue
        chain, label = line[21], line[22:27]
        if current.get(chain) != label:
            numbering[chain] = numbering.get(chain, 0) + 1
            current[chain] = label
            mapping[(chain, label.strip())] = numbering[chain]
            order.append((chain, int(line[22:26]), line[26], numbering[chain]))
            residues += 1
            if label[-1] != " ":
                inserted += 1

    out: list[str] = []
    remapped = stale = 0
    for line in text.splitlines(keepends=True):
        record, body = line[:6], line.rstrip("\r\n")
        if record in COORDINATES and len(body) >= 27:
            new = mapping[(line[21], line[22:27].strip())]
            out.append(f"{line[:22]}{new:>4} {line[27:]}")
        elif record in POINTERS and len(body) >= 23:
            new = mapping.get((line[16], line[18:23].strip()))
            if new is None:
                stale += 1
                out.append(line)
            else:
                remapped += 1
                out.append(f"{line[:18]}{new:>4} {line[23:]}")
        else:
            out.append(line)

    return "".join(out), {"residues": residues, "inserted": inserted,
                          "pointers_remapped": remapped,
                          "pointers_stale": stale}, order


def count_insertion_codes(text: str) -> int:
    seen = set()
    for line in text.splitlines():
        if line[:6] in ("ATOM  ", "HETATM") and len(line) >= 27 and line[26] != " ":
            seen.add((line[21], line[22:27]))
    return len(seen)


def main() -> int:
    if not SOURCE.is_dir():
        raise SystemExit(f"{SOURCE} is missing. Run scripts/build_holdout.py first.")
    TARGET.mkdir(parents=True, exist_ok=True)

    rows: list[dict] = []
    map_rows: list[dict] = []
    changed = total_inserted = total_remapped = total_stale = 0
    files = sorted(p for p in SOURCE.glob("*.pdb") if not p.name.startswith("._"))
    for path in files:
        text = path.read_text(encoding="latin-1")
        before = count_insertion_codes(text)
        if before == 0:
            # Nothing for PRODIGY to delete here, so leave the file exactly as
            # it is. Renumbering it anyway would change residue labels for no
            # reason and put the result at risk for no gain.
            (TARGET / path.name).write_bytes(path.read_bytes())
            rows.append({"code": path.stem, "rewritten": "no", "residues": "",
                         "insertion_codes_before": 0, "insertion_codes_after": 0,
                         "pointers_remapped": "", "pointers_stale": ""})
            continue
        rewritten, what, order = renumber(text)
        after = count_insertion_codes(rewritten)
        if after != 0:
            raise SystemExit(f"{path.name}: {after} insertion codes survived the rewrite")
        (TARGET / path.name).write_text(rewritten, encoding="latin-1", newline="")
        seen: set[tuple[str, int]] = set()
        for chain, old, icode, new in order:
            if (chain, new) in seen:
                # A later MODEL repeats the numbering of the first one, because
                # the counter restarts at every MODEL record. One row is enough.
                continue
            seen.add((chain, new))
            map_rows.append({"code": path.stem, "chain": chain,
                             "old_resseq": old, "old_icode": icode.strip(),
                             "new_resseq": new})
        rows.append({"code": path.stem, "rewritten": "yes",
                     "residues": what["residues"],
                     "insertion_codes_before": before, "insertion_codes_after": after,
                     "pointers_remapped": what["pointers_remapped"],
                     "pointers_stale": what["pointers_stale"]})
        changed += 1
        total_inserted += before
        total_remapped += what["pointers_remapped"]
        total_stale += what["pointers_stale"]

    LOG.parent.mkdir(exist_ok=True)
    with LOG.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    with MAP.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["code", "chain", "old_resseq",
                                                    "old_icode", "new_resseq"])
        writer.writeheader()
        writer.writerows(map_rows)

    print(f"{len(files)} structures read from {SOURCE.relative_to(ROOT)}")
    print(f"{changed} carried insertion codes and were rewritten, "
          f"{total_inserted} such residues in all")
    print(f"{len(files) - changed} carried none and were copied unchanged")
    print(f"MODRES and SEQADV lines remapped: {total_remapped}; "
          f"left stale because they name a residue with no coordinates: {total_stale}")
    print(f"written to {TARGET.relative_to(ROOT)}; none of them now carries one")
    print(f"mapping for the rewritten files: {MAP.relative_to(ROOT)}, "
          f"{len(map_rows)} residues")
    print(f"log: {LOG.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
