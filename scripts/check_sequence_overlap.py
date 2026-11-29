"""Which hold-out complexes are, by sequence, the same complex as a benchmark one?

Section 3.1 of PREREGISTRATION.md excludes the 144-entry Kastritis benchmark by
PDB code. A PDB code is a structure, not a complex: the same pair of proteins is
often deposited many times, as point mutants, other crystal forms or
re-refinements, and each such structure can reach the pool as "wild type"
relative to its own sequence. Such entries pass the code-based exclusion while
being, for the model, almost exactly what it was built on.

This script measures that. For every hold-out complex and every benchmark
complex it asks whether both sides match: some chain of the hold-out ligand is
found in one benchmark partner, and some chain of the hold-out receptor in the
other, each at or above a sequence-identity threshold. Identity is the number
of identical aligned positions in a local alignment divided by the length of
the hold-out chain, so it reads as "how much of this chain the benchmark
partner reproduces".

The two kinds of benchmark complex are kept apart in the output:
- the 81 the model was fitted on, from the authors' archive, whose files carry
  exactly the two partners as chains A and B;
- the other 63 entries (62 codes), downloaded from RCSB, with each side taken
  from the chain labels in the benchmark table. Where a labelled chain is not
  in the file the entry is reported and left unchecked, not guessed.

It is a diagnostic for DECISION 14. It removes nothing, and it uses no affinity
and no prediction.

Caveat for antibodies: two different antibodies built on the same framework
can share well over 90% of their sequence, so a match on the antibody side does
not by itself mean the same antibody.

Usage:
    .venv/Scripts/python scripts/check_sequence_overlap.py
"""

from __future__ import annotations

import csv
import sys
import urllib.error
import urllib.request
from collections import Counter
from pathlib import Path

from Bio.Align import PairwiseAligner
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa
from Bio.SeqUtils import seq1

ROOT = Path(__file__).resolve().parent.parent
BENCHMARK = ROOT / "data" / "raw" / "kastritis2011_benchmark.tsv"
TRAINING = ROOT / "data" / "structures" / "PRODIGYdataset"
BENCHMARK_STRUCTURES = ROOT / "data" / "structures" / "benchmark"
HOLDOUT = ROOT / "data" / "structures" / "holdout"
TYPES = ROOT / "data" / "complex_types.csv"
OUT = ROOT / "results" / "sequence_overlap.csv"

RCSB = "https://files.rcsb.org/download/{code}.pdb"
THRESHOLDS = (0.9, 0.7, 0.5)
MIN_CHAIN_LENGTH = 10

parser = PDBParser(QUIET=True)

aligner = PairwiseAligner()
aligner.mode = "local"
aligner.match_score = 1
aligner.mismatch_score = -1
aligner.open_gap_score = -2
aligner.extend_gap_score = -0.5


def all_chain_sequences(path: Path) -> dict[str, str]:
    """One-letter sequence of the standard residues of every chain, first model."""
    # latin-1 because a few archive files carry stray non-UTF-8 bytes in headers.
    with path.open(encoding="latin-1") as fh:
        model = next(iter(parser.get_structure(path.stem, fh)))
    return {chain.id: "".join(seq1(r.get_resname()) for r in chain
                              if r.id[0] == " " and is_aa(r, standard=True))
            for chain in model}


def chain_sequences(path: Path, wanted: set[str] | None = None) -> dict[str, str]:
    """As above, keeping only chains long enough to align meaningfully."""
    return {c: s for c, s in all_chain_sequences(path).items()
            if (wanted is None or c in wanted) and len(s) >= MIN_CHAIN_LENGTH}


def kmers(seq: str, k: int = 3) -> set[str]:
    return {seq[i:i + k] for i in range(len(seq) - k + 1)}


def identity(query: str, target: str) -> float:
    """Identical aligned positions over the length of the query."""
    alignment = aligner.align(query, target)[0]
    same = 0
    for (qs, qe), (ts, te) in zip(*alignment.aligned):
        same += sum(query[i] == target[j] for i, j in zip(range(qs, qe), range(ts, te)))
    return same / len(query)


def side_identity(queries: list[str], targets: list[tuple[str, set[str]]]) -> float:
    """Best identity of any hold-out chain on this side to any chain of the target side."""
    best = 0.0
    for query in queries:
        query_kmers = kmers(query)
        for target, target_kmers in targets:
            # Skip the alignment when the two share almost no three-letter
            # words. At 50% identity roughly one word in eight is still shared
            # (0.5 cubed, more where identities cluster), so a 5% floor keeps
            # the pairs that could reach the lowest threshold.
            if len(query_kmers & target_kmers) < 0.05 * len(query_kmers):
                continue
            best = max(best, identity(query, target))
    return best


def download(code: str) -> Path:
    """A benchmark structure from RCSB, fetched once and cached."""
    BENCHMARK_STRUCTURES.mkdir(parents=True, exist_ok=True)
    path = BENCHMARK_STRUCTURES / f"{code}.pdb"
    if path.exists() and path.stat().st_size > 0:
        return path
    request = urllib.request.Request(RCSB.format(code=code),
                                     headers={"User-Agent": "binding-energy-audit"})
    try:
        with urllib.request.urlopen(request, timeout=120) as response:
            data = response.read()
    except (urllib.error.URLError, OSError) as exc:
        sys.exit(f"{code}: download failed ({exc}); re-run when the network is back")
    path.write_bytes(data)
    return path


def with_kmers(seqs: list[str]) -> list[tuple[str, set[str]]]:
    return [(s, kmers(s)) for s in seqs]


def load_references() -> tuple[dict[str, dict], list[str]]:
    """Benchmark complex -> its two sides, each a list of (sequence, k-mers).

    Returns the references and the benchmark entries that could not be read.
    """
    with BENCHMARK.open(newline="", encoding="utf-8") as fh:
        benchmark = list(csv.DictReader(fh, delimiter="\t"))
    training_codes = set()
    references, unchecked, short = {}, [], []

    # The 81: the authors' archive renamed each complex to chains A and B.
    for path in sorted(TRAINING.glob("*.pdb")):
        if path.name.startswith("._"):          # macOS metadata files in the archive
            continue
        seqs = chain_sequences(path)
        if set(seqs) != {"A", "B"}:
            sys.exit(f"{path.name}: expected chains A and B, found {sorted(seqs)}")
        code = path.stem.upper()
        training_codes.add(code)
        references[code] = {"set": "training",
                            "sides": (with_kmers([seqs["A"]]), with_kmers([seqs["B"]]))}

    # The rest of the benchmark: sides from the table's labels, e.g. 1AHW_AB:C.
    for row in benchmark:
        code = row["pdb"].strip().upper()
        if code in training_codes:
            continue
        label = row["complex"].strip()
        left, right = label.split("_", 1)[1].split(":")
        everything = all_chain_sequences(download(code))
        missing = [c for c in left + right if c not in everything]
        if missing:
            unchecked.append(f"{label} (chains {''.join(missing)} not in the file)")
            continue
        # A labelled chain too short to align (a few-residue peptide) is left
        # out of its side; the side is compared on its other chains.
        seqs = {c: s for c, s in everything.items() if len(s) >= MIN_CHAIN_LENGTH}
        short += [f"{label} chain {c} ({len(everything[c])} residues)"
                  for c in left + right if c not in seqs]
        sides = ([seqs[c] for c in left if c in seqs], [seqs[c] for c in right if c in seqs])
        if not sides[0] or not sides[1]:
            unchecked.append(f"{label} (a side has no chain of {MIN_CHAIN_LENGTH}+ residues)")
            continue
        references[label] = {"set": "other benchmark",
                             "sides": (with_kmers(sides[0]), with_kmers(sides[1]))}
    for entry in short:
        print(f"  left out of its side, under {MIN_CHAIN_LENGTH} residues: {entry}")
    return references, unchecked


def main() -> int:
    references, unchecked = load_references()
    sets = Counter(r["set"] for r in references.values())
    print(f"benchmark complexes compared: {sets['training']} training, "
          f"{sets['other benchmark']} other benchmark")
    if unchecked:
        print(f"benchmark entries left unchecked: {len(unchecked)}")
        for entry in unchecked:
            print(f"  {entry}")

    with TYPES.open(newline="", encoding="utf-8") as fh:
        holdout = list(csv.DictReader(fh))
    print(f"hold-out complexes: {len(holdout)}\n")

    rows = []
    for h in holdout:
        ligand, receptor = h["ligand"].split(","), h["receptor"].split(",")
        seqs = chain_sequences(HOLDOUT / f"{h['code']}.pdb", set(ligand + receptor))
        lig = [seqs[c] for c in ligand if c in seqs]
        rec = [seqs[c] for c in receptor if c in seqs]
        row = {"code": h["code"], "complex_type": h["complex_type"]}
        for which in ("training", "other benchmark"):
            best_score, best_ref = 0.0, ""
            for name, ref in references.items():
                if ref["set"] != which:
                    continue
                one, two = ref["sides"]
                # Either orientation: the hold-out ligand may match either side.
                score = max(min(side_identity(lig, one), side_identity(rec, two)),
                            min(side_identity(lig, two), side_identity(rec, one)))
                if score > best_score:
                    best_score, best_ref = score, name
            key = "training" if which == "training" else "other_benchmark"
            row[f"best_{key}_match"] = best_ref
            row[f"identity_{key}"] = round(best_score, 3)
        row["identity_any"] = max(row["identity_training"], row["identity_other_benchmark"])
        rows.append(row)

    OUT.parent.mkdir(exist_ok=True)
    with OUT.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    types = sorted(Counter(r["complex_type"] for r in rows))
    totals = Counter(r["complex_type"] for r in rows)
    for column, title in (("identity_training", "the 81 training complexes"),
                          ("identity_any", "any of the 144 benchmark entries")):
        print(f"hold-out complexes matching {title} on both sides")
        print(f"  {'identity':<10}" + "".join(f"{t:>10}" for t in types) + f"{'all':>8}")
        for threshold in THRESHOLDS:
            hit = Counter(r["complex_type"] for r in rows if r[column] >= threshold)
            print(f"  >= {threshold:<7}" + "".join(f"{hit[t]:>10}" for t in types)
                  + f"{sum(hit.values()):>8}")
        print(f"  {'of':<10}" + "".join(f"{totals[t]:>10}" for t in types)
              + f"{len(rows):>8}\n")

    top = THRESHOLDS[0]
    for key, title in (("training", "training complexes"),
                       ("other_benchmark", "other benchmark entries")):
        counts = Counter(r[f"best_{key}_match"] for r in rows if r[f"identity_{key}"] >= top)
        print(f"{title} matched at >= {top}:")
        print("  " + (", ".join(f"{c} {n}" for c, n in counts.most_common()) or "none"))
    print(f"\ntable: {OUT.relative_to(ROOT)}")
    print("Diagnostic only: nothing is removed, and no affinity or prediction is used.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
