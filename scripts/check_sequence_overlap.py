"""DECISION 14: remove hold-out complexes that are benchmark complexes by sequence.

Section 3.1 of PREREGISTRATION.md excludes the 144-entry Kastritis benchmark by
PDB code. A PDB code is a structure, not a complex: the same pair of proteins is
often deposited many times, as point mutants, other crystal forms or
re-refinements, and each such structure can reach the pool as "wild type"
relative to its own sequence. Such entries pass the code-based exclusion while
being, for the model, almost exactly what it was built on.

For every hold-out complex and every benchmark complex this script asks whether
both sides match: some chain of the hold-out ligand is found in one benchmark
partner, and some chain of the hold-out receptor in the other, each at or above
a sequence-identity threshold. Identity is the number of identical aligned
positions in a local alignment divided by the length of the hold-out chain, so
it reads as "how much of this chain the benchmark partner reproduces".

It then applies DECISION 14 as the author settled it:
- a complex matching any of the 144 entries on both sides at 90% or more is
  removed. The removed complexes are listed with their match, and the removal
  is written into the hold-out filter log;
- the complexes that remain are grouped by the same rule applied hold-out
  against hold-out, with single linkage (a complex joins a group if it
  matches any member). Every bootstrap and cross-validation split later draws
  whole groups, so near-copies are not counted as independent complexes.
  Identity is divided by the query chain's length, so it is not symmetric:
  a short chain can sit wholly inside a longer one. Two hold-out complexes are
  therefore compared in both directions and grouped if either reaches the
  threshold. (Until 2026-12-05 only one direction was tested, which left four
  antibody pairs that match at 95% or more in separate groups.)

It runs after classify_complex_type.py, because the tables are split by complex
type. It uses no affinity and no prediction.

The two kinds of benchmark complex are kept apart in the output:
- the 81 the model was fitted on, from the authors' archive, whose files carry
  exactly the two partners as chains A and B;
- the other 63 entries (62 codes), downloaded from RCSB, with each side taken
  from the chain labels in the benchmark table. Where a labelled chain is not
  in the file the entry is reported and left unchecked, not guessed.

Caveats. Identity is taken over whole chains, and a Fab chain carries a constant
domain and a framework shared by many antibodies, so two different antibodies
can match at over 90%: for antibodies the rule errs towards removing too much.
Chains under 10 residues are left out, so the peptide of a pMHC is invisible,
and TCRs share constant domains: the TCR-pMHC groups are probably larger than
the true groups of variants, which makes intervals wider, not narrower.

Usage:
    .venv/Scripts/python scripts/check_sequence_overlap.py
"""

from __future__ import annotations

import csv
import sys
import urllib.error
import urllib.request
from collections import Counter, defaultdict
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
HOLDOUT_TABLE = ROOT / "results" / "holdout.csv"
FILTER_LOG = ROOT / "results" / "holdout_filter_log.csv"
OUT = ROOT / "results" / "sequence_overlap.csv"
REMOVED = ROOT / "results" / "benchmark_near_copies.csv"
ANALYSIS_SET = ROOT / "results" / "holdout_analysis_set.csv"

RCSB = "https://files.rcsb.org/download/{code}.pdb"
THRESHOLDS = (0.9, 0.7, 0.5)
MIN_CHAIN_LENGTH = 10
# DECISION 14a: grouping compares chains down to 5 residues, so that a pMHC
# peptide takes part. The benchmark comparison above keeps the 10-residue floor,
# because lowering it there could change which complexes leave the hold-out.
CLUSTER_MIN_CHAIN_LENGTH = 5

# DECISION 14: both sides at 90% or more, against all 144 benchmark entries,
# the same threshold for every complex type. The same rule groups the rest.
REMOVE_AT = 0.9
CLUSTER_AT = 0.9
LOG_LABEL = "benchmark complex by sequence, both sides >= 90% (DECISION 14)"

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


def side_every(queries: list[str], targets: list[tuple[str, set[str]]]) -> float:
    """Weakest match among the query chains (DECISION 14a).

    `side_identity` above asks whether *some* chain of the side is found on the
    other side, which for a pMHC complex is answered by the shared MHC heavy
    chain alone. This asks whether *every* chain is found, so the peptide has to
    match as well. Used for grouping only; the benchmark comparison still uses
    `side_identity`.
    """
    if not queries:
        return 0.0
    return min(side_identity([query], targets) for query in queries)


def complex_identity_every(lig: list[str], rec: list[str], sides) -> float:
    """`complex_identity` with `side_every` in place of `side_identity`."""
    one, two = sides
    return max(min(side_every(lig, one), side_every(rec, two)),
               min(side_every(lig, two), side_every(rec, one)))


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


def complex_identity(lig: list[str], rec: list[str], sides) -> float:
    """Both-sides identity of a hold-out complex to a complex given as two sides.

    Either orientation: the hold-out ligand may match either side. The weaker
    of the two sides decides, so both must match.
    """
    one, two = sides
    return max(min(side_identity(lig, one), side_identity(rec, two)),
               min(side_identity(lig, two), side_identity(rec, one)))


def group_near_copies(sides: dict[str, tuple[list[str], list[str]]]) -> dict[str, str]:
    """Code -> its group, by single linkage at CLUSTER_AT on both sides.

    Each pair is tested both ways round, a against b and b against a, because
    identity is measured over the query's length; the pair is linked if either
    reaches CLUSTER_AT. A group is named after its alphabetically first member.
    Pairs already in the same group are not aligned again, which keeps this to
    a few minutes.

    Since `DECISION 14a` a side counts as matched only when every one of its
    chains is matched, and the sides passed in are built with the lower chain
    floor, so a pMHC peptide takes part.
    """
    parent = {code: code for code in sides}

    def root(code: str) -> str:
        while parent[code] != code:
            code = parent[code]
        return code

    codes = sorted(sides)
    as_targets = {c: (with_kmers(sides[c][0]), with_kmers(sides[c][1])) for c in codes}
    for i, a in enumerate(codes):
        for b in codes[i + 1:]:
            if root(a) == root(b):
                continue
            a_in_b = complex_identity_every(sides[a][0], sides[a][1], as_targets[b])
            b_in_a = complex_identity_every(sides[b][0], sides[b][1], as_targets[a])
            if max(a_in_b, b_in_a) >= CLUSTER_AT:
                ra, rb = root(a), root(b)
                parent[max(ra, rb)] = min(ra, rb)     # the first code names the group
    return {code: root(code) for code in codes}


def write_log_line(rows_removed: int, codes_removed: int) -> None:
    """Add this filter's line to the build's filter log, replacing an older one."""
    with FILTER_LOG.open(newline="", encoding="utf-8") as fh:
        log = list(csv.reader(fh))
    header, lines = log[0], [r for r in log[1:] if r[0] != LOG_LABEL]
    with FILTER_LOG.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(header)
        writer.writerows(lines + [[LOG_LABEL, rows_removed, codes_removed]])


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

    rows, sides, cluster_sides, best_any = [], {}, {}, {}
    for h in holdout:
        ligand, receptor = h["ligand"].split(","), h["receptor"].split(",")
        path = HOLDOUT / f"{h['code']}.pdb"
        seqs = chain_sequences(path, set(ligand + receptor))
        lig = [seqs[c] for c in ligand if c in seqs]
        rec = [seqs[c] for c in receptor if c in seqs]
        sides[h["code"]] = (lig, rec)
        # DECISION 14a: grouping sees the shorter chains as well. The benchmark
        # comparison below keeps `sides`, so what it removes cannot change.
        every = {c: s for c, s in all_chain_sequences(path).items()
                 if c in set(ligand + receptor) and len(s) >= CLUSTER_MIN_CHAIN_LENGTH}
        cluster_sides[h["code"]] = ([every[c] for c in ligand if c in every],
                                    [every[c] for c in receptor if c in every])
        row = {"code": h["code"], "complex_type": h["complex_type"]}
        best = {}
        for which in ("training", "other benchmark"):
            best_score, best_ref = 0.0, ""
            for name, ref in references.items():
                if ref["set"] != which:
                    continue
                score = complex_identity(lig, rec, ref["sides"])
                if score > best_score:
                    best_score, best_ref = score, name
            best[which] = (best_score, best_ref)
            key = "training" if which == "training" else "other_benchmark"
            row[f"best_{key}_match"] = best_ref
            row[f"identity_{key}"] = round(best_score, 3)
        row["identity_any"] = max(row["identity_training"], row["identity_other_benchmark"])
        # The decision uses the unrounded identity, so rounding cannot move a
        # complex across the threshold.
        best_any[h["code"]] = max(best.values())
        row["removed_decision_14"] = "yes" if best_any[h["code"]][0] >= REMOVE_AT else "no"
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

    # --- DECISION 14, part 1: remove the near-copies and list them.
    removed = [r for r in rows if r["removed_decision_14"] == "yes"]
    with REMOVED.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["code", "complex_type", "matches", "benchmark_set", "identity"])
        for r in removed:
            score, name = best_any[r["code"]]
            writer.writerow([r["code"], r["complex_type"], name,
                             references[name]["set"], round(score, 3)])
    # Each hold-out entry stands for n_rows rows of the pool, as in the build log.
    with HOLDOUT_TABLE.open(newline="", encoding="utf-8") as fh:
        n_rows = {r["code"]: int(r["n_rows"]) for r in csv.DictReader(fh)}
    write_log_line(sum(n_rows[r["code"]] for r in removed), len(removed))
    kept = [r for r in rows if r["removed_decision_14"] == "no"]
    left = Counter(r["complex_type"] for r in kept)
    print(f"\nDECISION 14: removed {len(removed)} at >= {REMOVE_AT:.0%} against all "
          f"144 entries; left " + ", ".join(f"{t} {left[t]}" for t in types)
          + f", {len(kept)} in all")

    # --- DECISION 14, part 2: group what is left, for resampling by group.
    print("grouping the rest, hold-out against hold-out (a few minutes)...")
    group = group_near_copies({r["code"]: cluster_sides[r["code"]] for r in kept})
    size = Counter(group.values())
    with ANALYSIS_SET.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["code", "complex_type", "cluster", "cluster_size"])
        for r in kept:
            writer.writerow([r["code"], r["complex_type"], group[r["code"]],
                             size[group[r["code"]]]])
    types_in = defaultdict(set)
    for r in kept:
        types_in[group[r["code"]]].add(r["complex_type"])
    mixed = sorted(g for g, ts in types_in.items() if len(ts) > 1)
    if mixed:
        print(f"  groups spanning complex types: {', '.join(mixed)}")
    for t in types:
        groups = Counter(group[r["code"]] for r in kept if r["complex_type"] == t)
        sizes = sorted(groups.values(), reverse=True)
        print(f"  {t:<10} {sum(sizes):>4} complexes in {len(sizes):>4} groups, "
              f"{sizes.count(1)} alone; largest {sizes[:5]}")
        for g, n in groups.most_common(3):
            if n > 1:
                print(f"    {g}: {n}")

    print(f"\ntables: {OUT.relative_to(ROOT)}, {REMOVED.relative_to(ROOT)}, "
          f"{ANALYSIS_SET.relative_to(ROOT)}")
    print(f"filter log line added to {FILTER_LOG.relative_to(ROOT)}")
    print("No affinity or prediction is used.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
