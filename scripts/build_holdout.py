"""Assemble the hold-out and run PRODIGY over it.

Applies the filters fixed in PREREGISTRATION.md section 3.2, collapses duplicate
rows per DECISION 12a, downloads each structure, records what PRODIGY-CRYSTAL
says without filtering on it (DECISION 12), and predicts with PRODIGY.

It writes a table and a filter log. It computes no metric: assembling the
hold-out and measuring performance on it are kept apart so the filter counts can
be read before any result is seen.

Every run starts from scratch. An earlier version resumed from the previous
table, which silently kept rows computed by older code or for complexes no
longer selected. Downloaded structures are cached, so a full run costs only
the PRODIGY time.

Usage:
    .venv/Scripts/python scripts/build_holdout.py [--limit N]
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import re
import subprocess
import sys
import urllib.error
import urllib.request
from pathlib import Path

import pandas as pd
from Bio.PDB import NeighborSearch, PDBParser
from Bio.PDB.Polypeptide import is_aa

ROOT = Path(__file__).resolve().parent.parent
POOL = ROOT / "data" / "raw" / "PPB-Affinity.xlsx"
EXCLUSION = ROOT / "data" / "kastritis2011_exclusion_set.txt"
TCR_MAPPING = ROOT / "data" / "tcr_chain_mapping.csv"
SABDAB = ROOT / "data" / "raw" / "sabdab2" / "sabdab_summary_all.csv"
LOOKUP = ROOT / "data" / "other_method_lookup.csv"
PAPER_CHECK = ROOT / "data" / "primary_paper_check.csv"
DEPOSITED = ROOT / "data" / "structures" / "holdout"
RENUMBERED = ROOT / "data" / "structures" / "holdout_renumbered"
# DECISION 20: the renumbered structures are the primary input, because the 81
# training structures are renumbered too and PRODIGY silently deletes residues
# carrying an insertion code. --structures deposited reproduces the figures as
# they were first reported, which is how a reader runs the tool on a PDB file.
STRUCTURES = RENUMBERED
# Copies holding only the two partners of each complex; see selected_chains().
SELECTED = ROOT / "data" / "structures" / "holdout_selected"
RESULTS = ROOT / "results"
TABLE = RESULTS / "holdout.csv"
LOG = RESULTS / "holdout_filter_log.csv"
# The as-deposited run of `DECISION 20` writes beside the primary one, so that
# neither overwrites the other and both can be compared afterwards.
TABLE_DEPOSITED = RESULTS / "holdout_as_deposited.csv"
LOG_DEPOSITED = RESULTS / "holdout_filter_log_as_deposited.csv"

# PREREGISTRATION.md: DECISION 1 and 1a fix the methods, DECISION 3 the
# resolution, DECISION 12a the unit and the spread limit.
RELIABLE_METHODS = {"SPR", "ITC", "SP"}
RESOLUTION_LIMIT = 3.0
MIN_RESIDUES_PER_SIDE = 30
MAX_KD_SPREAD = 10.0
# PRODIGY defines a contact at this distance, and DECISION 13 reuses it: a
# modified residue nearer than this to the other side would have counted as a
# contact had it been standard.
CONTACT_CUTOFF_ANGSTROM = 5.5

# dG = RT ln(KD), with T the temperature at which KD was measured. That is the
# convention of the Kastritis 2011 benchmark the training set comes from, which
# also takes 25 C where the source does not state one. PPB-Affinity records
# temperature in three forms: a number in kelvin (reported), "298(assumed)"
# (carried over from SKEMPI, which writes it where the paper gave none), and
# empty. The last two both mean "not reported" and both get 25 C.
GAS_CONSTANT = 1.987204e-3          # kcal / (mol K)
DEFAULT_TEMPERATURE = 298.15        # K, 25 C
# Anything outside this range is a unit or transcription error, not a
# measurement, and stops the build rather than being silently used.
PLAUSIBLE_TEMPERATURE = (270.0, 345.0)

RCSB = "https://files.rcsb.org/download/{code}.pdb"

# The nine PRODIGY outputs, in the order the reproduction check uses. They are
# kept because they are FS1 in Part B and because the contact count is the
# first sanity check on a chain selection.
PRODIGY_FEATURES = {
    "ics_total": r"No\. of intermolecular contacts:\s*([\d.]+)",
    "ics_charged_charged": r"No\. of charged-charged contacts:\s*([\d.]+)",
    "ics_charged_polar": r"No\. of charged-polar contacts:\s*([\d.]+)",
    "ics_charged_apolar": r"No\. of charged-apolar contacts:\s*([\d.]+)",
    "ics_polar_polar": r"No\. of polar-polar contacts:\s*([\d.]+)",
    "ics_apolar_polar": r"No\. of apolar-polar contacts:\s*([\d.]+)",
    "ics_apolar_apolar": r"No\. of apolar-apolar contacts:\s*([\d.]+)",
    "nis_polar": r"Percentage of [Pp]olar NIS residues:\s*([\d.]+)",
    "nis_apolar": r"Percentage of apolar NIS residues:\s*([\d.]+)",
    "nis_charged": r"Percentage of charged NIS residues:\s*([\d.]+)",
}

FIELDS = [
    "code", "ligand", "receptor", "source", "sources", "method", "methods",
    "resolution", "structure_method",
    "kd_m", "kd_spread", "n_rows", "temperature_k", "temperature_status",
    "dg_exp", "dg_pred", *PRODIGY_FEATURES,
    "chains_in_file", "ligand_residues", "receptor_residues",
    "modified_residues", "modified_at_interface", "modified_names",
    "interface_class", "p_bio", "chain_note", "outcome", "detail",
]


def chain_list(value: str) -> list[str]:
    return [c.strip() for c in str(value).split(",") if c.strip()]


def read_temperature(value) -> tuple[float, str]:
    """Kelvin, and whether the source reported it."""
    if pd.isna(value):
        return DEFAULT_TEMPERATURE, "not reported"
    text = str(value).strip()
    match = re.fullmatch(r"(\d+(?:\.\d+)?)\s*(\(assumed\))?", text)
    if not match:
        sys.exit(f"unreadable temperature {text!r}; fix the parser, do not guess")
    if match.group(2):
        return DEFAULT_TEMPERATURE, "not reported"
    kelvin = float(match.group(1))
    low, high = PLAUSIBLE_TEMPERATURE
    if not low <= kelvin <= high:
        sys.exit(f"temperature {kelvin} K is outside {PLAUSIBLE_TEMPERATURE}")
    return kelvin, "reported"


def dg_from_kd(kd: float, kelvin: float) -> float:
    return GAS_CONSTANT * kelvin * math.log(kd)


def joined(values) -> str:
    return ";".join(sorted({str(v) for v in values if pd.notna(v)}))


def read_experiment_type(path: Path) -> str:
    """The EXPDTA record of a PDB header, for example "X-RAY DIFFRACTION".

    Part C keeps X-ray structures only (DECISION 3), and it reads that from the
    Structure Method column. For a few complexes the source leaves the column
    blank, and a blank must not be taken to mean "not X-ray": the structure file
    states the method itself, so the blank is filled from it. Stops at the
    first coordinate line, because EXPDTA sits in the header above it.
    """
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(("ATOM", "HETATM")):
                break
            if line.startswith("EXPDTA"):
                return line[6:].strip()
    return ""


def selected_chains(text: str, chains: set[str]) -> str:
    """The coordinate lines of the chosen chains, first model only.

    PRODIGY computes %NIS over every residue in the file it is given, not only
    over the chains in --selection: in prodigy-prot 2.5.1, cli.py parses the
    structure without the selection, and the solvent accessibility is computed
    on the whole model (modules/prodigy.py). The training archive holds only the
    two partners of each complex, so a hold-out file that also carries other
    copies or other molecules would be scored on a different surface. Cutting
    each file down to the selected chains scores both sets the same way.
    """
    kept = []
    for line in text.splitlines():
        if line.startswith("ENDMDL"):
            break
        if line.startswith(("ATOM", "HETATM")) and line[21] in chains:
            kept.append(line)
    return "\n".join(kept + ["END"]) + "\n"


def write_selected(path: Path, chains: list[str]) -> Path:
    SELECTED.mkdir(parents=True, exist_ok=True)
    out = SELECTED / path.name
    out.write_text(selected_chains(path.read_text(encoding="latin-1"), set(chains)),
                   encoding="latin-1")
    return out


def load_lookup_primary() -> set[str]:
    """Codes whose "Other" method DECISION 1b assigns to the primary set."""
    with LOOKUP.open(newline="", encoding="utf-8") as fh:
        return {r["code"] for r in csv.DictReader(fh) if r["assignment"] == "primary"}


def load_paper_check_removals() -> set[str]:
    """Codes DECISION 1c removes after the cited paper was read.

    Rules 8 and 9 of DECISION 1b ask whether the paper measured the complex that
    was crystallized, and whether the method it used is on DECISION 1's list.
    DECISION 1c applies both to every complex of the primary group. The verdict
    for each, with the sentence it rests on, is in the table this reads.
    """
    with PAPER_CHECK.open(newline="", encoding="utf-8") as fh:
        return {r["code"] for r in csv.DictReader(fh) if r["verdict"] == "remove"}


def tool(name: str) -> Path:
    exe = Path(sys.executable).parent / (f"{name}.exe" if os.name == "nt" else name)
    if not exe.exists():
        sys.exit(f"{name} not found at {exe}. Run this with the venv interpreter.")
    return exe


def select_candidates(log: list[tuple[str, int, int]]) -> pd.DataFrame:
    """Metadata filters, in the order PREREGISTRATION.md section 3.2 lists them."""
    df = pd.read_excel(POOL, sheet_name="Sheet1")
    exclusion = {line.strip().upper()
                 for line in EXCLUSION.read_text(encoding="utf-8").splitlines()
                 if line.strip()}
    codes = (df["PDB"].astype("string")
             .str.extract(r"([0-9][A-Za-z0-9]{3})", expand=False).str.upper())
    method = df["Affinity Method"].astype("string").str.upper()
    resolution = pd.to_numeric(df["Resolution(Å)"], errors="coerce")
    # DECISION 1b: an "Other" row joins the primary set when the lookup in its
    # cited paper found a method on the training set's list.
    from_lookup = ((method == "OTHER") & codes.isin(load_lookup_primary())).fillna(False)
    df = df.assign(code=codes, resolution=resolution)
    df.loc[from_lookup, "Affinity Method"] = "Other (primary per DECISION 1b)"

    def step(label: str, mask: pd.Series, frame: pd.DataFrame) -> pd.DataFrame:
        kept = frame[mask.loc[frame.index]]
        log.append((label, len(frame) - len(kept), frame["code"].nunique() - kept["code"].nunique()))
        return kept

    # The first line records what the filters start from, in the same columns.
    log.append(("start: rows and codes in PPB-Affinity (not removed)",
                len(df), df["code"].nunique()))
    out = df
    out = step("wild type only", df["Mutations"].isna(), out)
    out = step("affinity method recorded",
               df["Affinity Method"].notna() & (method != "UNKNOWN"), out)
    out = step("method on the reliable list (DECISION 1, 1a, 1b)",
               method.isin(RELIABLE_METHODS).fillna(False) | from_lookup, out)
    out = step("paper check of the primary complexes (DECISION 1c)",
               ~codes.isin(load_paper_check_removals()).fillna(False), out)
    out = step("not in the Kastritis benchmark",
               ~codes.isin(exclusion).fillna(False), out)
    out = step(f"resolution <= {RESOLUTION_LIMIT} A (DECISION 3)",
               (resolution <= RESOLUTION_LIMIT).fillna(False), out)
    return out


def collapse(candidates: pd.DataFrame, log: list) -> pd.DataFrame:
    """DECISION 12a: one entry per PDB code, dG averaged, wide spreads dropped."""
    rows = []
    dropped_spread, dropped_no_kd = [], []
    for code, group in candidates.groupby("code"):
        group = group.assign(kd=pd.to_numeric(group["KD(M)"], errors="coerce"))
        group = group[group["kd"] > 0]
        if group.empty:
            dropped_no_kd.append((code, len(candidates[candidates["code"] == code])))
            continue
        kd = group["kd"]
        spread = float(kd.max() / kd.min())
        if spread > MAX_KD_SPREAD:
            dropped_spread.append((code, len(group)))
            continue
        # Each row's dG at its own measurement temperature, then the mean. The
        # mean of dG is the geometric mean of KD; dG is the additive scale.
        temps = [read_temperature(t) for t in group["Temperature(K)"]]
        dgs = [dg_from_kd(k, t) for k, (t, _) in zip(kd, temps)]
        # The chain pairing is taken from one row, chosen by a fixed rule so the
        # choice cannot depend on anything downstream. Rows of one code are the
        # same complex (DECISION 12a), so the pairing describes the same
        # interface whichever row supplies it.
        first = group.sort_values(["Ligand Chains", "Receptor Chains"]).iloc[0]
        rows.append({
            "code": code,
            "ligand": ",".join(chain_list(first["Ligand Chains"])),
            "receptor": ",".join(chain_list(first["Receptor Chains"])),
            "source": first["Source Data Set"],
            "sources": joined(group["Source Data Set"]),
            "method": first["Affinity Method"],
            "methods": joined(group["Affinity Method"]),
            "resolution": first["resolution"],
            "structure_method": joined(group["Structure Method"]),
            # Geometric mean, the KD that matches dg_exp at 25 C. An arithmetic
            # mean would let one weak row dominate (DECISION 12a).
            "kd_m": float(math.exp(sum(math.log(k) for k in kd) / len(kd))),
            "kd_spread": round(spread, 3),
            "n_rows": len(group),
            "temperature_k": round(sum(t for t, _ in temps) / len(temps), 2),
            "temperature_status": joined(s for _, s in temps),
            "dg_exp": round(sum(dgs) / len(dgs), 3),
        })
    log.append(("no usable KD (DECISION 12a)",
                sum(n for _, n in dropped_no_kd), len(dropped_no_kd)))
    log.append((f"KD spread over {MAX_KD_SPREAD}x within a code (DECISION 12a)",
                sum(n for _, n in dropped_spread), len(dropped_spread)))
    # Rows beyond the first of each code that survived: copies, not complexes.
    kept_rows = sum(r["n_rows"] for r in rows)
    log.append(("collapsed to one entry per code (DECISION 12a)",
                kept_rows - len(rows), 0))
    return pd.DataFrame(rows)


def download(code: str) -> Path:
    """The structure file, fetched once and cached.

    A failed download stops the build. It is not a filter, and logging it as a
    dropped complex would shrink the hold-out for a reason that has nothing to
    do with the complex.

    The file is cached in data/structures/holdout, the deposited copy, and the
    caller decides which copy to score.
    """
    # Always the deposited folder, whichever copy is being scored. Fetching
    # into the renumbered folder would put a file carrying insertion codes
    # under a name that promises none, and nothing afterwards would notice.
    DEPOSITED.mkdir(parents=True, exist_ok=True)
    path = DEPOSITED / f"{code}.pdb"
    if path.exists() and path.stat().st_size > 0:
        return path
    try:
        request = urllib.request.Request(
            RCSB.format(code=code), headers={"User-Agent": "binding-energy-audit"})
        with urllib.request.urlopen(request, timeout=120) as response:
            data = response.read()
    except (urllib.error.URLError, OSError) as exc:
        sys.exit(f"{code}: download failed ({exc}); re-run when the network is back")
    path.write_bytes(data)
    return path


def is_modified_residue(residue) -> bool:
    """A hetero group carrying a peptide backbone, so a modified amino acid.

    Testing for an atom named CA is not enough: a calcium ion is a hetero group
    whose single atom is also named CA. Requiring N, CA and C together
    distinguishes a residue from an ion or a ligand.
    """
    return (residue.id[0].startswith("H_")
            and all(atom in residue for atom in ("N", "CA", "C")))


def load_scfv_chains() -> dict[str, set[str]]:
    """PDB code -> physical chains that SAbDab2 says carry both VH and VL.

    SAbDab2 names the two domains of one chain by the chain identifier plus a
    digit (B1, B2). A chain whose heavy and light domains map to the same
    physical identifier is an scFv chain.
    """
    if not SABDAB.exists():
        sys.exit(f"{SABDAB} is missing. Run scripts/download_data.py first.")
    table = pd.read_csv(SABDAB, dtype=str, keep_default_na=False)
    out: dict[str, set[str]] = {}
    for code, h, l in zip(table["PDB"], table["Hchain"], table["Lchain"]):
        if len(h) == 2 and len(l) == 2 and h[1].isdigit() and l[1].isdigit() \
                and h[0] == l[0]:
            out.setdefault(code[-4:].upper(), set()).add(h[0])
    return out


def read_scfv_sides(code: str, ligand: list[str], receptor: list[str],
                    present: set[str], scfv: dict[str, set[str]]
                    ) -> tuple[list[str], list[str]] | None:
    """Drop annotated chains that are really the second domain of an scFv.

    Applies only to a side whose absent chains sit beside a present chain that
    SAbDab2 lists as an scFv chain; anything else is left absent, and the
    complex is dropped as before.
    """
    chains = scfv.get(code, set())
    sides = []
    for side in (ligand, receptor):
        missing = [c for c in side if c not in present]
        kept = [c for c in side if c in present]
        if missing and not (set(kept) & chains):
            return None
        sides.append(kept)
    return sides[0], sides[1]


def inspect(path: Path, ligand: list[str], receptor: list[str]) -> dict:
    model = next(iter(PDBParser(QUIET=True).get_structure(path.stem, path)))
    present = {chain.id for chain in model}
    wanted = ligand + receptor

    counts, modified, modified_names = {}, 0, []
    for chain_id in wanted:
        if chain_id not in present:
            continue
        standard = 0
        for residue in model[chain_id]:
            if residue.id[0] == " ":
                if is_aa(residue, standard=True):
                    standard += 1
            elif is_modified_residue(residue):
                modified += 1
                modified_names.append(residue.get_resname())
        counts[chain_id] = standard

    # DECISION 13: only a modified residue within PRODIGY's own contact cut-off
    # of the other side can change the contact count, so only those disqualify.
    # The other side is its amino acids, standard or modified: those are what a
    # contact can be made with. Water, ions and ligands are not.
    def amino_acid(residue) -> bool:
        return (residue.id[0] == " " and is_aa(residue, standard=True)) \
            or is_modified_residue(residue)

    at_interface = 0
    sides = {side: [atom for chain in chains if chain in present
                    for residue in model[chain] if amino_acid(residue)
                    for atom in residue]
             for side, chains in (("ligand", ligand), ("receptor", receptor))}
    if sides["ligand"] and sides["receptor"]:
        for chains, other in ((ligand, "receptor"), (receptor, "ligand")):
            search = NeighborSearch(sides[other])
            for chain_id in chains:
                if chain_id not in present:
                    continue
                for residue in model[chain_id]:
                    if is_modified_residue(residue) and any(
                            search.search(atom.coord, CONTACT_CUTOFF_ANGSTROM)
                            for atom in residue):
                        at_interface += 1

    return {
        "present": present,
        "chains_in_file": len(present),
        "missing": [c for c in wanted if c not in present],
        "ligand_residues": sum(counts.get(c, 0) for c in ligand),
        "receptor_residues": sum(counts.get(c, 0) for c in receptor),
        "modified_residues": modified,
        "modified_at_interface": at_interface,
        "modified_names": " ".join(sorted(set(modified_names))),
    }


def run(exe: Path, path: Path, ligand: list[str], receptor: list[str],
        extra: tuple[str, ...] = ()) -> tuple[bool, str]:
    # PRODIGY prints a degree sign. Without a UTF-8 stdout it crashes on a
    # Windows console code page, so the encoding is set here rather than left
    # to whatever shell the build happens to run in.
    env = {**os.environ, "PYTHONIOENCODING": "utf-8"}
    proc = subprocess.run(
        [str(exe), str(path), *extra,
         "--selection", ",".join(ligand), ",".join(receptor)],
        capture_output=True, text=True, encoding="utf-8", errors="replace",
        env=env, timeout=900)
    if proc.returncode != 0:
        return False, (proc.stderr.strip().splitlines() or ["unknown error"])[-1]
    return True, proc.stdout


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--limit", type=int, default=None,
                        help="smoke test over the first N complexes; writes its "
                             "own table, never the hold-out")
    parser.add_argument("--structures", choices=("renumbered", "deposited"),
                        default="renumbered",
                        help="which copy of the structures to score (DECISION 20)")
    args = parser.parse_args()

    global STRUCTURES, TABLE, LOG
    STRUCTURES = RENUMBERED if args.structures == "renumbered" else DEPOSITED
    if args.structures == "renumbered" and not STRUCTURES.is_dir():
        sys.exit("data/structures/holdout_renumbered is missing. "
                 "Run scripts/renumber_structures.py first (DECISION 20).")
    if args.structures == "deposited":
        TABLE, LOG = TABLE_DEPOSITED, LOG_DEPOSITED
    if args.limit:
        # A run over a handful of complexes is a smoke test, not a hold-out. It
        # used to write the real table, so testing the script destroyed the
        # result it exists to produce. It now writes beside it under a name no
        # one can mistake for the real thing.
        TABLE = TABLE.with_name(f"{TABLE.stem}_first{args.limit}.csv")
        LOG = LOG.with_name(f"{LOG.stem}_first{args.limit}.csv")
        print(f"--limit {args.limit}: a smoke test over the first {args.limit} "
              f"complexes, not the hold-out")
    print(f"scoring the {args.structures} structures: {STRUCTURES.relative_to(ROOT)}")
    print(f"writing {TABLE.relative_to(ROOT)}")

    prodigy, crystal = tool("prodigy"), tool("prodigy_cryst")
    scfv = load_scfv_chains()
    RESULTS.mkdir(exist_ok=True)

    log: list = []
    candidates = select_candidates(log)
    entries = collapse(candidates, log)
    print(f"candidate complexes after metadata filters: {len(entries)}")

    # ATLAS annotates TCR-pMHC complexes with a canonical scheme rather than the
    # structure's own chain identifiers, so its chains are replaced by the ones
    # resolved from the depositors' COMPND records. See
    # scripts/resolve_tcr_chains.py.
    if TCR_MAPPING.exists():
        with TCR_MAPPING.open(newline="", encoding="utf-8") as fh:
            fixed = {r["code"]: r for r in csv.DictReader(fh)
                     if r["status"] == "resolved"}
        applied = 0
        for i, row in entries.iterrows():
            repl = fixed.get(row["code"])
            if repl:
                entries.at[i, "ligand"] = repl["pmhc"]
                entries.at[i, "receptor"] = repl["tcr"]
                applied += 1
        print(f"TCR-pMHC chain assignments replaced from the structures: {applied}")
    else:
        print("WARNING: no TCR chain mapping found; ATLAS chains are unreliable.")
        print("  Run scripts/resolve_tcr_chains.py first.")

    todo = [r for _, r in entries.iterrows()]
    if args.limit:
        todo = todo[: args.limit]
    print(f"to process: {len(todo)}\n")

    # Written under a temporary name and moved into place only when complete,
    # so an interrupted run never leaves a partial table that looks finished.
    partial = TABLE.with_suffix(".partial.csv")
    handle = partial.open("w", newline="", encoding="utf-8")
    writer = csv.DictWriter(handle, fieldnames=FIELDS, extrasaction="ignore")
    writer.writeheader()

    for i, entry in enumerate(todo, 1):
        code = entry["code"]
        ligand, receptor = chain_list(entry["ligand"]), chain_list(entry["receptor"])
        record = {k: entry.get(k, "") for k in
                  ("code", "ligand", "receptor", "source", "sources", "method",
                   "methods", "resolution", "structure_method", "kd_m",
                   "kd_spread", "n_rows", "temperature_k", "temperature_status",
                   "dg_exp")}
        record.update({"outcome": "", "detail": "", "interface_class": "",
                       "p_bio": "", "dg_pred": "", "modified_residues": "",
                       "chain_note": ""})

        download(code)                 # fetched once, into the deposited folder
        path = STRUCTURES / f"{code}.pdb"
        if not path.exists():
            sys.exit(f"{path.relative_to(ROOT)} is missing. Run "
                     f"scripts/renumber_structures.py first (DECISION 20).")
        if pd.isna(record["structure_method"]) or not str(record["structure_method"]).strip():
            record["structure_method"] = read_experiment_type(path)
            print(f"{code}: Structure Method blank in the source, read from the "
                  f"header: {record['structure_method'] or 'not stated'}")
        try:
            facts = inspect(path, ligand, receptor)
        except Exception as exc:                      # noqa: BLE001
            record.update(outcome="dropped", detail=f"structure unreadable: {exc}")
            writer.writerow(record); handle.flush(); continue

        # An scFv carries both antibody domains on one physical chain. The
        # original SAbDab wrote its second domain as a chain of its own (B,b;
        # or H,L where only L exists), which no structure file contains.
        # SAbDab2 records which physical chain holds both domains; where it
        # does, the antibody side is that chain.
        if facts["missing"]:
            repaired = read_scfv_sides(code, ligand, receptor, facts["present"], scfv)
            if repaired:
                ligand, receptor = repaired
                facts = inspect(path, ligand, receptor)
                record.update(ligand=",".join(ligand), receptor=",".join(receptor),
                              chain_note=f"scFv: annotated {entry['ligand']}:"
                                         f"{entry['receptor']} read as "
                                         f"{','.join(ligand)}:{','.join(receptor)} "
                                         "per SAbDab2")

        record.update({k: facts[k] for k in
                       ("chains_in_file", "ligand_residues", "receptor_residues",
                        "modified_residues", "modified_at_interface",
                        "modified_names")})

        # Structural checks in the order section 3.2 lists them: filter 1 (size
        # of each side) before filter 4 (modified residues). A complex failing
        # both is logged under the first, as the preregistered order implies.
        if facts["missing"]:
            record.update(outcome="dropped",
                          detail="annotated chains absent: " + ",".join(facts["missing"]))
            writer.writerow(record); handle.flush(); continue
        if min(facts["ligand_residues"], facts["receptor_residues"]) < MIN_RESIDUES_PER_SIDE:
            record.update(outcome="dropped",
                          detail=f"side under {MIN_RESIDUES_PER_SIDE} residues: "
                                 f"{facts['ligand_residues']} and {facts['receptor_residues']}")
            writer.writerow(record); handle.flush(); continue
        if facts["modified_at_interface"]:
            record.update(outcome="dropped",
                          detail=f"modified residue at the interface: "
                                 f"{facts['modified_names']}")
            writer.writerow(record); handle.flush(); continue

        # Both tools see only the two partners, as the training complexes do.
        path = write_selected(path, ligand + receptor)
        ok, out = run(crystal, path, ligand, receptor)
        if ok:
            match = re.search(r"Class:\s+(BIO|XTAL)\s+([\d.]+)", out)
            if match:
                record["interface_class"] = match.group(1)
                record["p_bio"] = float(match.group(2))
        else:
            record["detail"] = f"PRODIGY-CRYSTAL failed: {out}"

        # The cut-off is PRODIGY's default too, but it is passed explicitly so
        # that a change of default in a later release cannot change the result.
        ok, out = run(prodigy, path, ligand, receptor,
                      ("--distance-cutoff", str(CONTACT_CUTOFF_ANGSTROM), "-s"))
        if not ok:
            record.update(outcome="dropped", detail=f"PRODIGY failed: {out}")
            writer.writerow(record); handle.flush(); continue
        match = re.search(r"Predicted binding affinity \(kcal\.mol-1\):\s*(-?\d+(?:\.\d+)?)", out)
        features = {k: re.search(p, out) for k, p in PRODIGY_FEATURES.items()}
        if not match or not all(features.values()):
            record.update(outcome="dropped", detail="PRODIGY output incomplete")
            writer.writerow(record); handle.flush(); continue

        record.update({k: float(m.group(1)) for k, m in features.items()})
        record.update(dg_pred=float(match.group(1)), outcome="ok")
        writer.writerow(record); handle.flush()
        if i % 25 == 0 or i == len(todo):
            print(f"  {i}/{len(todo)} processed")

    handle.close()
    partial.replace(TABLE)

    with TABLE.open(newline="", encoding="utf-8") as fh:
        final = list(csv.DictReader(fh))
    kept = [r for r in final if r["outcome"] == "ok"]
    dropped = [r for r in final if r["outcome"] != "ok"]

    # Each entry is one code by now, standing for n_rows rows of the pool.
    reasons: dict[str, list[int]] = {}
    for r in dropped:
        key = re.sub(r"[:(].*", "", r["detail"]).strip() or "unstated"
        reasons.setdefault(key, []).append(int(r["n_rows"]))
    for key, rows_of in sorted(reasons.items(), key=lambda kv: -len(kv[1])):
        log.append((f"structural: {key}", sum(rows_of), len(rows_of)))

    with LOG.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["step", "rows_removed", "codes_removed"])
        w.writerows(log)

    print(f"\n{'=' * 70}")
    print("FILTER LOG                                                rows    codes")
    for n, (label, rows_removed, codes_removed) in enumerate(log):
        sign = "" if n == 0 else "-"
        print(f"  {label:<52} {sign}{rows_removed:>6} {sign}{codes_removed:>6}")
    print(f"\nhold-out size: {len(kept)}   dropped at the structure stage: {len(dropped)}")

    # DECISION 11's split by complex type is not made here. Source dataset is
    # not a usable stand-in for it: SKEMPI carries antibody-antigen and
    # TCR-pMHC complexes of its own, and a code present in several sources
    # would be assigned by whichever row happened to come first. The type is
    # assigned from the structures in a separate step.
    statuses: dict[str, int] = {}
    for r in kept:
        statuses[r["temperature_status"]] = statuses.get(r["temperature_status"], 0) + 1
    print(f"  measurement temperature: {statuses}")

    xtal = [r for r in kept if r["interface_class"] == "XTAL"]
    print(f"  PRODIGY-CRYSTAL calls XTAL: {len(xtal)} (recorded, not filtered)")
    modified = [r for r in kept if r["modified_residues"] not in ("", "0")]
    print(f"  carrying a modified residue away from the interface: {len(modified)}")
    print("    (kept; DECISION 13 removes only those with one at the interface)")
    print(f"\ntable: {TABLE.relative_to(ROOT)}   log: {LOG.relative_to(ROOT)}")
    print("No metric computed here.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
