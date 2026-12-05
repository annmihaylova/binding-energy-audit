"""Pilot of the hold-out pipeline on a small sample.

Takes the complexes that pass the filters fixed in PREREGISTRATION.md, draws a
deterministic sample of them, and runs the whole chain end to end: download the
structure, check the chain annotation against the file, apply the structural
filters, screen with PRODIGY-CRYSTAL, predict with PRODIGY.

The point is not to produce a result. It is to find out what breaks before 485
structures are downloaded. Success means every sampled complex either finishes
or is dropped for a reason this script can name.

Nothing here touches the hold-out metrics. No model is fitted and no accuracy is
reported.

Corrected 2026-12-05. As first run, the pilot took TCR-pMHC chains as ATLAS
labels them, which for 4Z7W and 5D2N are not the structure's own chains, and
it never saw modified residues, because it skipped every hetero record and
modified residues are stored as hetero records. It now uses the chains that
scripts/resolve_tcr_chains.py resolved, as scripts/build_holdout.py does, and
counts a modified residue as non-standard by the same test the build uses.
Section 3.2 of PREREGISTRATION.md (DECISION 12) gives the figures before and
after.

Usage:
    .venv/Scripts/python scripts/pilot_holdout.py [N]
"""

from __future__ import annotations

import csv
import os
import random
import re
import subprocess
import sys
import urllib.error
import urllib.request
from pathlib import Path

import pandas as pd
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa

ROOT = Path(__file__).resolve().parent.parent
POOL = ROOT / "data" / "raw" / "PPB-Affinity.xlsx"
EXCLUSION = ROOT / "data" / "kastritis2011_exclusion_set.txt"
TCR_MAPPING = ROOT / "data" / "tcr_chain_mapping.csv"
STRUCTURES = ROOT / "data" / "structures" / "holdout"
RESULTS = ROOT / "results"

SEED = 0
# DECISION 12 quotes the pilot over 60 complexes, and results/pilot_holdout.csv
# is that run, so 60 is the default that reproduces it.
DEFAULT_SAMPLE = 60

# Filters fixed in PREREGISTRATION.md. DECISION 1 and 1a give the method list,
# DECISION 3 gives the resolution threshold for hold-out assembly.
RELIABLE_METHODS = {"SPR", "ITC", "SP"}
RESOLUTION_LIMIT = 3.0
MIN_RESIDUES_PER_SIDE = 30

RCSB = "https://files.rcsb.org/download/{code}.pdb"


def parse_chains(value: str) -> list[str]:
    """'A, B, C' -> ['A', 'B', 'C']. The column uses comma and space."""
    return [c.strip() for c in str(value).split(",") if c.strip()]


def load_tcr_chains() -> dict[str, tuple[list[str], list[str]]]:
    """Code -> (pMHC chains, TCR chains), as resolved from the structures.

    ATLAS labels TCR-pMHC chains with its own scheme, which is not always the
    structure's. scripts/build_holdout.py replaces them with these, and the
    pilot does the same so that it runs on the complexes the build runs on.
    """
    with TCR_MAPPING.open(newline="", encoding="utf-8") as fh:
        return {r["code"]: (parse_chains(r["pmhc"]), parse_chains(r["tcr"]))
                for r in csv.DictReader(fh) if r["status"] == "resolved"}


def is_modified_residue(residue) -> bool:
    """A hetero group with a peptide backbone, the same test as the build's."""
    return (residue.id[0].startswith("H_")
            and all(atom in residue for atom in ("N", "CA", "C")))


def selection_args(ligand: list[str], receptor: list[str]) -> list[str]:
    """PRODIGY groups one molecule's chains with commas, molecules with spaces."""
    return ["--selection", ",".join(ligand), ",".join(receptor)]


def load_candidates() -> pd.DataFrame:
    df = pd.read_excel(POOL, sheet_name="Sheet1")
    exclusion = {line.strip().upper()
                 for line in EXCLUSION.read_text(encoding="utf-8").splitlines()
                 if line.strip()}
    codes = (df["PDB"].astype("string")
             .str.extract(r"([0-9][A-Za-z0-9]{3})", expand=False).str.upper())
    method = df["Affinity Method"].astype("string").str.upper()
    resolution = pd.to_numeric(df["Resolution(Å)"], errors="coerce")

    keep = (
        df["Mutations"].isna()
        & df["Affinity Method"].notna()
        & (method != "UNKNOWN")
        & ~codes.isin(exclusion).fillna(False)
        & method.isin(RELIABLE_METHODS).fillna(False)
        & (resolution <= RESOLUTION_LIMIT)
    )
    out = df[keep].copy()
    out["code"] = codes[keep]
    out["resolution"] = resolution[keep]
    return out


def download(code: str) -> Path | None:
    STRUCTURES.mkdir(parents=True, exist_ok=True)
    path = STRUCTURES / f"{code}.pdb"
    if path.exists() and path.stat().st_size > 0:
        return path
    try:
        request = urllib.request.Request(
            RCSB.format(code=code), headers={"User-Agent": "binding-energy-audit"})
        with urllib.request.urlopen(request, timeout=120) as response:
            path.write_bytes(response.read())
    except (urllib.error.URLError, OSError) as exc:
        print(f"      download failed: {exc}")
        return None
    return path


def inspect(path: Path, ligand: list[str], receptor: list[str]) -> dict:
    """Chain presence, residue counts per side, and non-standard residues."""
    parser = PDBParser(QUIET=True)
    model = next(iter(parser.get_structure(path.stem, path)))
    present = {chain.id for chain in model}

    wanted = ligand + receptor
    missing = [c for c in wanted if c not in present]

    counts, nonstandard = {}, {}
    for chain_id in wanted:
        if chain_id not in present:
            continue
        standard = 0
        for residue in model[chain_id]:
            # A modified amino acid is a hetero record, so it has to be looked
            # for among the hetero groups; water, ions and ligands are skipped.
            if is_modified_residue(residue):
                nonstandard.setdefault(chain_id, set()).add(residue.get_resname())
                continue
            if residue.id[0] != " ":
                continue
            if is_aa(residue, standard=True):
                standard += 1
            else:
                nonstandard.setdefault(chain_id, set()).add(residue.get_resname())
        counts[chain_id] = standard

    return {
        "chains_in_file": len(present),
        "missing_chains": missing,
        "residues": counts,
        "ligand_residues": sum(counts.get(c, 0) for c in ligand),
        "receptor_residues": sum(counts.get(c, 0) for c in receptor),
        "nonstandard": {k: sorted(v) for k, v in nonstandard.items()},
    }


def run_tool(exe: Path, path: Path, ligand: list[str], receptor: list[str]) -> tuple[bool, str]:
    # PRODIGY prints a degree sign; on Windows a pipe defaults to a code page
    # that cannot encode it, so the tool is told to write UTF-8, as in
    # scripts/build_holdout.py.
    env = {**os.environ, "PYTHONIOENCODING": "utf-8"}
    proc = subprocess.run(
        [str(exe), str(path), *selection_args(ligand, receptor)],
        capture_output=True, text=True, encoding="utf-8", timeout=600, env=env,
    )
    if proc.returncode != 0:
        return False, (proc.stderr.strip().splitlines() or ["unknown error"])[-1]
    return True, proc.stdout


def tool(name: str) -> Path:
    exe = Path(sys.executable).parent / (f"{name}.exe" if os.name == "nt" else name)
    if not exe.exists():
        sys.exit(f"{name} not found at {exe}. Run this with the venv interpreter.")
    return exe


def main() -> int:
    sample_size = int(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_SAMPLE
    prodigy, crystal = tool("prodigy"), tool("prodigy_cryst")

    candidates = load_candidates()
    print(f"rows passing the preregistered filters: {len(candidates)}")
    print(f"unique PDB codes: {candidates['code'].nunique()}")

    # A code offering more than one chain pairing raised the question of the
    # unit of analysis, which DECISION 12a settled after this pilot. The pilot
    # still reports it as it found it.
    candidates["pairing"] = (candidates["Ligand Chains"].astype(str) + " | "
                             + candidates["Receptor Chains"].astype(str))
    pairings = candidates.groupby("code")["pairing"].nunique()
    multi = pairings[pairings > 1]
    print(f"codes with more than one chain pairing: {len(multi)}")
    if len(multi):
        print(f"  e.g. {', '.join(multi.index[:6])}")
        print("  The pilot takes the first pairing per code. The question this raised")
        print("  was settled after the pilot by DECISION 12a: one entry per code.")

    entries = (candidates.sort_values(["code", "pairing"])
               .groupby("code").first().reset_index())
    chosen = sorted(random.Random(SEED).sample(list(entries["code"]),
                                               min(sample_size, len(entries))))
    print(f"\nsampled {len(chosen)} complexes with seed {SEED}: {', '.join(chosen)}\n")

    tcr_chains = load_tcr_chains()
    rows = []
    for i, code in enumerate(chosen, 1):
        entry = entries[entries["code"] == code].iloc[0]
        ligand = parse_chains(entry["Ligand Chains"])
        receptor = parse_chains(entry["Receptor Chains"])
        if code in tcr_chains:
            ligand, receptor = tcr_chains[code]
        record = {"code": code, "ligand": ",".join(ligand), "receptor": ",".join(receptor),
                  "resolution": entry["resolution"], "method": entry["Affinity Method"],
                  "source": entry["Source Data Set"], "outcome": "", "detail": "",
                  "interface": "", "dg_pred": ""}
        print(f"  [{i:>2}/{len(chosen)}] {code}  {','.join(ligand)} : {','.join(receptor)}")

        path = download(code)
        if path is None:
            record["outcome"] = "dropped"
            record["detail"] = "structure download failed"
            rows.append(record); continue

        try:
            facts = inspect(path, ligand, receptor)
        except Exception as exc:                       # noqa: BLE001 - reported per complex
            record["outcome"] = "dropped"
            record["detail"] = f"could not parse structure: {exc}"
            rows.append(record); continue

        record["chains_in_file"] = facts["chains_in_file"]
        record["ligand_residues"] = facts["ligand_residues"]
        record["receptor_residues"] = facts["receptor_residues"]

        if facts["missing_chains"]:
            record["outcome"] = "dropped"
            record["detail"] = ("annotated chains absent from the file: "
                                + ",".join(facts["missing_chains"]))
            rows.append(record); continue

        if facts["nonstandard"]:
            record["detail"] = "non-standard residues: " + "; ".join(
                f"{k} {' '.join(v)}" for k, v in facts["nonstandard"].items())

        if min(facts["ligand_residues"], facts["receptor_residues"]) < MIN_RESIDUES_PER_SIDE:
            record["outcome"] = "dropped"
            record["detail"] = (f"side shorter than {MIN_RESIDUES_PER_SIDE} residues: "
                                f"{facts['ligand_residues']} and {facts['receptor_residues']}")
            rows.append(record); continue

        ok, out = run_tool(crystal, path, ligand, receptor)
        if not ok:
            record["outcome"] = "dropped"
            record["detail"] = f"PRODIGY-CRYSTAL failed: {out}"
            rows.append(record); continue
        # "[+] Class: XTAL 0.2 0.8" -- the class, then P(BIO) and P(XTAL).
        match = re.search(r"Class:\s+(BIO|XTAL)\s+([\d.]+)\s+([\d.]+)", out)
        if not match:
            record["outcome"] = "dropped"
            record["detail"] = "PRODIGY-CRYSTAL produced no class line"
            rows.append(record); continue
        record["interface"] = match.group(1)
        record["p_bio"] = float(match.group(2))

        ok, out = run_tool(prodigy, path, ligand, receptor)
        if not ok:
            record["outcome"] = "dropped"
            record["detail"] = f"PRODIGY failed: {out}"
            rows.append(record); continue
        match = re.search(r"Predicted binding affinity \(kcal\.mol-1\):\s*(-?\d+(?:\.\d+)?)", out)
        if not match:
            record["outcome"] = "dropped"
            record["detail"] = "PRODIGY produced no affinity line"
            rows.append(record); continue

        record["dg_pred"] = float(match.group(1))
        record["outcome"] = "ok"
        print(f"        dG {record['dg_pred']:+.1f}   interface {record['interface']}"
              + (f"   note: {record['detail']}" if record["detail"] else ""))
        rows.append(record)

    RESULTS.mkdir(exist_ok=True)
    out_path = RESULTS / "pilot_holdout.csv"
    fields = ["code", "ligand", "receptor", "resolution", "method", "source",
              "chains_in_file", "ligand_residues", "receptor_residues",
              "interface", "p_bio", "dg_pred", "outcome", "detail"]
    with out_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

    finished = [r for r in rows if r["outcome"] == "ok"]
    dropped = [r for r in rows if r["outcome"] != "ok"]
    print(f"\n{'=' * 66}")
    print(f"finished: {len(finished)}/{len(rows)}      dropped: {len(dropped)}")
    for r in dropped:
        print(f"  {r['code']}: {r['detail']}")
    unexplained = [r for r in dropped if not r["detail"]]
    print(f"\ndrops without a stated reason: {len(unexplained)}")
    print("The pilot passes only if that is zero and every drop is a filter,")
    print("not a failure of this script.")

    # Every complex here carries a binding affinity measured in solution, so it
    # demonstrably forms. How often PRODIGY-CRYSTAL calls such an interface
    # crystallographic decides whether it can serve as a filter at all.
    if finished:
        xtal = [r for r in finished if r["interface"] == "XTAL"]
        print(f"\nPRODIGY-CRYSTAL called {len(xtal)}/{len(finished)} of the surviving")
        print("interfaces crystallographic, though all of them have a measured Kd.")
        if xtal:
            probs = sorted(r["p_bio"] for r in xtal)
            print(f"  P(BIO) on those: min {probs[0]:.2f}, median "
                  f"{probs[len(probs) // 2]:.2f}, max {probs[-1]:.2f}")
        print("  This finding led to DECISION 12 (2026-11-28): PRODIGY-CRYSTAL is")
        print("  recorded, not applied as a filter.")
    print(f"\nper-complex detail written to {out_path.relative_to(ROOT)}")
    return 0 if not unexplained else 1


if __name__ == "__main__":
    raise SystemExit(main())
