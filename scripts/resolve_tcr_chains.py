"""Recover the real chain identifiers for the TCR-pMHC entries.

ATLAS annotates these complexes with a canonical scheme — MHC, peptide, TCR
alpha, TCR beta as A, C, D, E — rather than with the chain identifiers the
structure actually uses. That scheme matches some depositions and not others, so
taking it at face value either fails outright or, worse, selects the wrong
chains silently.

The structures themselves say what each chain is, in their COMPND records. This
reads those, assigns each chain a role, and writes a corrected mapping. Nothing
is guessed: an entry whose roles cannot be filled, or whose chain lengths
contradict the roles, is reported rather than repaired.

Usage:
    .venv/Scripts/python scripts/resolve_tcr_chains.py
"""

from __future__ import annotations

import csv
import re
import sys
import urllib.error
import urllib.request
from pathlib import Path

import pandas as pd
from Bio.PDB import NeighborSearch, PDBParser
from Bio.PDB.Polypeptide import is_aa

ROOT = Path(__file__).resolve().parent.parent
POOL = ROOT / "data" / "raw" / "PPB-Affinity.xlsx"
STRUCTURES = ROOT / "data" / "structures" / "holdout"
OUT = ROOT / "data" / "tcr_chain_mapping.csv"
RCSB = "https://files.rcsb.org/download/{code}.pdb"

# Expected residue counts. Generous, only used to catch an assignment that is
# plainly wrong rather than to fine-tune anything.
EXPECTED = {
    "tcr_alpha": (150, 260),
    "tcr_beta": (150, 280),
    "mhc_heavy": (150, 300),
    "b2m": (80, 120),
    "peptide": (5, 30),
}
# The pMHC side and the TCR side. b2m is optional: some constructs omit it.
PMHC_ROLES = ("mhc_heavy", "b2m", "peptide")
TCR_ROLES = ("tcr_alpha", "tcr_beta")


def is_mhc(name: str) -> bool:
    """MHC heavy chains are named consistently; class II genes are named by locus."""
    name = name.upper()
    return bool("HISTOCOMPATIBILITY" in name
                or re.search(r"\bMHC\b|\bHLA\b|\bH-2\b|\bH2-", name)
                or re.search(r"\bD[QRP][AB]?\d?\b", name))


def is_b2m(name: str) -> bool:
    return "MICROGLOBULIN" in name.upper()


# Peptide names are hopeless as a keyword problem: they are given as the source
# protein ("INSULIN", "GAG PROTEIN"), as a clone code, or as the sequence
# itself. TCR chains are named after the clone just as often ("DMF5 ALPHA
# CHAIN"). So only MHC and beta-2 microglobulin are identified by name, and the
# rest of the complex is identified by what it has to be: in a TCR-pMHC
# structure, once MHC and b2m are known, the short chain is the peptide and the
# remaining long chains are the receptor.
PEPTIDE_RANGE = (5, 30)
RECEPTOR_RANGE = (90, 300)


def read_compnd(path: Path) -> list[tuple[str, list[str]]]:
    """Molecule name and its chains, straight from the COMPND records."""
    text = " ".join(line[10:].rstrip() for line in
                    path.read_text(errors="replace").splitlines()
                    if line.startswith("COMPND"))
    molecules, name = [], None
    for field in text.split(";"):
        field = field.strip()
        if field.startswith("MOLECULE:"):
            name = field.split(":", 1)[1].strip()
        elif field.startswith("CHAIN:") and name is not None:
            chains = [c.strip() for c in field.split(":", 1)[1].split(",") if c.strip()]
            molecules.append((name, chains))
            name = None
    return molecules


def chain_lengths(path: Path) -> dict[str, int]:
    model = next(iter(PDBParser(QUIET=True).get_structure(path.stem, path)))
    return {chain.id: sum(1 for r in chain
                          if r.id[0] == " " and is_aa(r, standard=True))
            for chain in model}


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
    except (urllib.error.URLError, OSError):
        return None
    return path


def fitting(chains: list[str], lengths: dict[str, int],
            low: int, high: int) -> list[str]:
    """Every copy of a molecule whose length fits. Copies share a name."""
    return [c for c in chains if low <= lengths.get(c, 0) <= high]


def chain_contacts(path: Path) -> dict[frozenset, int]:
    """Residue pairs within 5.5 A, PRODIGY's contact cut-off, per pair of chains."""
    model = next(iter(PDBParser(QUIET=True).get_structure(path.stem, path)))
    atoms = [a for a in model.get_atoms() if a.get_parent().id[0] == " "]
    counts: dict[frozenset, int] = {}
    for r1, r2 in NeighborSearch(atoms).search_all(5.5, level="R"):
        c1, c2 = r1.get_parent().id, r2.get_parent().id
        if c1 != c2:
            key = frozenset((c1, c2))
            counts[key] = counts.get(key, 0) + 1
    return counts


def touching(chains: list[str], others: list[str],
             contacts: dict[frozenset, int]) -> int:
    return sum(contacts.get(frozenset((a, b)), 0) for a in chains for b in others)


def build_units(roles: list[list[str]], contacts: dict[frozenset, int]
                ) -> list[list[str]]:
    """One unit per copy of the first role, completed from the other roles.

    Each further role contributes the copy with the most contacts to the unit
    built so far. Within one molecular unit (an MHC with its peptide, a TCR
    alpha with its beta) the true partner touches far more than any lattice
    neighbour, so this identifies it. A unit for which some role has no
    touching copy is incomplete and is dropped.
    """
    units = []
    for anchor in roles[0]:
        unit = [anchor]
        for copies in roles[1:]:
            scored = [(touching([c], unit, contacts), c) for c in copies if c not in unit]
            if not scored or max(scored)[0] == 0:
                unit = None
                break
            unit.append(max(scored)[1])
        if unit is not None:
            units.append(unit)
    return units


def assemble(receptor_roles: list[list[str]], pmhc_roles: list[list[str]],
             contacts: dict[frozenset, int]) -> tuple[list[str], list[str]] | None:
    """Pick one receptor and the pMHC it actually binds.

    A crystal can hold several copies of the complex. Taking the first-listed
    copy of each molecule can mix copies: a receptor from one, a peptide from
    another, chains that are not in contact at all. So the receptor and the
    pMHC are each assembled as whole units first (`build_units`), and only then
    paired.

    The receptor is the first complete unit in the order the depositors list
    the chains. Choosing among receptor copies by interface size would be a
    choice on contact count, which is PRODIGY's own input, and would tilt
    predictions toward stronger binding. Its partner is the pMHC unit it
    touches most: that identifies the biological partner, since a pMHC from a
    neighbouring copy meets it only through lattice contacts. Checking whole
    units matters. Chain by chain, a single large lattice contact between one
    TCR chain and one MHC chain of the wrong copy can outweigh the true
    partner's contacts, which are spread over three chains.
    """
    receptors = build_units(receptor_roles, contacts)
    pmhcs = build_units(pmhc_roles, contacts)
    if not receptors or not pmhcs:
        return None
    receptor = receptors[0]
    score, pmhc = max((touching(receptor, p, contacts), p) for p in pmhcs)
    if score == 0:
        return None
    return receptor, pmhc


def resolve(code: str, path: Path) -> dict:
    """Split the structure into a pMHC side and a receptor side."""
    lengths = chain_lengths(path)
    result = {"code": code, "status": "", "detail": "",
              "pmhc": "", "tcr": "", "roles": ""}

    # Class I has one MHC heavy chain plus beta-2 microglobulin; class II has
    # two MHC chains, alpha and beta, both named as MHC. Collect all of them,
    # with every copy of each.
    mhc: list[tuple[str, list[str]]] = []
    b2m: tuple[str, list[str]] | None = None
    leftovers: list[tuple[str, list[str]]] = []
    for name, chains in read_compnd(path):
        if is_mhc(name) and len(mhc) < 2:
            copies = fitting(chains, lengths, 120, 300)
            if copies:
                mhc.append(("mhc", copies))
                continue
        if b2m is None and is_b2m(name):
            copies = fitting(chains, lengths, *EXPECTED["b2m"])
            if copies:
                b2m = ("b2m", copies)
                continue
        leftovers.append((name, chains))

    if not mhc:
        result.update(status="unresolved",
                      detail="no MHC chain identified; molecules: "
                             + " | ".join(n for n, _ in read_compnd(path))[:160])
        return result

    # Of what is left, the short chain is the peptide and the long ones are the
    # receptor. Chain identity, not the depositor's naming, decides this.
    peptide: tuple[str, list[str]] | None = None
    receptor: list[tuple[str, list[str]]] = []
    for name, chains in leftovers:
        if peptide is None:
            copies = fitting(chains, lengths, *PEPTIDE_RANGE)
            if copies:
                peptide = ("peptide", copies)
                continue
        if len(receptor) < 2:
            copies = fitting(chains, lengths, *RECEPTOR_RANGE)
            if copies:
                receptor.append(("receptor", copies))

    if not receptor:
        result.update(status="unresolved",
                      detail="no receptor chain; lengths " + str(lengths)[:140])
        return result

    pmhc_roles = [*mhc, *([b2m] if b2m else []), *([peptide] if peptide else [])]
    picked = assemble([copies for _, copies in receptor],
                      [copies for _, copies in pmhc_roles], chain_contacts(path))
    if picked is None:
        result.update(status="unresolved",
                      detail="no copy of the complex in which all chains touch")
        return result

    tcr, pmhc = picked
    labels = [r for r, _ in (*receptor, *pmhc_roles)]
    described = [f"{label}={c}({lengths[c]})"
                 for label, c in zip(labels, [*tcr, *pmhc])]
    if peptide is None:
        # Constructs exist where the peptide is covalently fused to an MHC or
        # receptor chain, so no separate peptide chain is present. The interface
        # is still pMHC against receptor.
        described.append("peptide=fused")

    result.update(status="resolved", pmhc=",".join(pmhc), tcr=",".join(tcr),
                  roles=" ".join(described))
    return result


def main() -> int:
    df = pd.read_excel(POOL, sheet_name="Sheet1")
    codes = (df["PDB"].astype("string")
             .str.extract(r"([0-9][A-Za-z0-9]{3})", expand=False).str.upper())
    atlas = sorted(set(codes[df["Source Data Set"].astype("string")
                             .str.contains("ATLAS", na=False)].dropna()))
    print(f"TCR-pMHC entries from ATLAS in the pool: {len(atlas)}\n")

    rows = []
    for code in atlas:
        path = download(code)
        if path is None:
            rows.append({"code": code, "status": "unresolved",
                         "detail": "structure download failed",
                         "pmhc": "", "tcr": "", "roles": ""})
            continue
        try:
            rows.append(resolve(code, path))
        except Exception as exc:                       # noqa: BLE001
            rows.append({"code": code, "status": "unresolved",
                         "detail": f"could not read structure: {exc}",
                         "pmhc": "", "tcr": "", "roles": ""})

    resolved = [r for r in rows if r["status"] == "resolved"]
    for r in rows:
        if r["status"] == "resolved":
            print(f"  {r['code']}  {r['pmhc']} : {r['tcr']}    {r['roles']}")
    print()
    for r in rows:
        if r["status"] != "resolved":
            print(f"  {r['code']}  UNRESOLVED  {r['detail'][:120]}")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=["code", "status", "pmhc", "tcr",
                                                "roles", "detail"])
        writer.writeheader()
        writer.writerows(rows)

    print(f"\nresolved {len(resolved)} of {len(rows)}")
    print(f"mapping written to {OUT.relative_to(ROOT)}")
    print("Unresolved entries are left for inspection, not repaired by guesswork.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
