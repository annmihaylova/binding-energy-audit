"""Assign each hold-out complex its type for DECISION 11: primary, antibody, TCR-pMHC.

DECISION 11a, option (a): the type comes from the two curated structural
databases maintained by the Oxford Protein Informatics Group, not from which
affinity database a row came from.

- Antibody-antigen: one side of the complex contains a chain that SAbDab2
  lists as an antibody heavy or light chain for that PDB entry.
- TCR-pMHC: one side contains a chain that STCRDab lists as a TCR chain and
  the other side a chain it lists as MHC class I or class II.
- Primary: everything else.

Both databases identify chains by the depositors' (author) chain identifiers,
which are the ones in the legacy .pdb files used here. One SAbDab2 convention
needs translating: where one physical chain carries two variable domains, as in
an scFv, SAbDab2 names the domains by the chain identifier plus a digit (chain
N becomes N1 and N2). Those are mapped back to the physical chain.

The rule is applied mechanically. Cases it cannot settle on its own are not
re-assigned by hand here; they are flagged in the output for the author to
decide, and the flags say why.

Run after scripts/build_holdout.py. Computes no metric.

Usage:
    .venv/Scripts/python scripts/classify_complex_type.py
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd

# The COMPND reader is shared with the TCR chain resolver. Added explicitly
# because running Python in isolated mode (-I) leaves this directory off the
# import path.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from resolve_tcr_chains import read_compnd  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
HOLDOUT = ROOT / "results" / "holdout.csv"
POOL = ROOT / "data" / "raw" / "PPB-Affinity.xlsx"
SABDAB = ROOT / "data" / "raw" / "sabdab2" / "sabdab_summary_all.csv"
STCRDAB = ROOT / "data" / "raw" / "stcrdab" / "stcrdab_summary_all.tsv"
TCR_MAPPING = ROOT / "data" / "tcr_chain_mapping.csv"
OUT = ROOT / "data" / "complex_types.csv"

# STCRDab's MHC types. Class I and II are the TCR-pMHC group. CD1 and MR1 are
# MHC-like molecules presenting lipids and metabolites rather than peptides;
# they are flagged, not silently merged. GA and GB occur where only one class II
# chain was assigned.
CLASSICAL_MHC = {"MH1", "MH2", "GA", "GB"}
MHC_LIKE = {"CD1", "MR1"}

# Used only to raise a flag for review, never to assign a type.
ANTIBODY_WORDS = re.compile(r"antibod|\bfab\b|\bfv\b|scfv|nanobod|\bvhh\b|ignar|"
                            r"immunoglobulin|\bmab\b|heavy chain|light chain", re.I)
TCR_WORDS = re.compile(r"t[- ]?cell receptor|\btcr\b", re.I)
MHC_WORDS = re.compile(r"\bhla\b|\bmhc\b|histocompatib|\bh-?2[- ]", re.I)
STRUCTURES = ROOT / "data" / "structures" / "holdout"


# Flagged cases the author has settled one by one (PREREGISTRATION.md, DECISION
# 11a). Each keeps the type the rule gives; the entry records that it was
# reviewed and why, so the flag is not raised as open again.
AUTHOR_SETTLED = {
    "1SBB": ("primary", "TCR beta chain with a superantigen, no MHC; the training set "
                        "contains the same kind of complex, 2AQ3 (TCR V beta with SEC3)"),
    "4N8V": ("primary", "NK-cell receptor KIR2DS2 with HLA-A*11:01, no TCR; the training "
                        "set contains MHC class I bound by a non-TCR immune receptor, 1AKJ "
                        "(HLA-A2 with CD8), though CD8 binds the alpha3 domain and KIR the "
                        "peptide-binding platform"),
    "3MZW": ("primary", "affibody ZHER2:342, an engineered three-helix domain from protein A, "
                        "with HER2; not an antibody (flagged only by the word "
                        "'immunoglobulin' in its name); the training set contains the protein "
                        "A fold (1FC2) and non-natural pairs (class NC)"),
}


def chains(value: str) -> set[str]:
    return {c.strip() for c in str(value).split(",") if c.strip()}


def physical(chain_id: str) -> str:
    """SAbDab2's per-domain identifier (N1, N2) back to the physical chain (N)."""
    if len(chain_id) == 2 and chain_id[1].isdigit():
        return chain_id[0]
    return chain_id


def legacy(code: str) -> str:
    """SAbDab2 writes extended PDB identifiers: pdb_00001abc is 1ABC."""
    return code[-4:].upper()


def load_sabdab() -> dict[str, set[str]]:
    s = pd.read_csv(SABDAB, dtype=str, keep_default_na=False)
    out: dict[str, set[str]] = {}
    for code, h, l in zip(s["PDB"], s["Hchain"], s["Lchain"]):
        ids = out.setdefault(legacy(code), set())
        ids.update(physical(c) for c in (h, l) if c)
    return out


def load_stcrdab() -> dict[str, list[dict]]:
    t = pd.read_csv(STCRDAB, sep="\t", dtype=str, keep_default_na=False)
    out: dict[str, list[dict]] = {}
    for row in t.to_dict("records"):
        tcr = {row[k] for k in ("Bchain", "Achain", "Dchain", "Gchain")
               if row[k] not in ("", "NA")}
        mhc = {row[k] for k in ("mhc_chain1", "mhc_chain2") if row[k] not in ("", "NA")}
        antigen = {c.strip() for c in row["antigen_chain"].split("|")
                   if c.strip() not in ("", "NA")}
        out.setdefault(row["pdb"].upper(), []).append(
            {"tcr": tcr, "mhc": mhc, "antigen": antigen, "mhc_type": row["mhc_type"]})
    return out


def pool_annotations() -> pd.DataFrame:
    df = pd.read_excel(POOL, sheet_name="Sheet1")
    df["code"] = (df["PDB"].astype("string")
                  .str.extract(r"([0-9][A-Za-z0-9]{3})", expand=False).str.upper())
    names = df[["Ligand Name", "Receptor Name"]].astype("string").fillna("")
    df["names"] = names["Ligand Name"] + " | " + names["Receptor Name"]
    return df.groupby("code").agg(
        pool_sources=("Source Data Set", lambda s: ";".join(sorted(set(s.dropna())))),
        pool_subgroup=("Subgroup", lambda s: ";".join(sorted(set(s.dropna())))),
        pool_names=("names", lambda s: " || ".join(sorted(set(s)))),
        pdb_release=("PDB Release Date", "first"))


def names_heavy_and_light(compnd: list[tuple[str, list[str]]], side: set[str]) -> bool:
    """Do the structure's own records name a heavy and a light chain on this side?"""
    names = [name for name, ids in compnd if set(ids) & side]
    return (any(re.search(r"heavy chain", n, re.I) for n in names)
            and any(re.search(r"light chain", n, re.I) for n in names))


def classify(code: str, ligand: set[str], receptor: set[str],
             sabdab: dict, stcrdab: dict, pool_info) -> tuple[str, str]:
    antibody_chains = sabdab.get(code, set())
    on_ligand, on_receptor = ligand & antibody_chains, receptor & antibody_chains
    if on_ligand or on_receptor:
        where = ",".join(sorted(on_ligand | on_receptor))
        return "antibody", f"SAbDab2 antibody chain(s) {where}"

    # Supplementary rule, DECISION 11a (settled by the author 2026-11-28 after
    # SAbDab2 was found to lack three Fab complexes). It applies only to an
    # entry SAbDab2 does not contain at all, and needs two further independent
    # annotations to agree: the structure's own records name a heavy and a
    # light chain on one side, and PPB-Affinity marks the complex as
    # antibody-antigen, by its Subgroup or by a row taken from SAbDab.
    if code not in sabdab:
        compnd = read_compnd(STRUCTURES / f"{code}.pdb")
        side = next((s for s in (ligand, receptor) if names_heavy_and_light(compnd, s)), None)
        marked = ("Antibody-Antigen" in pool_info.pool_subgroup
                  or "SAbDab" in pool_info.pool_sources)
        if side is not None and marked:
            return "antibody", (f"not in SAbDab2; chains {','.join(sorted(side))} named heavy "
                                "and light chain in COMPND; PPB-Affinity marks it "
                                "antibody-antigen (supplementary rule)")

    for entry in stcrdab.get(code, []):
        for a, b in ((ligand, receptor), (receptor, ligand)):
            if a & entry["tcr"] and b & entry["mhc"]:
                kind = entry["mhc_type"]
                if kind in CLASSICAL_MHC:
                    return "tcr_pmhc", (f"STCRDab TCR {','.join(sorted(a & entry['tcr']))} "
                                        f"with {kind} {','.join(sorted(b & entry['mhc']))}")
                return "primary", f"STCRDab TCR with {kind}, not classical MHC"
    return "primary", "no antibody chain in SAbDab2, no TCR-MHC pair in STCRDab"


def main() -> int:
    for path in (HOLDOUT, SABDAB, STCRDAB, POOL):
        if not path.exists():
            sys.exit(f"{path} is missing. See scripts/download_data.py.")

    sabdab, stcrdab = load_sabdab(), load_stcrdab()
    holdout = pd.read_csv(HOLDOUT, dtype=str, keep_default_na=False)
    kept = holdout[holdout["outcome"] == "ok"].copy()
    notes = pool_annotations()

    rows = []
    for r in kept.itertuples():
        ligand, receptor = chains(r.ligand), chains(r.receptor)
        info = notes.loc[r.code]
        kind, evidence = classify(r.code, ligand, receptor, sabdab, stcrdab, info)
        flags = []

        tcr_any = any((ligand | receptor) & e["tcr"] for e in stcrdab.get(r.code, []))
        if kind == "primary" and tcr_any:
            flags.append("contains a TCR chain but no classical MHC partner")
        if kind == "primary" and "SAbDab" in info.pool_sources:
            flags.append("listed under SAbDab in PPB-Affinity, but no SAbDab2 antibody "
                         "chain among the selected chains")
        if kind != "tcr_pmhc" and "ATLAS" in info.pool_sources:
            flags.append("listed under ATLAS in PPB-Affinity, not classified TCR-pMHC")
        if kind == "primary" and ANTIBODY_WORDS.search(info.pool_names):
            flags.append("antibody-like words in PPB-Affinity names")
        if kind == "primary" and (TCR_WORDS.search(info.pool_names)
                                  or MHC_WORDS.search(info.pool_names)):
            flags.append("TCR or MHC words in PPB-Affinity names")
        if kind == "primary" and r.code not in stcrdab and TCR_WORDS.search(info.pool_names):
            flags.append("not in STCRDab, whose summary file ends in August 2024")
        if kind == "primary":
            # The structure's own molecule names for the selected chains.
            named = [name for name, ids in read_compnd(STRUCTURES / f"{r.code}.pdb")
                     if set(ids) & (ligand | receptor)
                     and (ANTIBODY_WORDS.search(name) or TCR_WORDS.search(name)
                          or MHC_WORDS.search(name))]
            if named:
                flags.append("immune-receptor words in the structure's COMPND records: "
                             + " / ".join(named))

        settled = ""
        if r.code in AUTHOR_SETTLED:
            settled_kind, reason = AUTHOR_SETTLED[r.code]
            if settled_kind != kind:
                sys.exit(f"{r.code}: the rule now gives {kind}, but the author settled it "
                         f"as {settled_kind}. Review before going on.")
            settled = reason

        rows.append({"code": r.code, "complex_type": kind, "evidence": evidence,
                     "flags": "; ".join(flags), "settled_by_author": settled,
                     "ligand": r.ligand,
                     "receptor": r.receptor, "pool_sources": info.pool_sources,
                     "pool_subgroup": info.pool_subgroup,
                     "pool_names": info.pool_names[:200]})

    out = pd.DataFrame(rows)
    out.to_csv(OUT, index=False, encoding="utf-8")

    print(f"hold-out complexes: {len(out)}")
    print(out["complex_type"].value_counts().to_string())
    print("\nagainst the source-of-first-row rule used before:")
    old = kept.set_index("code")["source"].map(
        lambda s: "antibody" if "SAbDab" in s else "tcr_pmhc" if "ATLAS" in s else "primary")
    print(pd.crosstab(old.reindex(out["code"]).values, out["complex_type"].values,
                      rownames=["old rule"], colnames=["new rule"]).to_string())

    flagged = out[out["flags"] != ""]
    settled = flagged[flagged["settled_by_author"] != ""]
    open_ = flagged[flagged["settled_by_author"] == ""]
    print(f"\nflagged: {len(flagged)}, settled by the author: {len(settled)}, "
          f"still open: {len(open_)}")
    for r in settled.itertuples():
        print(f"  {r.code}  {r.complex_type:<9} settled: {r.settled_by_author}")
    for r in open_.itertuples():
        print(f"  {r.code}  {r.complex_type:<9} OPEN: {r.flags}")
        print(f"         names: {r.pool_names[:110]}")

    # An independent check on scripts/resolve_tcr_chains.py: STCRDab's own
    # pairing of TCR, MHC and peptide chains, for the TCR-pMHC complexes whose
    # chains that script assigned.
    mapping = pd.read_csv(TCR_MAPPING, dtype=str, keep_default_na=False)
    mapping = mapping[mapping["status"] == "resolved"].set_index("code")
    agree, disagree, absent = 0, [], []
    for r in out[out["complex_type"] == "tcr_pmhc"].itertuples():
        if r.code not in mapping.index:
            continue
        tcr, pmhc = chains(mapping.loc[r.code, "tcr"]), chains(mapping.loc[r.code, "pmhc"])
        entries = stcrdab.get(r.code, [])
        if not entries:
            absent.append(r.code)
        elif any(tcr == e["tcr"] and e["mhc"] <= pmhc and e["antigen"] & pmhc
                 or tcr == e["tcr"] and e["mhc"] <= pmhc and not e["antigen"]
                 for e in entries):
            agree += 1
        else:
            disagree.append(r.code)
    print(f"\nTCR chains from resolve_tcr_chains.py against STCRDab's pairing:")
    print(f"  agree {agree}   disagree {len(disagree)} {disagree}   "
          f"not in STCRDab {len(absent)} {absent}")

    print(f"\ntable: {OUT.relative_to(ROOT)}")
    print("No metric computed here.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
