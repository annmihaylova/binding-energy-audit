"""Assemble the secondary set of DECISION 1 and score it with PRODIGY.

`DECISION 1`, addition of 15 December 2026. The primary hold-out keeps only the
measurement methods PRODIGY's authors kept. This script builds the set of
complexes measured by the methods they dropped, so that PRODIGY's
accuracy on them can be set beside its accuracy on the reliable methods. The comparison is made inside SKEMPI v2.0 only, as DECISION 1 requires.
The same decision fixes a floor of 15 clusters per group. If no excluded group
clears it, nothing is scored and nothing is compared, which is the outcome
DECISION 1 foresees for fluorescence.

What it does, in this order, each step counted in results/secondary_filter_log.csv:

 1. Keep the PPB-Affinity codes that have at least one row from SKEMPI v2.0.
 2. The primary build's metadata filters, with the method step changed: wild
    type only, a method recorded, not in the Kastritis benchmark, resolution
    3.0 A or better.
 3. Give every code its method group. A code whose surviving rows carry more
    than one group is "mixed" and belongs to no group; a code whose rows are
    all BLI, or all "Other" that DECISION 1b did not assign to the primary set,
    belongs to a group that is not analysed. The rest are either "reliable"
    (SPR, ITC, SP) or one excluded method (IASP, FL, RA, ELISA, ...).
 4. For the excluded codes, the primary build's own steps: one entry per code
    with the KD handling of DECISION 12a, the structure downloaded and
    renumbered (DECISION 20), the structural filters of section 3.2, the
    complex type of DECISION 11a and the benchmark sequence filter of
    DECISION 14.
 5. The near-copy clusters of DECISION 14a, computed over the analysis set and
    the new complexes together, so that a new complex that repeats a primary one
    shares its cluster.
 6. The floor: a group with fewer than 15 clusters is listed and left unscored,
    as DECISION 1 says, so no prediction for it is ever seen.
 7. PRODIGY on the groups that clear the floor.

The reliable comparator is not rebuilt. It is the complexes of the existing
analysis set that have a SKEMPI row and whose every row is reliable; their
predictions come from results/holdout.csv. No metric is computed here.

Usage (after build_holdout, classify_complex_type and check_sequence_overlap):
    .venv/Scripts/python scripts/build_secondary_set.py
"""

from __future__ import annotations

import csv
import re
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_holdout as bh  # noqa: E402
import check_sequence_overlap as overlap  # noqa: E402
import classify_complex_type as classify_module  # noqa: E402
from renumber_structures import count_insertion_codes, renumber  # noqa: E402

ROOT = bh.ROOT
RESULTS = bh.RESULTS
HOLDOUT_TABLE = bh.TABLE                  # results/holdout.csv, the renumbered scoring
ANALYSIS_SET = ROOT / "results" / "holdout_analysis_set.csv"
COMPLEX_TYPES = ROOT / "data" / "complex_types.csv"
RENUMBERED = ROOT / "data" / "structures" / "secondary_renumbered"
OUT = RESULTS / "secondary_set.csv"
LOG = RESULTS / "secondary_filter_log.csv"
GROUPS_OUT = RESULTS / "secondary_groups.csv"

FLOOR_CLUSTERS = 15           # DECISION 1 and 9: the floor, read in clusters
# Method codes that are neither kept nor excluded by the authors' filter, or
# whose rows carry no usable label (DECISION 1a, 1b).
NOT_ANALYSED = {"BLI", "OTHER"}
RELIABLE = "reliable"

SET_FIELDS = [
    "code", "group", "set", "complex_type", "cluster", "ligand", "receptor",
    "sources", "methods", "resolution", "dg_exp", "dg_pred", "ics_total",
    "interface_class", "p_bio", "scored", "note"]


def step(log: list, label: str, keep: pd.Series, frame: pd.DataFrame) -> pd.DataFrame:
    """Keep the rows where `keep` is true, and log how many rows and codes went."""
    kept = frame[keep.loc[frame.index]]
    log.append((label, len(frame) - len(kept),
                frame["code"].nunique() - kept["code"].nunique()))
    return kept


def group_of(method: str, from_lookup: bool) -> str:
    """The method group of one row."""
    if from_lookup or method in bh.RELIABLE_METHODS:
        return RELIABLE
    return method


def select_rows(log: list) -> pd.DataFrame:
    """Steps 1 to 3: the rows that survive, each with its code's single group."""
    df = pd.read_excel(bh.POOL, sheet_name="Sheet1")
    exclusion = {line.strip().upper()
                 for line in bh.EXCLUSION.read_text(encoding="utf-8").splitlines()
                 if line.strip()}
    codes = (df["PDB"].astype("string")
             .str.extract(r"([0-9][A-Za-z0-9]{3})", expand=False).str.upper())
    method = df["Affinity Method"].astype("string").str.upper()
    from_lookup = ((method == "OTHER") & codes.isin(bh.load_lookup_primary())).fillna(False)
    df = df.assign(code=codes, resolution=pd.to_numeric(df["Resolution(Å)"], errors="coerce"),
                   method_upper=method, from_lookup=from_lookup)

    log.append(("start: rows and codes in PPB-Affinity (not removed)",
                len(df), df["code"].nunique()))
    skempi_codes = set(df.loc[df["Source Data Set"].astype("string").str.contains("SKEMPI"),
                              "code"].dropna())
    out = step(log, "code has no SKEMPI v2.0 row", df["code"].isin(skempi_codes), df)
    out = step(log, "wild type only", df["Mutations"].isna(), out)
    out = step(log, "affinity method recorded",
               df["Affinity Method"].notna() & (df["method_upper"] != "UNKNOWN"), out)
    out = step(log, "not in the Kastritis benchmark",
               ~df["code"].isin(exclusion).fillna(False), out)
    out = step(log, f"resolution <= {bh.RESOLUTION_LIMIT} A (DECISION 3)",
               (df["resolution"] <= bh.RESOLUTION_LIMIT).fillna(False), out)

    out = out.assign(group=[group_of(m, bool(f)) for m, f in
                            zip(out["method_upper"], out["from_lookup"])])
    labels = out.groupby("code")["group"].agg(lambda s: sorted(set(s)))
    mixed = {code for code, g in labels.items() if len(g) > 1}
    mixed_list = ";".join(sorted(mixed))
    out = step(log, "mixed-method code: rows in more than one group", ~out["code"].isin(mixed), out)
    print(f"mixed-method codes ({len(mixed)}): {mixed_list}")
    out = step(log, "method group not analysed (BLI, Other)",
               ~out["group"].isin(NOT_ANALYSED), out)
    return out


def renumbered_copy(code: str) -> Path:
    """The structure with no insertion code left (DECISION 20), written once."""
    RENUMBERED.mkdir(parents=True, exist_ok=True)
    target = RENUMBERED / f"{code}.pdb"
    text = bh.download(code).read_text(encoding="latin-1")
    if count_insertion_codes(text) == 0:
        target.write_bytes(bh.download(code).read_bytes())
    else:
        target.write_text(renumber(text)[0], encoding="latin-1", newline="")
    return target


def structural_stage(entries: pd.DataFrame, log: list) -> pd.DataFrame:
    """Step 4, structural filters, as build_holdout.main applies them.

    The same checks in the same order: chains present (after the scFv repair),
    each side at least 30 residues, no modified residue at the interface. A
    complex failing more than one is logged under the first.
    """
    scfv = bh.load_scfv_chains()
    rows, reasons = [], {}
    for entry in entries.to_dict("records"):
        code = entry["code"]
        ligand, receptor = bh.chain_list(entry["ligand"]), bh.chain_list(entry["receptor"])
        if "ATLAS" in str(entry["sources"]):
            sys.exit(f"{code} comes from ATLAS: its chains need the TCR mapping of "
                     f"build_holdout, which this script does not apply.")
        path = renumbered_copy(code)
        facts = bh.inspect(path, ligand, receptor)
        if facts["missing"]:
            repaired = bh.read_scfv_sides(code, ligand, receptor, facts["present"], scfv)
            if repaired:
                ligand, receptor = repaired
                facts = bh.inspect(path, ligand, receptor)
        reason = ""
        if facts["missing"]:
            reason = "annotated chains absent"
        elif min(facts["ligand_residues"], facts["receptor_residues"]) < bh.MIN_RESIDUES_PER_SIDE:
            reason = f"side under {bh.MIN_RESIDUES_PER_SIDE} residues"
        elif facts["modified_at_interface"]:
            reason = "modified residue at the interface"
        if reason:
            reasons.setdefault(reason, []).append(int(entry["n_rows"]))
            continue
        rows.append({**entry, "ligand": ",".join(ligand), "receptor": ",".join(receptor)})
    for reason, rows_of in sorted(reasons.items(), key=lambda kv: -len(kv[1])):
        log.append((f"structural: {reason}", sum(rows_of), len(rows_of)))
    return pd.DataFrame(rows)


def complex_types(entries: pd.DataFrame) -> list[str]:
    """DECISION 11a's rule, applied to the new complexes (step 4)."""
    sabdab, stcrdab = classify_module.load_sabdab(), classify_module.load_stcrdab()
    notes = classify_module.pool_annotations()
    kinds = []
    for r in entries.itertuples():
        kind, _ = classify_module.classify(
            r.code, classify_module.chains(r.ligand), classify_module.chains(r.receptor),
            sabdab, stcrdab, notes.loc[r.code])
        kinds.append(kind)
    return kinds


def sequences(code: str, ligand: list[str], receptor: list[str]):
    """The sides as the overlap script reads them: the benchmark comparison uses
    chains of 10 residues or more, the grouping those of 5 or more."""
    path = overlap.HOLDOUT / f"{code}.pdb"
    wanted = set(ligand + receptor)
    seqs = overlap.chain_sequences(path, wanted)
    every = {c: s for c, s in overlap.all_chain_sequences(path).items()
             if c in wanted and len(s) >= overlap.CLUSTER_MIN_CHAIN_LENGTH}
    return ([seqs[c] for c in ligand if c in seqs], [seqs[c] for c in receptor if c in seqs]), \
           ([every[c] for c in ligand if c in every], [every[c] for c in receptor if c in every])


def score(code: str, ligand: list[str], receptor: list[str]) -> dict:
    """PRODIGY and PRODIGY-CRYSTAL on the two partners, as build_holdout does."""
    path = bh.write_selected(RENUMBERED / f"{code}.pdb", ligand + receptor)
    result = {"interface_class": "", "p_bio": "", "dg_pred": "", "ics_total": ""}
    ok, out = bh.run(bh.tool("prodigy_cryst"), path, ligand, receptor)
    if ok:
        match = re.search(r"Class:\s+(BIO|XTAL)\s+([\d.]+)", out)
        if match:
            result.update(interface_class=match.group(1), p_bio=float(match.group(2)))
    ok, out = bh.run(bh.tool("prodigy"), path, ligand, receptor,
                     ("--distance-cutoff", str(bh.CONTACT_CUTOFF_ANGSTROM), "-s"))
    if not ok:
        sys.exit(f"{code}: PRODIGY failed: {out}")
    match = re.search(r"Predicted binding affinity \(kcal\.mol-1\):\s*(-?\d+(?:\.\d+)?)", out)
    contacts = re.search(bh.PRODIGY_FEATURES["ics_total"], out)
    if not match or not contacts:
        sys.exit(f"{code}: PRODIGY output incomplete")
    result.update(dg_pred=float(match.group(1)), ics_total=float(contacts.group(1)))
    return result


def main() -> int:
    log: list = []
    rows = select_rows(log)

    # The comparator: analysis-set codes that survived steps 1 to 3 as reliable.
    analysis = pd.read_csv(ANALYSIS_SET)
    types = pd.read_csv(COMPLEX_TYPES, dtype=str, keep_default_na=False).set_index("code")
    holdout = pd.read_csv(HOLDOUT_TABLE, dtype=str, keep_default_na=False).set_index("code")
    group_by_code = rows.groupby("code")["group"].first()
    comparator = [c for c in analysis.code if group_by_code.get(c) == RELIABLE
                  and "SKEMPI" in holdout.loc[c, "sources"]]
    skempi_in_analysis = [c for c in analysis.code if "SKEMPI" in holdout.loc[c, "sources"]]
    print(f"analysis-set codes with a SKEMPI row: {len(skempi_in_analysis)}; "
          f"in the reliable comparator: {len(comparator)}")
    lost = sorted(set(skempi_in_analysis) - set(comparator))
    print(f"  left out of the comparator (mixed-method or other): {len(lost)} {lost}")
    log.append(("analysis-set codes with a SKEMPI row not in the comparator",
                0, len(lost)))

    candidates = rows[~rows["group"].eq(RELIABLE)]
    entries = bh.collapse(candidates, log)
    # `collapse` takes its method from the first row; every row of a code carries
    # the same group here, so that is the group.
    entries["group"] = entries["code"].map(group_by_code)
    after_metadata = Counter(entries["group"])
    print(f"excluded-method codes after the metadata filters: {len(entries)}  "
          + str(dict(after_metadata)))

    entries = structural_stage(entries, log)
    after_structural = Counter(entries["group"])
    entries["complex_type"] = complex_types(entries)

    # DECISION 14: a complex matching a benchmark complex on both sides at 90%.
    references, unchecked = overlap.load_references()
    if unchecked:
        print(f"benchmark entries left unchecked: {len(unchecked)}")
    sides, cluster_sides, matched = {}, {}, []
    for e in entries.itertuples():
        side, cluster_side = sequences(e.code, e.ligand.split(","), e.receptor.split(","))
        sides[e.code], cluster_sides[e.code] = side, cluster_side
        best = max(overlap.complex_identity(side[0], side[1], ref["sides"])
                   for ref in references.values())
        if best >= overlap.REMOVE_AT:
            matched.append(e.code)
    log.append((overlap.LOG_LABEL,
                int(entries[entries.code.isin(matched)]["n_rows"].sum()), len(matched)))
    entries = entries[~entries.code.isin(matched)].reset_index(drop=True)
    print(f"removed as benchmark complexes by sequence: {len(matched)} {matched}")
    removed_by_group = Counter(group_by_code[c] for c in matched)
    print(f"  by group: {dict(removed_by_group)}")

    # DECISION 14a, over the analysis set and the new complexes together.
    for code in analysis.code:
        t = types.loc[code]
        _, cluster_sides[code] = sequences(code, t["ligand"].split(","), t["receptor"].split(","))
    together = {c: cluster_sides[c] for c in list(analysis.code) + list(entries.code)}
    print("grouping the analysis set and the new complexes together (a few minutes)...")
    cluster = overlap.group_near_copies(together)
    old_of = dict(zip(analysis.code, analysis.cluster))
    joined = sum(1 for new in set(cluster[c] for c in analysis.code)
                 if len({old_of[c] for c in analysis.code if cluster[c] == new}) > 1)
    print(f"  analysis-set clusters merged by the new complexes: {joined}")

    table = []
    for code in comparator:
        h = holdout.loc[code]
        table.append({"code": code, "group": RELIABLE, "set": "comparator",
                      "complex_type": types.loc[code, "complex_type"],
                      "cluster": cluster[code], "ligand": h["ligand"], "receptor": h["receptor"],
                      "sources": h["sources"], "methods": h["methods"],
                      "resolution": h["resolution"], "dg_exp": h["dg_exp"],
                      "dg_pred": h["dg_pred"], "ics_total": h["ics_total"],
                      "interface_class": h["interface_class"], "p_bio": h["p_bio"],
                      "scored": "yes", "note": "from results/holdout.csv"})
    for e in entries.to_dict("records"):
        table.append({"code": e["code"], "group": e["group"], "set": "excluded",
                      "complex_type": e["complex_type"], "cluster": cluster[e["code"]],
                      "ligand": e["ligand"], "receptor": e["receptor"],
                      "sources": e["sources"], "methods": e["methods"],
                      "resolution": e["resolution"], "dg_exp": e["dg_exp"],
                      "dg_pred": "", "ics_total": "", "interface_class": "",
                      "p_bio": "", "scored": "no", "note": ""})
    frame = pd.DataFrame(table)

    # The floor, before any prediction exists for a new group.
    group_rows = []
    for name, part in frame.groupby("group"):
        clusters = part["cluster"].nunique()
        by_type = part.groupby("complex_type")["cluster"].nunique().to_dict()
        passes = clusters >= FLOOR_CLUSTERS
        group_rows.append({"group": name, "set": part["set"].iloc[0],
                           "after_metadata_filters": after_metadata.get(name, ""),
                           "after_structural_filters": after_structural.get(name, ""),
                           "codes": len(part), "clusters": clusters,
                           **{f"clusters_{t}": by_type.get(t, 0)
                              for t in ("antibody", "tcr_pmhc", "primary")},
                           "clears_floor": "yes" if passes else "no"})
        print(f"  {name:<9} {len(part):>4} complexes in {clusters:>3} clusters  "
              f"{'clears' if passes else 'BELOW'} the floor of {FLOOR_CLUSTERS}")
    groups = pd.DataFrame(group_rows)
    groups.to_csv(GROUPS_OUT, index=False)

    # Step 7: PRODIGY, only where the floor is cleared.
    passing = set(groups.loc[groups.clears_floor == "yes", "group"])
    frame["dg_pred"] = frame["dg_pred"].astype(object)
    for i, r in frame.iterrows():
        if r["set"] != "excluded":
            continue
        if r["group"] not in passing:
            frame.at[i, "note"] = "group below the floor of 15 clusters; not scored"
            continue
        result = score(r["code"], r["ligand"].split(","), r["receptor"].split(","))
        for key, value in result.items():
            frame.at[i, key] = value
        frame.at[i, "scored"] = "yes"
    frame = frame.drop(columns=[c for c in frame.columns if c not in SET_FIELDS])
    frame[SET_FIELDS].to_csv(OUT, index=False)

    with LOG.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["step", "rows_removed", "codes_removed"])
        writer.writerows(log)
    print("\nFILTER LOG                                                rows    codes")
    for n, (label, rows_removed, codes_removed) in enumerate(log):
        sign = "" if n == 0 else "-"
        print(f"  {label:<56} {sign}{rows_removed:>6} {sign}{codes_removed:>6}")
    print(f"\ntables: {OUT.relative_to(ROOT)}, {GROUPS_OUT.relative_to(ROOT)}, "
          f"{LOG.relative_to(ROOT)}")
    print("No metric computed here.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
