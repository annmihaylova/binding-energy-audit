"""Fetch the raw data into data/raw/ and verify it against known checksums.

data/raw/ is not committed. This script plus the checksums below are what make
the contents reproducible.

Five files download automatically: two from the PRODIGY site, PPB-Affinity from
Zenodo, and the SAbDab2 and STCRDab summaries. Two have to be fetched by hand:
the eLife supplement, because eLife serves an anti-bot challenge to scripted
requests, and the Kastritis benchmark table, which Wiley refuses likewise. This
script will not pretend otherwise.

Usage:
    .venv/Scripts/python scripts/download_data.py
"""

from __future__ import annotations

import gzip
import hashlib
import shutil
import sys
import urllib.request
from pathlib import Path

RAW = Path(__file__).resolve().parent.parent / "data" / "raw"

# SHA-256 recorded 2026-11-27 from the copies the project was built on.
AUTOMATIC = {
    "PRODIGY_dataset.csv": (
        "https://wenmr.science.uu.nl/prodigy/static/PRODIGY_dataset.csv",
        "e4dbf11687f48d6b4ca8bbaa1f01eed58ab1f5acdd9dd605dad24e045855bb14",
        6487,
        "The cleaned dataset of 81 complexes: contacts by class, NIS, measured "
        "and predicted dG, experimental method, functional class, chains.",
    ),
    "PRODIGYdataset.tgz": (
        "https://wenmr.science.uu.nl/prodigy/static/PRODIGYdataset.tgz",
        "040e2a7ce82cca59ec4490adbf7c3276975b6c7d386e3f5f62aa949fa12bcecb",
        19814400,
        "The 81 bound structures. All chains are renamed to A and B, so PRODIGY "
        "is always called with --selection A B.",
    ),
    "PPB-Affinity.xlsx": (
        "https://zenodo.org/api/records/14271435/files/PPB-Affinity.xlsx/content",
        "d015d8170959f546ae3bf7adf33c711a308ad8691cef0b151f95bdf3982f148e",
        1205040,
        "Candidate pool for the hold-out: 12062 rows over 3032 PDB codes, pooled "
        "from SKEMPI v2.0, PDBbind v2020, SAbDab, Affinity Benchmark v5.5 and "
        "ATLAS. Zenodo record 14271435, CC-BY-4.0. Only the spreadsheet is "
        "fetched; the 3.1 GB PDB archive in the same record is not needed.",
    ),
    # DECISION 11a: complex type is assigned from these two. Both are live
    # databases; the checksums pin the snapshots downloaded on 2026-11-28, and a
    # later download is expected to differ. If it does, keep the recorded copy or
    # re-run scripts/classify_complex_type.py and compare before using a new one.
    "sabdab2/sabdab_summary_all.csv": (
        "https://sabdab.opig.stats.ox.ac.uk/api/download/all-summary",
        "b663dec438240d97a1c6a675185303af7096d9c56d4db74ab3b4ecfe3b040eb3",
        17680714,
        "SAbDab2 summary of every antibody instance in the PDB, one row per "
        "antibody instance, author chain identifiers. Updated weekly; snapshot "
        "of 2026-11-28 (latest deposition 2026-11-02). CC-BY 4.0.",
    ),
    "stcrdab/stcrdab_summary_all.tsv": (
        "https://opig.stats.ox.ac.uk/webapps/stcrdab-stcrpred/summary/all",
        "98588365b72de9e8b755ad0b862f5b57ad1bc78886cd6644adf191afe0ae34bd",
        344768,
        "STCRDab summary of every TCR structure: TCR, antigen and MHC chains per "
        "row. The server reports the file as last modified 2024-09-09, and its "
        "latest deposition is 2024-08-21, so later structures are absent. No "
        "licence is stated on the site.",
    ),
}

MANUAL = {
    "elife-07454-supp4-v4.csv": (
        "https://elifesciences.org/articles/07454",
        "510a3eff10464ccf8aed87f42570acd2da6db5d9958f050c53e412ec289a2512",
        10212,
        "Supplementary file 4: the 79-complex subset with i_rmsd and the "
        "predictions of 15 other scoring functions. Open the article page, go "
        "to the supplementary files and download Supplementary file 4.",
    ),
    "kastritis2011_benchmark.tsv": (
        "https://onlinelibrary.wiley.com/doi/10.1002/pro.580",
        "44f13b5c3b7060e44a8197a8510e393bf83e50e8ffbed6d2f2f55a8c711066a3",
        8457,
        "The 144-entry affinity benchmark, which is the exclusion set for the "
        "hold-out. Transcribed from the Supporting Information file "
        "PRO_580_sm_suppinfo.doc on the article page; Wiley refuses scripted "
        "requests for it, so it has to be opened in a browser. Columns kept: "
        "complex with chains, PDB code, class, Kd, dG, i_rmsd, dASA, method, "
        "temperature, pH. Verified by containing all 81 complexes PRODIGY was "
        "fit on, and by its three bounded-Kd rows being exactly the three the "
        "eLife paper names as removed for a non-unique dG.",
    ),
}


def fetch(url: str, target: Path) -> None:
    """Download url to target, undoing gzip compression applied in transit.

    The PRODIGY site sends PRODIGYdataset.tgz with the header
    `Content-Encoding: gzip`. A browser undoes that encoding and saves the
    19.8 MB tar archive, which is the file the checksum above was recorded
    from. `urllib` does not: it saved the 5.6 MB of compressed bytes as they
    arrived, so on a fresh machine this step could never pass its own check
    (found by a check on 2026-12-26). The header is honoured here
    the way a browser honours it. Files sent without it are written as they
    arrive.
    """
    with urllib.request.urlopen(url) as response:
        compressed = response.headers.get("Content-Encoding", "").lower() == "gzip"
        source = gzip.GzipFile(fileobj=response) if compressed else response
        with target.open("wb") as out:
            shutil.copyfileobj(source, out)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def check(path: Path, expected_hash: str, expected_size: int) -> bool:
    """True if the file is present and byte-identical to what we recorded."""
    if not path.exists():
        return False
    actual_size = path.stat().st_size
    if actual_size != expected_size:
        print(f"    size mismatch: {actual_size} bytes, expected {expected_size}")
        return False
    actual_hash = sha256(path)
    if actual_hash != expected_hash:
        print(f"    checksum mismatch:\n      got      {actual_hash}"
              f"\n      expected {expected_hash}")
        return False
    return True


def main() -> int:
    RAW.mkdir(parents=True, exist_ok=True)
    problems = []

    for name, (url, want_hash, want_size, note) in AUTOMATIC.items():
        path = RAW / name
        print(f"{name}")
        if check(path, want_hash, want_size):
            print("    already present and verified")
            continue
        print(f"    downloading from {url}")
        path.parent.mkdir(parents=True, exist_ok=True)
        # The download goes to a temporary name and takes the real one only
        # after the checksum passes. Later scripts check only that the file
        # exists, so a download cut off halfway must never sit under the real
        # name. An older file that failed the check is removed for the same
        # reason before the new attempt.
        partial = path.with_name(path.name + ".part")
        path.unlink(missing_ok=True)
        try:
            fetch(url, partial)
        except Exception as exc:                      # noqa: BLE001
            partial.unlink(missing_ok=True)
            print(f"    download failed: {exc}")
            problems.append(name)
            continue
        if check(partial, want_hash, want_size):
            partial.replace(path)
            print("    downloaded and verified")
        else:
            # Moved aside so that no later script can read it by accident: they
            # find the file missing and stop, rather than run on other data.
            aside = path.with_name(path.name + ".mismatch")
            partial.replace(aside)
            print("    downloaded but does NOT match the recorded checksum.")
            print(f"    Moved to {aside.name}. The file upstream may have changed "
                  "(SAbDab2 is updated weekly); do not use it until this is understood.")
            problems.append(name)

    for name, (where, want_hash, want_size, note) in MANUAL.items():
        path = RAW / name
        print(f"{name}")
        if check(path, want_hash, want_size):
            print("    already present and verified")
            continue
        print(f"    MISSING. Download it by hand from {where}")
        print(f"    {note}")
        print(f"    then save it as {path}")
        problems.append(name)

    if problems:
        print(f"\nunresolved: {', '.join(problems)}")
        return 1
    print("\nall raw data present and matching the recorded checksums")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
