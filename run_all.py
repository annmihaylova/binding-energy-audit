"""Reproduce every number and figure in this repository, from the raw data up.

`CLAUDE.md` requires that one command regenerate everything. This is that
command. It runs the scripts of `scripts/` in the only order their inputs allow,
stops at the first failure, and says how to carry on from there.

    .venv/Scripts/python run_all.py              # everything, in order
    .venv/Scripts/python run_all.py --list       # the plan and what it costs
    .venv/Scripts/python run_all.py --from part_a_holdout
    .venv/Scripts/python run_all.py --only part_a_holdout stratification
    .venv/Scripts/python run_all.py --skip part_b_learning_curve

A full run takes the better part of a day, most of it in three steps: the
Part B head-to-head, its learning curve, and the Part C error model. The
estimates below are what those steps actually took on the author's laptop, and
are there to set expectations rather than to promise anything.

`data/raw/` is not committed. Two of its files cannot be fetched by script,
because the publishers refuse automated requests, so on a fresh machine step 1
stops and tells you what to download by hand. Nothing after it can run until
that is done.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCRIPTS = ROOT / "scripts"


@dataclass(frozen=True)
class Step:
    name: str          # the script, without .py
    what: str          # one line, what it is for
    cost: str          # rough wall-clock, measured unless marked otherwise
    network: bool = False
    args: tuple[str, ...] = ()        # command-line arguments, if the step needs any
    label: str | None = None          # set when one script runs twice, so that
                                      # --only, --from and --skip can name each run

    @property
    def key(self) -> str:
        """What --only, --from and --skip call this step."""
        return self.label or self.name


# The order is the one the inputs force: a script may only read what an earlier
# one has written. The comments name the decision each step carries out.
STEPS: tuple[Step, ...] = (
    Step("download_data", "fetch and verify the raw data against its checksums", "minutes", True),
    Step("build_exclusion_set", "the 143-code exclusion list (DECISION 1)", "seconds"),
    Step("reproduce_training_set", "Part A step 2: PRODIGY over its own 81 complexes", "minutes"),
    Step("resample_training_fit", "optimism of the published fit, and non-cognate", "minutes"),
    Step("training_set_composition", "spread of measured affinity by complex type", "seconds"),
    Step("irmsd_error_correlation", "i_rmsd against error, in-sample", "seconds"),
    Step("survey_holdout_source", "what the hold-out can draw on", "seconds"),
    Step("pilot_holdout", "the 60-complex pilot behind DECISION 12", "minutes", True),
    Step("resolve_tcr_chains", "TCR-pMHC chains read from the structures", "minutes", True),
    # DECISION 20 runs the build twice. The first pass downloads every structure
    # and scores the files as RCSB deposits them; those figures are the ones the
    # write-up reports beside the primary ones. The renumbering then needs those
    # downloads, and the second pass scores what it produced.
    Step("build_holdout", "DECISION 20: download the structures and score them as deposited",
         "tens of minutes", True, ("--structures", "deposited"), "build_holdout_as_deposited"),
    Step("renumber_structures", "DECISION 20: remove the insertion codes PRODIGY deletes",
         "about 10 seconds"),
    Step("build_holdout", "assemble the hold-out, on the renumbered structures; "
         "computes no metric", "tens of minutes", True),
    Step("classify_complex_type", "DECISION 11a: antibody, TCR-pMHC, primary", "minutes"),
    Step("measure_modified_residue_bias", "DECISION 13 residual", "minutes"),
    Step("check_sequence_overlap", "DECISION 14 and 14a: remove near-copies, group the rest",
         "about 20 minutes", True),
    Step("build_secondary_set", "DECISION 1 addition: the methods the authors excluded, "
         "assembled; scores only a group that clears the floor", "a few minutes", True),
    Step("crystal_substitutions", "DECISION 1c: substitutions and their distance to the interface",
         "minutes"),
    Step("head_to_head_power", "DECISION 5: what difference in MAE can be detected", "seconds"),
    Step("part_c_power", "DECISION 6: what correlation Part C can detect", "seconds"),
    Step("part_a_holdout", "Part A: PRODIGY scored on the hold-out", "about 30 seconds"),
    Step("part_a_holdout", "DECISION 20: the same figures on the structures as deposited",
         "about 30 seconds", False, ("--structures", "deposited"),
         "part_a_holdout_as_deposited"),
    Step("stratification", "DECISION 9 and 9a: PRODIGY's error by stratum", "about 15 seconds"),
    Step("part_a_offset", "section 3.6, DECISION 18: the per-type offset", "about 10 seconds"),
    Step("part_a_class_baseline", "post hoc control for section 3.6: the class mean and "
         "median on the same folds", "about 10 seconds"),
    Step("part_a_mechanism", "section 3.7, DECISION 19: where the offset comes from, and "
         "the post hoc split of it", "about 30 seconds"),
    Step("tcr_cluster_robustness", "DECISION 14b: the TCR figures with peptide "
         "variants grouped together", "about 2 minutes"),
    Step("fs2_features", "FS2 features of DECISION 16; fetches the 81 from RCSB",
         "tens of minutes", True),
    Step("part_b_head_to_head", "Part B, FS1 and FS2: the nested cross-validation",
         "about 2 hours"),
    Step("part_b_influence", "Part B, post hoc: what single complexes carry of each "
         "model's difference from PRODIGY", "about 10 minutes"),
    Step("part_b_learning_curve", "Part B learning curve, exploratory", "about 5 hours"),
    Step("sensitivity_features", "DECISION 7: BSA, contact density and cluster count for the "
         "ten-feature set", "about 5 minutes"),
    Step("part_c_error_model", "Part C: the error model, three runs", "several hours"),
    Step("part_c_ten_features", "Part C: DECISION 7, the ten-feature sensitivity run",
         "about 20 minutes"),
    Step("part_c_pooling_check", "Part C, post hoc: what pooling the test folds does to "
         "the endpoint", "about 5 minutes"),
    Step("part_c_entropy", "Part C: DECISION 17, the measured-entropy check", "about 30 seconds"),
)

BY_NAME = {step.key: step for step in STEPS}


def check_scripts_exist() -> list[str]:
    """Every step must name a script, and every script must be a step."""
    missing = [s.key for s in STEPS if not (SCRIPTS / f"{s.name}.py").exists()]
    on_disk = {p.stem for p in SCRIPTS.glob("*.py")} - {"__init__"}
    unlisted = sorted(on_disk - {s.name for s in STEPS})
    problems = []
    if missing:
        problems.append(f"listed here but not in scripts/: {', '.join(missing)}")
    if unlisted:
        problems.append(f"in scripts/ but not listed here: {', '.join(unlisted)}")
    return problems


def choose(args: argparse.Namespace) -> list[Step]:
    steps = list(STEPS)
    if args.only:
        unknown = [n for n in args.only if n not in BY_NAME]
        if unknown:
            raise SystemExit(f"unknown step: {', '.join(unknown)}")
        steps = [s for s in steps if s.key in args.only]
    elif args.start:
        if args.start not in BY_NAME:
            raise SystemExit(f"unknown step: {args.start}")
        at = [s.key for s in steps].index(args.start)
        steps = steps[at:]
    if args.skip:
        unknown = [n for n in args.skip if n not in BY_NAME]
        if unknown:
            raise SystemExit(f"unknown step: {', '.join(unknown)}")
        steps = [s for s in steps if s.key not in args.skip]
    return steps


def show(steps: list[Step]) -> None:
    width = max(len(s.key) for s in steps)
    print(f"{len(steps)} steps, in order:\n")
    for i, step in enumerate(steps, 1):
        net = " [network]" if step.network else ""
        print(f"  {i:2d}. {step.key:{width}}  {step.cost:<18}{net}\n"
              f"      {step.what}")
    print("\nCosts are rough wall-clock on the author's laptop, not a promise.")


def run(steps: list[Step]) -> int:
    print(f"{len(steps)} steps. Python: {sys.executable}\n")
    started = time.time()
    done: list[tuple[str, float]] = []

    for i, step in enumerate(steps, 1):
        head = f"[{i}/{len(steps)}] {step.key}"
        print(f"\n{'=' * 78}\n{head}  —  {step.what}\n{'=' * 78}", flush=True)
        at = time.time()
        finished = subprocess.run(
            [sys.executable, "-X", "utf8", str(SCRIPTS / f"{step.name}.py"),
             *step.args],
            cwd=ROOT)
        took = time.time() - at
        if finished.returncode != 0:
            print(f"\n{'=' * 78}")
            print(f"{step.key} exited with {finished.returncode} after {minutes(took)}.")
            print("Nothing after it was run, because every later step reads what it writes.")
            if step.key == "download_data":
                print("On a fresh machine this is expected: two raw files have to be\n"
                      "fetched by hand. The step above says which, and where from.")
            print(f"Fix it, then carry on with:\n"
                  f"  {Path(sys.executable).name} run_all.py --from {step.key}")
            report(done, time.time() - started)
            return finished.returncode
        done.append((step.key, took))
        print(f"\n-- {step.key} finished in {minutes(took)}", flush=True)

    print(f"\n{'=' * 78}\nAll {len(steps)} steps finished.")
    report(done, time.time() - started)
    return 0


def minutes(seconds: float) -> str:
    if seconds < 90:
        return f"{seconds:.0f} s"
    if seconds < 5400:
        return f"{seconds / 60:.1f} min"
    return f"{seconds / 3600:.2f} h"


def report(done: list[tuple[str, float]], total: float) -> None:
    if not done:
        return
    width = max(len(name) for name, _ in done)
    print("\ntime per step, slowest first:")
    for name, took in sorted(done, key=lambda pair: -pair[1]):
        print(f"  {name:{width}}  {minutes(took):>9}")
    print(f"  {'total':{width}}  {minutes(total):>9}")


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Regenerate every number and figure in this repository.")
    parser.add_argument("--list", action="store_true",
                        help="print the plan and what each step costs, run nothing")
    parser.add_argument("--from", dest="start", metavar="STEP",
                        help="start at this step and run the rest")
    parser.add_argument("--only", nargs="+", metavar="STEP",
                        help="run only these steps, in the pipeline's order")
    parser.add_argument("--skip", nargs="+", metavar="STEP",
                        help="run everything except these")
    parser.add_argument("--dry-run", action="store_true",
                        help="print what would run, run nothing")
    args = parser.parse_args()

    problems = check_scripts_exist()
    if problems:
        print("The step list and scripts/ disagree. Fix run_all.py before trusting it:")
        for line in problems:
            print(f"  {line}")
        return 2

    steps = choose(args)
    if not steps:
        print("nothing selected")
        return 1
    if args.list or args.dry_run:
        show(steps)
        return 0
    return run(steps)


if __name__ == "__main__":
    raise SystemExit(main())
