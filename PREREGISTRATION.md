# Preregistration

**Project:** binding-energy-audit — auditing PRODIGY outside its training set.
**Author:** Anna Mikhailova.
**Drafted:** 2026-11-26.
**Status:** DRAFT. All thirty-four decisions are settled — `DECISION 1`, `DECISION 1a`,
`DECISION 1b`, `DECISION 1c`, `DECISION 2`, `DECISION 3`, `DECISION 4`, `DECISION 5`,
`DECISION 5a`, `DECISION 6`, `DECISION 6a`, `DECISION 6b`, `DECISION 7`, `DECISION 8`, `DECISION 8a`, `DECISION 9`, `DECISION 9a`, `DECISION 10`, `DECISION 11`,
`DECISION 11a`, `DECISION 12`, `DECISION 12a`, `DECISION 13`, `DECISION 14`,
`DECISION 14a`, `DECISION 14b`,
`DECISION 15`, `DECISION 15a`, `DECISION 16`, `DECISION 17`, `DECISION 17a`, `DECISION 18`, `DECISION 19`,
`DECISION 20` — and none remain open.
The hold-out is assembled and split by complex type (`DECISION 11a`): 297 antibody-antigen,
54 TCR-pMHC, 78 primary, after `DECISION 1c` removed 12 primary complexes whose papers did
not support the recorded affinity. `DECISION 14` removes 50 near-copies of benchmark
complexes, which leaves 277, 54 and 48, 379 in all, and groups the rest for resampling.
The design of Parts A and B is complete (`DECISION 16`, 2026-12-05, closed what Part B had
left unsaid). *Updated 2026-12-07:* the three terms Part C had left undefined — how
complex type is encoded and permuted, what counts as agreement in section 5.3, and what
counts as an importance above zero in section 6.2 — are fixed in `DECISION 6b`, together
with a fourth found while writing them: how the direction of a feature is measured.
*Updated 2026-12-08:* `DECISION 17` adds one check to Part C, of section 6.2's
prediction against a measured entropic term on the ITC subset of the analysis set,
with its quantity, set, endpoint, temperature rule and stopping threshold fixed
before any enthalpy value was read. *Updated again 2026-12-08:* `DECISION 17a` fixes
three extraction cases `DECISION 17` did not foresee — values printed only in a figure,
values in a paper's supplement, and values the paper itself makes doubtful — after the
enthalpies in text and tables had been read and before any endpoint was computed.
*Updated 2026-12-09:* `DECISION 14a` repairs the grouping rule, which could not see the
peptide of a pMHC complex and so merged 23 TCR-pMHC complexes of 19 different antigens
into one resampling group. No complex enters or leaves the hold-out; the figures it
moves are reported beside the figures they replace. `DECISION 18` adds one further
check, of whether the systematic error Part A found on TCR-pMHC complexes can be
removed by a constant, and `DECISION 19` one more, of whether the relationship
between interface size and measured affinity accounts for that offset.
*Updated 2026-12-09, later the same day:* `DECISION 20` repairs a flaw in the scoring
pipeline found in review — PRODIGY silently deletes residues carrying an insertion
code, which affects the hold-out and not the renumbered training archive.

## How this document works

This file is committed and pushed **before any hold-out result exists**. Nothing is
run on the hold-out, and no hold-out metric is reported, until that push has happened.

Every `DECISION` below must be resolved before the step it governs. Options are listed
where earlier analysis narrowed them; listing an option is not choosing it.

If a decision changes after this file is pushed, it changes in **its own commit**, with
the reason written in the commit message and a line added to the change log at the
bottom. Changing a decision is allowed. Changing it silently is not.

---

## 1. Inputs established before preregistration

These are facts, not decisions. They were verified against primary sources before this
file was written, and they are what the design below rests on.

### 1.1 The PRODIGY training set

The published model (Model 6) was fit on the **cleaned dataset of 81 complexes**, not on
144. Source: Vangone & Bonvin, eLife 2015;4:e07454, page 4 and Table 3.

Sample chain: 144 (Kastritis 2011 benchmark) → 122 (ambiguous Kd and interface gaps
removed) → **81** (unreliable measurement methods removed) → 79 (subset used only for
comparison against other published methods).

Composition of the 81 by experimental method, counted directly from the dataset file:

| Method | n |
|---|---|
| SPR | 39 |
| ITC | 20 |
| spectroscopy | 14 |
| stopped-flow | 8 |

This resolves the discrepancy between the paper's body text (SPR 40, ITC 19) and Table 1
(SPR 39, ITC 20): the body text describes the 122, Table 1 describes the 81.

### 1.2 The model equation

Model 6 is taken from **Equation 2** of the paper, not from Table 3. The two disagree in
the third and fourth decimal place, and Equation 2 is the one that generated the
published predictions: recomputing the dataset's own `DG_pred` column from Equation 2
reproduces it to within **0.05 kcal/mol** across all 81 complexes.

```
dG_calc =  0.09459 * ICs_charged/charged
         + 0.10007 * ICs_charged/apolar
         - 0.19577 * ICs_polar/polar
         + 0.22671 * ICs_polar/apolar
         - 0.18681 * %NIS_apolar
         - 0.13810 * %NIS_charged
         + 15.9433
```

The coefficient on `%NIS_charged` is **0.13810**. Some secondary renderings of this
equation print 0.3810; that value is wrong and produces errors of several kcal/mol.

### 1.3 Contact definition

Contacts are computed at a **5.5 A** cut-off. Table 1 of the paper uses 4.0 A; every
result from Figure 2 onward, including Model 6, uses 5.5 A. The code fixes 5.5 A and
says so in a comment.

### 1.4 Structures

The authors' structure archive contains 81 PDB files in which **all chains have been
renamed to A and B**, regardless of the original chain identifiers. PRODIGY is therefore
called with `--selection A B` for every complex. The `Interacting_chains` column of the
dataset table records the original chain grouping and **must not** be passed to PRODIGY
as a selection argument. It remains usable as metadata for stratification.

### 1.5 Known in-sample values, for use as benchmarks

All computed on the 81-complex training set. These are in-sample numbers and are
labelled as such wherever they appear. Their purpose is to give the hold-out tests a
reference point that is known in advance — which is unusual and worth exploiting.

| Quantity | Value |
|---|---|
| Pearson R, published predictions vs measured | 0.737 (MAE 1.41, RMSE 1.88) |
| Pearson R, same six terms refit, in-sample | 0.736 (RMSE 1.88) |
| Pearson R, leave-one-out | 0.654 (MAE 1.56, RMSE 2.12) |
| Pearson R, 4-fold repeated 10x | 0.636 (MAE 1.60, range over repeats 0.584–0.683) |
| Optimism, in-sample minus honest resampling | 0.08 (LOO) to 0.10 (4-fold) |
| **Part A's comparator: leave-one-out on the 69 complexes outside classes A and AB** | **0.642 (MAE 1.63, RMSE 2.21)** |
| 4-fold repeated 10x on those same 69 | 0.622 (MAE 1.67, range over repeats 0.566–0.681) |
| Spearman(i_rmsd, abs error), 79-complex subset | 0.034, 95% CI [-0.187, +0.253] (predictions from eLife supplementary file 4; with the Model 6 predictions of the 81-complex table, 0.011, CI [-0.206, +0.225]) |
| Non-cognate complexes predicted stronger than measured | 8 of 8 |
| Mean signed error, non-cognate minus rest | +1.97 kcal/mol, 95% CI [+0.93, +3.17] |

Every row is reproduced by a script in `scripts/`: `reproduce_training_set.py` for the
first, `resample_training_fit.py` for the resampling and non-cognate rows,
`irmsd_error_correlation.py` for the i_rmsd row. The i_rmsd subset of 79 is the one in
supplementary file 4 (1DE4 and 1M10 are absent from it); that file carries its own
predictions, which differ from the 81-complex table's by up to 1.08 kcal/mol (1VFB), so
both versions are given. Both are indistinguishable from zero.

Two consequences the design must respect:

- Roughly 0.08–0.10 of any observed drop from the published 0.737 is **optimism, not
  distribution shift**. The hold-out comparison is made against an honest resampling
  figure, not against 0.737, and the README says which.
- The non-cognate result was found by inspecting nine functional classes, not predicted
  in advance. Its exact two-sided sign-test p is 0.0078; with nine classes on the table a
  conservative Bonferroni bound is approximately 0.07. It is therefore treated below as a
  **hypothesis to be tested on the hold-out**, never as an established finding.
  *Amended 2026-12-05 by `DECISION 8a`:* the NC class is defined in Kastritis et al. 2011,
  Table II, as the less affine member of a pair of closely related complexes. The result
  is largely a consequence of that definition, and the hold-out test is withdrawn.

---

## 2. Track

**Settled by project rules (`CLAUDE.md`), not open:** this project works on **dG only**.
dG and ddG are never mixed or compared directly. SKEMPI, if used at all, supplies
measurement-method and temperature metadata only; its ddG values do not enter any
analysis.

---

## 3. Part A — the hold-out

### 3.1 Exclusion set

Every complex in the **full 144-complex Kastritis 2011 benchmark** is excluded from the
hold-out, not only the 81 used to fit Model 6.

Reason: the benchmark is the set the model was developed from, and not only its last 81
informed it. In the eLife paper, 22 entries were removed first, those with an ambiguous Kd
(1NSN, 1UUG, 1IQD) and those with gaps at the interface, before any contact was counted.
On the remaining 122 the authors scanned the contact cut-off from 3 to 20 A and compared
correlations by measurement method (their Figure 1 and Table 1); inhibition-assay and
fluorescence entries, whose correlations were near zero, were dropped with methods that had
only a few entries, leaving 81. The AIC selection and the coefficients of Model 6 use
the 81 only. So 41 entries outside the training set informed design choices, and
excluding only the 81 would leave them in. The 22 removed first informed nothing; they are
excluded too, so that the hold-out shares no entry with the benchmark at all. (Corrected
2026-11-29: this paragraph first said the cut-off scan, the reliability filtering and the
AIC selection had all been run on subsets of the 144, which overstated it for the 22 and
for AIC; the exclusion itself is unchanged.)

> **DECISION 14 — overlap beyond the PDB code.** Made 2026-11-29, the day it was opened.

**The problem.** The exclusion above works by PDB code, and a code is a structure, not a
complex. The pool holds other structures of the same pairs of proteins, mostly point
mutants and other crystal forms, and PPB-Affinity calls a row wild type relative to its own
structure, so they pass every filter. `scripts/check_sequence_overlap.py` matches each
hold-out complex against every entry of the benchmark, and counts a match only when both
sides match: a chain of the hold-out ligand found in one benchmark partner and a chain of
the receptor in the other, each at or above the identity shown. The 81 training
structures come from the authors' archive; the other 63 entries were downloaded from RCSB
and their sides taken from the benchmark's own chain labels.

| Identity, both sides | antibody | primary | TCR-pMHC | all |
|---|---|---|---|---|
| >= 90%, against the 81 training complexes | 20 | 24 | 0 | 44 |
| >= 90%, against all 144 entries | 20 | 27 | 0 | 47 |
| >= 70%, against all 144 entries | 24 | 30 | 0 | 54 |
| >= 50%, against all 144 entries | 28 | 30 | 0 | 58 |
| hold-out | 298 | 87 | 54 | 439 |

At 90% the training complexes matched are 3SGB (proteinase B with turkey ovomucoid third
domain) 16 times, 1DQJ (HyHEL-63 with lysozyme) 11, 1BJ1 (anti-VEGF Fab with VEGF) 6, 1VFB
(D1.3 with lysozyme) 3, 2PCC (cytochrome c peroxidase with cytochrome c) 3, 1JTG (TEM-1
with BLIP) 2, 2GOX (Efb-C with C3d) 2 and 1AK4 (cyclophilin A with HIV-1 capsid) 1. The
rest of the benchmark adds 1BRS (barnase with barstar) twice, as 1X1W and 1X1X, and 2I9B
(urokinase with its receptor) once, as 3BT1. In the primary group that is 27 of 87, close
to a third.

*Counts updated 2026-11-29.* Rule 8 of `DECISION 1b` later admitted three more primary
complexes, 1B2S, 1B2U and 1B3S, all barnase with barstar. Each matches 1BRS at 93% on
both sides, so on the hold-out of 441 (90 primary) the rows above read 44 against the 81
and 50 against all 144, 30 of them primary, and 1BRS is matched five times. The same rule
takes out one antibody complex, 2B2X, a group of its own, so 391 are left rather than 392
and the antibody groups are 238. *Counts updated 2026-12-02.* `DECISION 1c` then removed
12 primary complexes, none of them a near-copy, so the hold-out before `DECISION 14` is 429
(78 primary), the filter still removes 50, and 379 are left: 277 antibody-antigen, 54
TCR-pMHC and 48 primary, in 238, 20 and 42 groups. *Counts updated 2026-12-05.* The
grouping had tested each pair of hold-out complexes in one direction only, although
identity is measured over the query's length and so is not symmetric; four antibody
pairs that match at 95% or more the other way round were left apart. Tested both ways, the
groups are 235, 20 and 42, and 297 in all.

**Why it matters.** Part A asks how the model does on complexes it has not seen, and
`CLAUDE.md` requires all train/hold-out overlap to be removed. A point mutant of a
training complex is nearly the same interface, so its prediction is close to an in-sample
one. Such entries also cluster within the hold-out, 16 ovomucoid variants with one
protease, so they are not independent of each other either, the problem `DECISION 12a`
dealt with for copies of one structure.

**What the check cannot see.** For antibodies a sequence match overstates the overlap:
different antibodies built on the same framework can share more than 90% of their
sequence, and some of the anti-VEGF Fabs matched to 1BJ1 carry other names in the pool
(G6, bH1, 5A12). Identity is taken over the whole chain, and a Fab chain usually carries a
constant domain and a framework shared by many antibodies, so even 92% can mean different
CDRs: the five antibodies matched to 1BJ1 at 92-93% (1TZH, 1TZI, 3BDY, 2FJG, 4ZFF) may be
other anti-VEGF antibodies rather than variants of it. One benchmark chain, the 8-residue
mini-chain P of cathepsin H in 1NB5, is too short to align and is left out of its side,
which is compared on its other chain. The check also says nothing about homologues below
50% identity.

**Options.**

- (a) Keep the exclusion by code. Report the matched complexes, and the primary analysis
  without them, as a pre-specified sensitivity analysis.
- (b) Extend the exclusion: remove every hold-out complex that matches a benchmark complex
  on both sides at or above a fixed identity. Needs the threshold, and whether it applies
  to all 144 entries, as section 3.1 does, or to the 81 only.
- (c) Keep them as a group of their own, "near-training", reported separately, as
  antibody-antigen and TCR-pMHC complexes are.

Whichever is chosen, a second question goes with it: whether entries that are variants of
one complex are resampled together, as one cluster, in the bootstrap and in
cross-validation.

Recorded for honesty: the counts above come from sequence alone, before this decision,
and no affinity or prediction was looked at.

> **Chosen:** (b), extend the exclusion. Matched complexes are removed from the hold-out as a
> filter of their own, logged in the filter log with the number it removes. They are listed
> in a table of their own, each with the benchmark entry it matches and its identity, and
> the README gives their number. No metric is computed on them.
>
> **Threshold, if any:** 90% identity on both sides, the same for every complex type. In the
> primary group it falls in an empty stretch, from 74% to 93%, so its exact value does not
> change which complexes go. Below it lie other proteins, not the same complex: the same
> BPTI with another trypsin (72-74%), and other antibodies against the same antigen. For
> antibodies it probably also removes a few different antibodies built on one framework
> (see above); that errs on the side of removing too much, at a cost of about 5 of 297, and
> a separate antibody threshold would complicate the rule for those few. The threshold was
> chosen after the distribution of identities was known; only sequences had been looked
> at, no affinity or prediction.
>
> **Scope (all 144 entries or the 81):** all 144 entries, the same scope as the exclusion by
> code. Against the 81 alone the rule would remove 44; the 144 add six primary complexes,
> 1B2S, 1B2U, 1B3S, 1X1W and 1X1X (matching 1BRS) and 3BT1 (matching 2I9B). PRODIGY was
> never fitted on either of those two, so the reason is not leakage into the fit but
> consistency: 1BRS and 2I9B are already excluded by code, and keeping near-copies of an
> excluded complex would make the two rules disagree. The cost is six complexes, 48 primary
> instead of 54.
>
> **Clustering of variants within the hold-out:** resampled together. Hold-out complexes are
> grouped by the same rule applied hold-out against hold-out, both sides at 90% or more,
> with single linkage (a complex joins a cluster if it matches any member). Every bootstrap
> draws whole clusters, and cross-validation in Parts B and C never puts members of one
> cluster in both the training and the test fold. No complex is dropped for being in a
> cluster. Counted on the 379 left after the extended exclusion, from sequence alone: 48
> primary in 42 clusters (largest 4, around 1REW), 277 antibody in 235 (largest 9; 238
> before the correction of 2026-12-05 in section 3.1, which tests each pair both ways), 54
> TCR-pMHC in 20 (largest 23, around 1AO7). The check leaves out chains under 10 residues, so it cannot
> see the peptide of a pMHC, and TCRs often share constant domains; the TCR-pMHC clusters
> are therefore probably larger than the true groups of variants. That errs towards wider
> intervals, not narrower ones.
>
> **Reason:** Part A asks about complexes the model has not seen, and `CLAUDE.md` requires
> all train/hold-out overlap to be removed. Under (a) the headline analysis would run on a
> set known in advance to leak, with close to a third of the primary group being mutants of
> benchmark complexes, 24 of the 27 of training ones. (c) would make a weak group: the 27
> primary matches are seven independent systems, one of them contributing 16 variants, and
> the differences between variants of one complex are in effect ddG, which this project
> does not mix with dG. The list is kept because the size of the overlap is itself a
> finding about exclusion by PDB code. Variants left inside the hold-out are resampled as
> clusters rather than dropped, so no data is lost and the intervals do not count
> near-copies as independent complexes.

> **DECISION 14a — the grouping rule cannot see what distinguishes a pMHC complex.**
> **Settled 2026-12-09, before any figure was recomputed under it.**
>
> **The defect.** `side_identity` in `scripts/check_sequence_overlap.py` takes the **best**
> matching chain: a side counts as matched when any one of its chains is found on the other
> side. It also drops chains under 10 residues before comparing.
>
> For a TCR-pMHC complex the ligand side is three chains — the MHC heavy chain, beta-2
> microglobulin and the peptide. Almost every such complex here is HLA-A2, so the heavy
> chain matches at close to 100% and the rule looks no further. The peptide, which is what
> actually differs, is 8 to 11 residues in 35 of the 54 complexes and never reaches the
> comparison at all. The receptor side behaves the same way through the shared TCR constant
> domains. The rule therefore reads "the same MHC allele" as "the same complex".
>
> **What it costs.** Single linkage puts 23 of the 54 TCR-pMHC complexes into one group.
> Cross-referenced against STCRDab, that one group holds **19 distinct antigens** — Tax,
> NY-ESO-1, MART-1, hTERT, EBV, HCMV pp65, HuD, Tel1p — and its measured affinities run
> from -5.26 to -14.08 kcal/mol. Across all 54 complexes there are 44 distinct antigens
> against 20 groups, and seven groups merge different antigens.
>
> **This was recorded before any result existed.** `LIMITATIONS.md` has carried the defect
> since commit `61b62c3` of 2026-11-29, the commit that settled `DECISION 14` itself,
> including the specific prediction that the group around 1AO7 merges different TCRs or
> peptides and that the effect is to make intervals wider than necessary. Part A was first
> scored on 2026-12-03, four days later. This amendment executes a correction that was
> identified and written down before the figures it touches were known.
>
> **The new rule.** Two changes to grouping, both general and applied to every complex type:
>
> 1. A side matches only when **every** chain of the query side finds a partner at or above
>    the threshold on the other side, in place of the best one.
> 2. The minimum chain length for comparison drops from 10 residues to 5, so that peptides
>    take part. The shortest peptide in the set is 8 residues; 5 leaves a margin without
>    admitting fragments too short to align.
>
> Everything else is unchanged: the threshold stays 0.90, linkage stays single, and each
> pair is still tested both ways round, as the 2026-12-05 correction requires.
>
> **Scope.** This changes `CLUSTER_AT` only. `REMOVE_AT`, which decides which complexes are
> near-copies of the benchmark and therefore leave the hold-out, is **not** touched. No
> complex enters or leaves; only the units of resampling change. The analysis set stays 379
> complexes: 277 antibody-antigen, 54 TCR-pMHC and 48 primary.
>
> **What was looked at before settling.** Group counts only, as `DECISION 17` was settled on
> counts. No metric, interval or verdict was recomputed under the new rule before this was
> written, and this decision was committed and pushed before the antibody count below had
> been obtained.
>
> | | as now | under the new rule |
> |---|---|---|
> | TCR-pMHC | 54 in 20 groups, largest 23 | 54 in 38 groups, largest 4 |
> | primary | 48 in 42 groups, largest 4 | 48 in 42 groups, largest 4 |
> | antibody-antigen | 277 in 235 groups, largest 9 | not yet counted when this was settled |
>
> **Which way this cuts, stated plainly.** More groups mean narrower intervals, and narrower
> intervals make this project's conclusions stronger, so the correction runs in the author's
> favour. That is why it is confined to a mechanism named in advance, why the removal
> threshold is left alone, and why every figure it moves is reported beside the figure it
> replaces.
>
> **What is rerun, and what is not.** `scripts/check_sequence_overlap.py` produces the new
> groups; `part_a_holdout.py`, `stratification.py`, `part_c_error_model.py`,
> `part_c_entropy.py` and the two power scripts are rerun on them. Part B is not rerun: it
> is scored on the 48 primary complexes, whose groups are identical under both rules. The
> verdict rules of `DECISION 15a`, `6a`, `6b` and `17` are unchanged. Because the primary
> group's groups do not move, Part A's verdict cannot change for this reason; the intervals
> of the antibody-antigen and TCR-pMHC groups will, and both readings are reported.

> **DECISION 14b — a robustness check on peptide variants.** **Settled 2026-12-09, adding
> to `DECISION 14a`; it changes no rule and no verdict.**
>
> **The question.** `DECISION 14a` deliberately puts peptide variants in separate groups: a
> nine-residue peptide with one substitution matches at 8/9 = 89%, below the 90% threshold,
> so two complexes sharing a TCR and an MHC but presenting different antigens are counted
> as independent. For measured affinity that is right, because they are different complexes
> with different affinities, and that was the whole point of the repair. For PRODIGY's
> prediction it may be wrong: the tool sees almost the same interface either way, so the
> two predictions are not independent even though the two measurements are. The bootstrap
> resamples complexes to account for dependence, and the dependence here is in the
> prediction.
>
> **The alternative grouping.** Two TCR-pMHC complexes are merged when every chain of 12
> residues or more on each side finds a partner on the other side at 90% identity or
> better, so that only a chain shorter than 12 residues may differ. Single linkage, both
> directions tested, exactly as `DECISION 14a` does; nothing else changes, no complex
> enters or leaves the hold-out, and the primary grouping stays primary.
>
> **What is reported.** On the TCR-pMHC group, with the bootstrap resampling the merged
> groups: MAE, R, rho and the mean signed error of Part A; the MAE reduction of section
> 3.6; and the offset and the fraction of section 3.7. Each stands beside the figure the
> primary grouping gives. No verdict is restated from them, and the figure a reader should
> quote remains the primary one.
>
> **The direction, stated in advance.** Merging can only reduce the number of groups, so
> the intervals can only widen. A conclusion that survives is therefore safe against this
> objection, and one that does not is not refuted either: it is shown to rest on treating
> peptide variants as independent.
>
> **What was already known when this was written, in full.** The counts had been measured
> before this decision was recorded, and they are the reason it exists. Among the 54
> TCR-pMHC complexes there are 24 pairs in different groups whose every chain of 12
> residues or more matches at 90%; merging all of them takes the group count from 38 to 28.
> Within those pairs PRODIGY's predictions differ by 0.60 kcal/mol on average while the
> measured affinities differ by 1.70, and in the widest cases 2BNQ against 2P5E differ by
> 6.93 kcal/mol measured against 0.6 predicted, and 4JFF against 4QOK by 5.49 against 0.1.
> A back-of-the-envelope figure was also formed before writing this: intervals scaled by
> sqrt(38/28), about 16% wider, would leave both section 3.6's reduction and Part A's mean
> signed error clear of zero. That estimate is not a result and is not reported as one; the
> script computes the intervals properly. No TCR endpoint had been recomputed under the
> alternative grouping when this was written.
>
> **Status.** Exploratory under `DECISION 10`, and a robustness check rather than a test:
> it has no threshold and produces no verdict. It is not a fifth primary test, and
> `DECISION 14a` stands as the project's grouping rule.

### 3.2 Inclusion filters

Applied in order. Each filter logs how many entries it removed; the counts go in the
README as a table.

1. Binary complexes, at least 30 amino acids on each side.
2. Remove every complex overlapping the 144-complex exclusion set: by PDB code, and by
   sequence, every complex matching one of the 144 entries on both sides at 90% identity
   or more (`DECISION 14`). The sequence part runs last, in
   `scripts/check_sequence_overlap.py`, because its tables are split by complex type,
   which is assigned after the structures are read. It lists what it removes in
   `results/benchmark_near_copies.csv`, adds its line to the filter log, and writes the
   final set with each complex's group to `results/holdout_analysis_set.csv`. Since every
   filter tests the complex alone, running it last does not change which complexes
   remain; a complex that also fails an earlier filter is counted under that one.
3. Run PRODIGY-CRYSTAL and record its class and P(BIO) — **not** as a filter; see
   `DECISION 12` below.
4. Remove complexes where a modified residue sits **at the interface**; see
   `DECISION 13` below. Count and report how many were dropped.
5. Resolution threshold — see `DECISION 3` below.
6. Measurement-method filter — see `DECISION 1` below.

**Order of application.** Every filter tests a property of the complex alone, so the set
that survives does not depend on the order. The order only decides which filter a
complex is counted under when it fails several. `scripts/build_holdout.py` applies the
filters that need only metadata first (6, 2, 5), then those that need the structure
(1, then 4), and logs each removal under the first filter it fails in that sequence.

**Experimental dG.** dG = RT ln(KD), with T the temperature at which KD was measured, and
25 C (298.15 K) where the source does not state one. This is the convention of the
Kastritis 2011 benchmark from which the training set's dG values come, so the two sets
are on the same footing. PPB-Affinity writes temperature in three ways: a value in
kelvin; `298(assumed)`, carried over from SKEMPI where the paper gave none; and empty.
The last two both count as not reported. Temperature is not converted to a common value,
because that needs the binding enthalpy, which is not available. Where a code has several
rows, each row's dG is computed at its own temperature before the mean is taken
(`DECISION 12a`).

**What PRODIGY is given.** Each hold-out structure is cut down to the two partners — the
chains of its ligand and receptor, first model only — before PRODIGY and PRODIGY-CRYSTAL
are run. `prodigy-prot` 2.5.1 restricts only the contacts to `--selection`; it computes
%NIS over every residue in the file. The training archive holds only the two partners of
each complex (section 1.4), so a full deposited file, with other copies of the complex and
other molecules, would put the hold-out's %NIS on a different surface from the training
set's. Corrected 2026-11-29, before any metric; see the change log.

> **DECISION 12 — how PRODIGY-CRYSTAL is used.** **Settled 2026-11-28, revising filter 3
> above, which until this date removed the interfaces it called crystallographic.**

**Chosen: it is recorded, not applied as a filter.** The primary hold-out is assembled
without reference to its verdict. A **pre-specified sensitivity analysis** repeats the
primary analysis on the subset it calls biological, and is reported whatever it shows.

**Why the original filter had to change.** A pilot over 60 sampled complexes
(`scripts/pilot_holdout.py`) found that PRODIGY-CRYSTAL calls **37 of 54** surviving
interfaces crystallographic, with a median P(BIO) of 0.25 and a minimum of 0.06. Applied
as written, filter 3 would have deleted roughly two thirds of the hold-out.

*Corrected 2026-12-05.* The pilot ran two TCR-pMHC complexes on the wrong chains and
recorded both as finished. It took their chains as ATLAS labels them, which the build later
replaced with the structures' own (`scripts/resolve_tcr_chains.py`): 4Z7W was run as A,B,C
against D,E, which puts MHC chains on both sides, instead of C,D,I against E,F, and 5D2N
as A,C against D,E instead of H,L,G against C,F. The run predicted -23.1 kcal/mol for
4Z7W, 4.5 kcal/mol beyond the strongest measured complex in either set (1EMV, -18.6), and that went unremarked. On the correct
chains both are called crystallographic, so the count is **38 of 54**, with a median P(BIO)
among them of 0.26 and the same minimum; without the two it is 36 of 52. The pilot also
missed modified residues, which it never looked for among hetero records; five of its
complexes carry pyroglutamate, which changes no outcome. The decision does not move,
since it rests on the filter's premise and not on its hit rate, but the figure it quoted
was wrong. `scripts/pilot_holdout.py` and `results/pilot_holdout.csv` are corrected.

Every one of those complexes carries a dissociation constant measured in solution. They
demonstrably form, independently of any structure. The filter's premise — that some
"complexes" in the PDB are lattice-packing artefacts — is sound when interfaces are drawn
from the PDB blind, but this pool was selected for having a measured affinity, so that
premise is already excluded by construction. The tool is answering a question this
hold-out does not pose.

**A check deliberately not run.** It is tempting to test whether the XTAL calls track weak
binding. If they did, filtering on them would systematically remove weak complexes,
narrow the affinity range, and deflate the correlation through exactly the range
restriction documented in section 3.5. That check uses the measured affinity — the target
— to decide the fate of a filter, which is the same move this project criticizes in the
original paper's treatment of fluorescence. The mechanism is therefore left as an
unexamined hypothesis and the decision rests on the argument above. Whether the
relationship exists may be examined only after the primary analysis is complete, and
reported as exploratory.

**Scope of the revision.** Filter 3 is the only thing that changes. The pilot's numbers
come from 60 sampled complexes, not the full pool, and the proportion will shift when the
hold-out is built; the decision does not depend on the exact figure, since it rests on the
filter's premise rather than on its hit rate.

> **DECISION 13 — which complexes a modified residue disqualifies.** **Settled
> 2026-11-28, narrowing filter 4, which until this date removed any complex containing
> one.**

**Chosen: a complex is removed only when a modified residue lies within 5.5 A of the
other side.** Modified residues elsewhere are counted and recorded, and the complex is
kept.

**What is at stake.** PRODIGY scores contacts between the 20 standard amino acids.
Modified residues — pyroglutamate, phosphoserine, pyridoxal-linked lysine and the like —
are stored as hetero records and are invisible to it. Measured directly: running PRODIGY
on a structure with these residues and on the same structure with them deleted gives
identical contacts, identical NIS percentages and an identical dG. The complex is scored
exactly as though they were not there.

**Why 5.5 A, and why it is not arbitrary.** That is PRODIGY's own contact cut-off. A
residue closer than it to the other side would have been counted as a contact had it been
standard; a residue further away would not have been. So the threshold separates the cases
where invisibility changes the contact count from the cases where it cannot.

**The part that argument does not cover, measured rather than assumed.** Model 6 also uses
%NIS, computed over the whole surface rather than the interface, so an invisible residue
anywhere shifts those percentages slightly. `scripts/measure_modified_residue_bias.py`
measures this on exactly the complexes the rule keeps: each modified residue is replaced by
its standard parent amino acid and PRODIGY is run again. Pyroglutamate, the residue in 17
of the 18, is replaced both ways, as glutamine and as glutamate, because depositors name
either parent and most recent files name none. Over the 17 complexes that could be fully
converted, the predicted dG moved by **0.014 to 0.022 kcal/mol on average and 0.049 at
most**, against the model's own RMSE of 1.88, and no contact count changed in any of them.
(The eighteenth, 5E8E, also carries 0G6, which has no standard parent.) This residual is
accepted and recorded in `LIMITATIONS.md`; it is not zero and is not claimed to be.

An earlier version of this paragraph gave 0.05 on average and 0.10 at most. That came from a
proxy, deleting one standard surface residue from six complexes, run once and not kept as a
script. The direct measurement replaces it. A second version gave 0.012 to 0.016 on
average; that was measured on the full deposited files, before the structures given to
PRODIGY were cut down to the two partners (section 3.2), and is replaced as well. A third
version gave 0.014 to 0.020 on average and 0.039 at most; the script dropped
pyroglutamate's side-chain oxygen, which the PDB names OE and which neither parent has
under that name, instead of renaming it OE1. Corrected 2026-12-05.

**What it costs.** Of the 444 complexes that pass filter 1, 23 carry a genuinely modified
amino acid and **5** have one at the interface. The narrower rule therefore keeps 18
complexes that the original wording would have discarded, for a bias of a few hundredths of
a kcal/mol each. Three more complexes, 2FX9, 3EYS and 3UIG, also have a modified residue at
the interface, but each has a peptide partner shorter than 30 residues and is removed by
filter 1 first.

**A detection error found and corrected.** An earlier count reported 57 complexes. That
test accepted any hetero group having an atom named CA, which matched calcium ions, whose
single atom carries that name. The test now requires a backbone, N and CA and C together.
Recounted on the 436 complexes that passed filter 1 before the seven scFv complexes were
recovered (change log, 2026-11-29): the old test flags 58 complexes and 83 hetero groups,
53 of them calcium; the backbone test flags 23 complexes and 29 residues. (The first count,
57 and 52 of 82, was made before the TCR-pMHC chains were corrected, which changed which
copy of some complexes is read.)

> **DECISION 12a — the unit of analysis.** **Settled 2026-11-28.**

**Chosen: one entry per PDB code.**

156 of the 485 candidate codes carry more than one ligand/receptor chain pairing, 398 rows
between them. Those rows are not independent measurements of different complexes. They are
the same complex recorded more than once, by three mechanisms seen in the data:

- **Copies in the asymmetric unit.** 1KXT appears as B:A, D:C and F:E with a KD of
  2.35e-07 in all three. One complex, one measurement, three rows.
- **Different databases annotating one structure differently.** 1CZ8 appears as H,L:V,W
  from SKEMPI and as X,Y:V and H,L:W from SAbDab, at 1.4e-10 and 1.1e-10.
- **Repeated measurements of one complex.** 1AO7 carries one SKEMPI row and seven ATLAS
  rows over the same chains.

Across all 156 codes, the ratio of largest to smallest KD among a code's rows is exactly 1
for **141** of them, within 2x for 9 more, and between 2x and 10x for the remaining 6.
None exceeds 10x.

**Why not one entry per pairing.** It would be pseudo-replication: roughly 240 of the 398
rows are copies, so every bootstrap interval in the project would come out narrower than
the evidence supports and the effective sample size would be overstated.

**Why not one per pairing with grouping by code in cross-validation and bootstrap.** That
was considered and rejected once the rows were examined. Grouping is the right tool when
rows within a group carry different information; here 141 of 156 codes have an identical
KD across their rows, so there is nothing to group — they are duplicates, not clustered
observations.

**How the affinity of a multi-row code is resolved.** By the **mean of dG**, which is the
geometric mean of KD. dG = RT ln(KD), so dG is the additive scale and the one on which an
average is meaningful; averaging KD directly would let a single weak row dominate. The
spread is recorded as a column alongside it.

**Exclusion rule, fixed in advance.** A code whose rows span more than **10x in KD** is
excluded rather than averaged. At 25 C that is 1.36 kcal/mol, about three quarters of the
published model's RMSE, and at that point the complex does not have one measured affinity.

The rule fires once. Over all 485 candidate codes, 466 carry a single consistent KD across
their rows, 12 differ by under 2x, 6 by 2x to 10x, and one — **3IDX** — by **72x**: SKEMPI
records 2.91e-07 and SAbDab 4.04e-09 for the same chains, a disagreement of 2.5 kcal/mol
between two curations of one complex. It is excluded.

Note that the counts in the paragraph above cover the 156 codes carrying more than one
chain *pairing*, while these cover all 485 codes, including those whose several rows share
one pairing. 3IDX is of the second kind, which is why it does not appear there.

**A caveat, since checked.** For TCR-pMHC entries such as 1AO7, the several ATLAS rows
might have been measurements on different peptides without that showing in the chain
annotation. They are not. ATLAS names each row's peptide by its sequence, and across the
47 ATLAS codes with wild-type rows every row of a code names the same peptide (1MI5 differs
only by a trailing space). That peptide is the one in the structure: identical for class I,
and contained in the deposited chain for class II, whose peptides carry flanking residues;
4P23 and 4P5T carry it fused to the MHC. 1AO7's seven reliable ATLAS rows are the native
Tax peptide from seven different papers, so they are repeated measurements of one complex.
Altered peptides do appear in ATLAS, but in rows with a recorded mutation, which the
wild-type filter removes.

> **DECISION 1 — measurement-method filter for the hold-out.** **Settled 2026-11-27.**

The 81 were selected for measurement reliability: only stopped-flow, SPR, spectroscopy
and ITC were kept. If the hold-out is assembled without the same filter, "the model
degrades off its training set" conflates two effects — new complexes, and noisier
measurements.

Three options were considered: (a) apply the same filter, (b) admit all methods and carry
method as a stratum, (c) both, with the roles fixed in advance.

**Chosen: (c).**

- **Primary.** The hold-out is restricted to the same measurement methods the training
  set was restricted to. Every headline number in Part A and Part B is computed on this
  set. This keeps measurement quality matched between train and test, so a drop in
  performance is attributable to the complexes rather than to the measurements.
- **Secondary, pre-specified.** Complexes measured by the methods the authors excluded are
  assembled as a separate set and analysed separately, to test whether the exclusion was
  justified. This is reported whatever it shows, and it never replaces the primary number.

**Why (c) rather than (a) or (b).** The authors' exclusion is only half principled.
Inhibition assays have a measurement-theoretic objection that holds regardless of any
correlation: they yield IC50, which is not Kd, and converting one to the other needs
assumptions about substrate concentration, Km and inhibition mechanism. Fluorescence
spectrophotometry gets no such separate argument in the paper and is excluded on its
correlation with the prediction — that is selection on the outcome, and it inflates the
reported accuracy by construction. Option (a) would inherit that selection silently;
option (b) would spend the headline number on a mixture of measurement qualities.
Option (c) keeps the clean comparison and turns the authors' filter into something this
project tests rather than assumes.

**How the secondary comparison is cut.** Methods are compared **within SKEMPI v2.0 only**,
not across the whole hold-out.

Reason: in the candidate pool, measurement method is almost completely confounded with
source dataset, and source dataset partly stands in for complex type. Counting unique
complexes that are wild type, carry a recorded method, and are not in the 144-entry
benchmark:

| Method | ATLAS | SAbDab | SKEMPI v2.0 |
|---|---|---|---|
| SPR | 43 | 329 | 127 |
| ITC | 0 | 40 | 51 |
| Other | 2 | 40 | 22 |
| IASP (inhibition assay) | 0 | 0 | 36 |
| BLI | 0 | 27 | 8 |
| SP (spectroscopy) | 0 | 0 | 24 |
| FL (fluorescence) | 0 | 0 | 15 |
| ELISA | 0 | 8 | 2 |
| RA | 0 | 0 | 8 |

Every method the authors excluded occurs only in SKEMPI, with one exception, 8 SAbDab
complexes measured by ELISA, while SAbDab's antibody complexes are measured almost
entirely by SPR and ITC. A reliable-versus-unreliable comparison across the whole pool
would therefore be a comparison of complex types wearing a measurement label. Restricting
it to SKEMPI leaves groups in which complex type is far less entangled.

Source is not complex type, and the table should not be read as if it were: SKEMPI
carries antibody-antigen and TCR-pMHC complexes of its own, and ATLAS entries reappear in
SKEMPI. `DECISION 11a` assigns complex type from SAbDab2 and STCRDab, not from source.

**What the method codes mean.** PPB-Affinity does not define its method abbreviations; for
SKEMPI rows they are SKEMPI's own, which extend the scheme of Geng et al. 2016
(Protein Eng Des Sel, doi:10.1093/protein/gzw020), Table I: SP is spectroscopy, FL
fluorescence, IASP an inhibition assay read by spectroscopy, RA radioactivity. That table
codes stopped-flow separately, as SFFL (stopped-flow fluorescence) and SFSP (stopped-flow
spectroscopy). **Neither code occurs anywhere in PPB-Affinity.** So stopped-flow, which
the authors kept and which accounts for 8 of the 81 training complexes, cannot be
identified in the hold-out pool, and the primary set is drawn from SPR, ITC and
spectroscopy only. Where SKEMPI's stopped-flow rows went in PPB-Affinity has not been
traced; doing so needs SKEMPI's own table.

**Which groups can actually be analysed, and the risk that the interesting one cannot.**
Against the 15-complex floor, the SKEMPI groups stand at SPR 127, ITC 51, IASP 36, SP 24
and FL 15. Fluorescence sits exactly on the floor, not above it — and these counts are
taken before the structural filters of section 3.2, which will reduce every group further.

Fluorescence is the group this comparison most wants to reach, since it is the one the
authors excluded without an independent argument. It is therefore recorded in advance that
it may well fall below the floor once the hold-out is actually built. If it does, the
comparison is not run on it and the README says so with the count, rather than the floor
being relaxed to let it through.

*Count added 2026-11-29, from metadata only.* At the hold-out's resolution threshold of
3.0 A (`DECISION 3`), and still before the structural filters, the SKEMPI groups are SPR
103, ITC 41, IASP 36, SP 21, FL 11, RA 7 and ELISA 2 (`scripts/survey_holdout_source.py`).
Fluorescence on SKEMPI's own code is therefore already below the floor. `DECISION 1b`
adds one fluorescence complex, 3F1S, and could add more from the 7 complexes whose papers
are still unread, so the final count is not yet known. The rule above stands.

**Power, stated in advance.** At n = 15 the 95% confidence interval on a correlation
(Fisher z) runs +/- 0.51 around a true value of zero, and about +/- 0.41 around 0.5. This
comparison can detect a large difference between methods and nothing finer. It is diagnostic, and the README reports it as such, with the detectable
difference named.

**Addition, 15 December 2026: what the secondary comparison compares, and how its set is
cut.** This decision names the comparison and fixes its floor, but it never said what is
compared between the method groups or how the secondary set is assembled, and it was
therefore not run. That is settled here, **after every result of Parts A, B and C was known
and before any complex of the secondary set has been scored**, so that no prediction for any
of them has been seen. The author chose the comparison, the treatment of complex type and
the treatment of mixed-method codes from options put to her on 2026-12-15; the rest follows
from what this decision and section 3.2 already fix.

- **The pool.** PPB-Affinity codes with at least one row from SKEMPI v2.0, the cut this
  decision already fixes. A code's method group is read from all of its rows that pass the
  filters below, the same rows the primary build uses.
- **The filters.** The primary build's, in the same order, with one change. Wild type only;
  a method recorded; not in the 144-entry benchmark; resolution 3.0 A or better
  (`DECISION 3`); one entry per code with the KD handling of `DECISION 12a`; and the
  structural filters of section 3.2 and the benchmark sequence filter of `DECISION 14`. The
  one change is the method step, which keeps a code in the **reliable comparator** or in an
  **excluded group** instead of keeping only the reliable list. Complexes are scored as the
  primary ones are: the renumbered structures of `DECISION 20`, PRODIGY at 5.5 A and 25 C,
  complex type from `DECISION 11a`.
- **The groups.** The reliable comparator is the SKEMPI codes of the existing analysis set
  whose every row is on the reliable list, SPR, ITC or SP; those complexes are already
  scored and are not rescored. An excluded group is one SKEMPI method code not on that list:
  IASP, FL, RA, ELISA and any other that occurs. BLI is not analysed (`DECISION 1a`), and a
  row recorded as "Other" belongs to no group unless `DECISION 1b` assigned it to the
  primary set. Excluded groups are **not pooled**: `DECISION 1` asks about each method the
  authors dropped, and a pooled group would answer a different question.
- **Mixed-method codes.** A code whose surviving rows carry more than one group, for example
  SPR and an inhibition assay, belongs to no group and is not analysed. They are counted and
  listed in the filter log, so that the size of the loss is visible. This also removes from
  the comparator any analysis-set code with such a row.
- **The floor.** A group is analysed only if it has at least 15 clusters after every filter,
  the reading of the floor in `DECISION 9`. A group below it is listed with its count and not
  analysed, and the floor is not relaxed to let it through, as already recorded above for
  fluorescence.
- **Clusters.** The near-copy clusters of `DECISION 14a` are recomputed over the analysis
  set and the secondary set together, by the same rule, so that a secondary complex that
  repeats a primary one shares its cluster. The primary results keep the clusters they have;
  only this comparison uses the combined ones.
- **What is compared.** For each analysed excluded group and for the reliable comparator:
  Pearson R, MAE, and the signed error (measured minus predicted, as in Part A), each with a
  95% interval from a bootstrap of whole clusters (10 000 resamples, seed 0). The difference
  between an excluded group and the comparator, in each of the three, gets its own interval
  from the same bootstrap resampling clusters of both groups together. A difference is called
  detectable only if its 95% interval excludes zero. No further verdict is attached, because
  this comparison is diagnostic and its power is stated above.
- **Complex type.** The comparison is run twice: over all complex types together, and within
  complex type **primary** only, where complex type is least confounded with method. The
  within-type run is the headline when both groups in it have at least 15 clusters;
  otherwise the all-types run is the headline and the README says that the within-type run
  was not possible and why.
- **What it cannot do.** It does not change any primary figure, it is reported whatever it
  shows, and no group, filter or cutoff will be altered after the first score of the
  secondary set has been seen. Its result bears on whether the authors' exclusion was
  justified for the groups that clear the floor, and says nothing about the groups that do
  not.

> **DECISION 1a — how BLI is treated.** **Settled 2026-11-28.**

Biolayer interferometry does not appear in the 2011 benchmark at all, so it is neither
kept nor excluded by the authors' filter; it simply was not considered. Methodologically
it belongs to the same family as SPR: a label-free optical biosensor read in real time,
yielding a genuine Kd, to which the IC50 objection against inhibition assays does not
apply.

**Chosen: BLI is not admitted to the primary hold-out.**

**Reason.** The primary set exists to match the training set's measurement composition
exactly, so that a drop in accuracy cannot be attributed to a change in how affinity was
measured. BLI is not in the training set. Admitting it would mean the primary set is no
longer "the same filter the authors applied", and that sentence is worth more than the
complexes it costs.

It costs very little. All 34 BLI complexes have a known resolution; 27 come from SAbDab
and one more, 4U6H from SKEMPI, is also a Fab complex, so 28 are antibody-antigen and would
fall to the secondary set under `DECISION 11` regardless. At the hold-out resolution
threshold fixed in `DECISION 3`, BLI would contribute **3 complexes** to the primary set:
5CXB and 5CYK (YTM1 with ERB1) and 5F4E (Izumo with Juno), none of them antibody or TCR
complexes.

BLI also cannot be analysed as a group of its own: within SKEMPI, where the secondary
method comparison is cut, it has 8 complexes, below the 15-complex floor. So these
complexes are dropped rather than reassigned, and the README says so.

Recorded for honesty: this choice was made on the principle, and the count of 3 was
checked afterwards to confirm the principle was cheap. Had the count been large, the
decision would have deserved to be reconsidered on its merits rather than taken for
convenience.

> **DECISION 1b — complexes whose method is recorded as "Other".** **Settled 2026-11-29,
> before any paper was read.**

18 SKEMPI complexes that pass the metadata filters carry the method "Other": the method
was not one of SKEMPI's standard categories, and PPB-Affinity does not say which. They can
be placed in neither the primary set nor the secondary one as they stand, because both are
defined by method. There is also reason to think many are not exotic at all: three
complexes the Kastritis benchmark lists as stopped-flow (1EMV, 1HE8, 2WPT) appear in
PPB-Affinity's SKEMPI rows as "Other", which suggests that this is where SKEMPI's
stopped-flow codes went.

**Chosen: look up the method in the publication each row cites**, by its affinity PubMed
ID, under a procedure fixed here before any paper is read:

1. Read the methods, results and figure legends of the cited paper, or its abstract if the
   full text is not accessible, for how the dissociation constant of the **wild-type**
   complex was measured. The value itself is not used to decide anything.
2. Name the method in the categories of Geng et al. 2016, Table I (SPR, ITC, FL, SP, SFFL,
   SFSP, IASP, IAFL, IARA, IAGE, RA, CSPRIA, ELFA, ELISA, EMSA), or by its own name if it
   is none of them (for example BLI, KinExA, analytical ultracentrifugation).
3. Record a short quote and where in the paper it was found.
4. Assign the complex:
   - **primary hold-out** if the method is on the training set's list: SPR, ITC,
     spectroscopy (SP) or stopped-flow (SFFL, SFSP);
   - **secondary set** if it is one the authors excluded: fluorescence (FL), an inhibition
     assay (IASP, IAFL, IARA, IAGE), radioactivity (RA), ELISA;
   - **neither**, and recorded with the reason, if the method is something else, if the
     paper used several methods for the wild-type affinity without saying which gave the
     value SKEMPI records, or if the method cannot be determined from what is accessible.
5. Kinetic measurements count by their technique: a Kd from stopped-flow kon and koff is
   stopped-flow, a Kd from SPR kinetics is SPR.
6. **Composite determinations**, added 2026-11-29 after the first papers were read, since
   the procedure above did not cover them. Where the Kd is the product of two measurements
   made by different techniques — typically an association rate from one and a dissociation
   rate or inhibition constant from another — the complex is classified by **the
   measurement that fixes the equilibrium constant**, that is the dissociation or Ki side.

   Reason: the authors whose filter this reproduces already met this case and decided it.
   The Kastritis 2011 benchmark records **1DFJ**, ribonuclease inhibitor with RNase A, as
   "Inhibition"; its Kd was obtained the same way, from a dissociation rate measured by
   enzymatic activity and an association rate measured by stopped-flow fluorescence. That
   complex is among the 144 and not among the 81, so their method filter removed it. A
   second argument points the same way: the accuracy of such a Kd is dominated by the
   equilibrium-determining measurement, while the stopped-flow contributes only one of the
   two factors.

   Under this rule 1A4Y, 1Z7X (both ribonuclease inhibitor complexes, the same system as
   1DFJ) and 1JTD (TEM-1 with BLIP-II, Ki from an inhibition assay) join the **secondary
   set** as inhibition assays.
7. **Several techniques for the same wild-type affinity**, added 2026-11-29 for the same
   reason. Where a paper reports the wild-type Kd by more than one technique **and states
   that the values agree**, the complex is classified by whichever of them is on the
   training set's list. Where the paper does not say the values agree, step 4's last clause
   stands and the complex joins neither set.

   Reason: the primary set exists so that measurement quality matches the training set's.
   If the authors report that two techniques agree, then the recorded value is one a
   training-list technique would also have produced, whichever measurement it was taken
   from, so which one it came from does not affect what the primary set is for. This also
   keeps the rule clear of the recorded affinity value, which step 1 reserves.

   Under this rule 2B2X (the AQC2 Fab with the integrin alpha-1 I domain, reported by SPR
   on a Biacore and by KinExA, which the paper says "agree well") joins the **primary set**
   as SPR. It does not rescue 2NYY, whose only technique is KinExA, on neither list; that
   complex joins neither set, as BLI does under `DECISION 1a`.
8. **"Wild type" means the complex as crystallized**, added 2026-11-29 after the
   barnase-barstar paper was read. In PPB-Affinity the wild-type row of a PDB entry is the
   complex in that structure, and some structures are themselves mutants: 1B2S, 1B2U and
   1B3S are barnase-barstar with one mutation on each side. The author chose to classify by
   how the Kd of that crystallized complex was measured, since that is the value the
   hold-out would use and the "wild type only" filter already reads wild type this way.

   Under this rule the three join the **primary set** as stopped-flow. Schreiber and Fersht
   (J Mol Biol 1995) measured association by stopped-flow fluorescence, and dissociation by
   stopped-flow for rate constants faster than 5 x 10^-3 s^-1; the three complexes
   dissociate at 6.8 x 10^-3, 3.6 and 4.5 x 10^-2 s^-1 (their Table 1). The unmutated
   complex dissociates at 3.7 x 10^-6 s^-1, far too slowly for stopped-flow, so it was
   presumably measured by the radiolabel chase and would have gone to the secondary set. The
   paper prints the radiolabel range as "5 x 10^-3 s^-1 or more", which contradicts the
   stopped-flow sentence and is read here as a misprint for "or less". 1B2S sits only
   1.4-fold above the switch, so its assignment rests most on that reading. None of this
   reaches the analysis: all three are 93% identical on both sides to 1BRS and
   `DECISION 14` removes them.

   The rule also overturns **2B2X**, which rule 7 had placed in the primary set. The crystal
   is a quadruple mutant of AQC2 (H:T50V/K64E, L:S28Q/N52Y). The paper gives that mutant by
   ELISA and KinExA only (Table 1); the Biacore values that agree with KinExA are for the
   parent and two other variants (Table 2). Its Kd is therefore a KinExA one, and it joins
   **neither set**, as 2NYY does. Rule 7 now covers no complex.
9. **The cited paper must have measured the crystallized complex**, added 2026-11-29. If it
   measured a different protein, or if it is unclear that it measured this one and the
   recorded value is not in it, the technique behind that value cannot be determined and
   the complex joins **neither set**. This is the one exception to step 1's last sentence:
   the recorded value may be used as evidence of which measurement it came from. Its size
   plays no part, and the rule can only leave complexes out.

   The author chose this for **1C1Y** (Rap1A with the Raf RBD) over assigning it as ITC. The
   cited paper measures Raf RBD binding by ITC, and its text gives Rap/Raf as -8.6 kcal/mol,
   but Table 4 prints that value for "Raps", defined as Rap1A E30D/K31E, while the crystal
   holds wild-type Rap1A; and the recorded 1.2e-6 M is not stated in the paper. **1Z7X**
   falls under the same rule: the crystal is human ribonuclease inhibitor with human RNase
   1, and the recorded 3.1e-14 M is the paper's value for bovine RNase A. It leaves the
   secondary set.

The papers for barnase-barstar, 1C1Y and 1E50 were read on 2026-11-29 under this procedure.
1E50 (Runt domain with CBF-beta) was measured by EMSA and joins **neither set**. The rows
already assigned were then checked against rules 8 and 9, in the papers' text and tables:
1A4Y, 1JTD and 3F1S are unchanged, 2B2X and 1Z7X change as above, and the 2NYY paper could
not be opened again. The quotes for 1JTD and 3F1S described a different pair or a different
titration and were replaced; the secondary assignments stand.

The lookup table is committed as `data/other_method_lookup.csv`, one row per complex,
with the quote and the source, and the build reads its assignments from there. Complexes
that join the primary set this way go through every structural filter like any other.

> **DECISION 1c — rules 8 and 9 applied to every primary complex.** **Settled 2026-12-01,
> after the papers were read and before any metric.**

Rules 8 and 9 were written for the 18 complexes whose method is recorded as "Other".
Nothing in either rule is special to that group. A recorded affinity belongs to a
structure only if the paper measured the protein that was crystallized, and only if the
technique it used is on `DECISION 1`'s list; both questions can be asked of any row.

**Chosen: extend both rules to every complex of the primary group**, by reading the
publication each affinity row cites. The alternative the author weighed was to leave the
recorded metadata as it stands and describe the mismatches in `LIMITATIONS.md`. The
reason for extending: where the Kd was measured on a different protein, the
"experimental" dG does not belong to that structure, and the error it produces is charged
to PRODIGY for something PRODIGY was not asked to do. Removing such rows is defensible
only while no prediction has been seen, which is the case here.

**A construct difference removes a complex only when it reaches the interface.** Where
the crystallized protein differs from the measured one by substituted residues, the
complex is removed only if a substituted residue lies within **5.5 A** of the other side
— PRODIGY's own contact cut-off, the distance `DECISION 13` already uses for modified
residues. A substitution further away cannot enter any contact the model counts, so it
cannot move the prediction. `scripts/crystal_substitutions.py` reads the SEQADV records
of every structure in the analysis set and measures these distances into
`results/crystal_substitutions.csv`. That measurement was made before the threshold was
fixed, and it covers all three complex types.

The threshold does not license keeping a complex whose paper measured a different
protein: rule 9 removes those at any distance. It settles the narrower case in which the
same protein carries substitutions the paper does not account for. Of the 60 primary
complexes, 30 carry at least one substitution and 15 have one within 5.5 A, but most of
those 15 were measured in exactly the crystallized form — the three BMPR-IA/IB chimeras
of 2QJ9, 2QJA and 2QJB, and the affibody of 3MZW, carry their substitutions in the
binding site because the substituted protein is the subject of the paper. Distance alone
therefore decides nothing; it only sharpens rule 9 where the paper is silent.

*Updated 2026-12-05.* The figures for the 60 come from the run made before `DECISION 1c`
was applied, which is in the git history. `results/crystal_substitutions.csv` had not been
regenerated since, so it still listed the 12 complexes the check removed. It now covers the
379 of the analysis set: of the 48 primary complexes kept, 22 carry a substitution and 10
have one within 5.5 A. The antibody-antigen and TCR-pMHC counts below do not change.

**What the check removed — 12 of 60.**

| Complexes | Rule | Why |
|---|---|---|
| 1F5R | method list | Recorded as ITC. The paper's constant is Ki for BPTI inhibition from enzyme kinetics. |
| 5UFE, 5UFQ | method list | Recorded as spectroscopy. The values come from yeast surface display titrations read by flow cytometry, with bio-layer interferometry alongside. |
| 1WQJ | rule 9 | The paper measures IGF-I against IGFBP-1 and the IGF-I receptor; the recorded 5.78e-9 is 1/KA for the receptor. The crystal is IGF-I with IGFBP-4. |
| 5K39 | rule 9 | The paper states the affinity of this pair exceeded what ITC could determine and leaves its Ka indeterminate. |
| 2DVW | rule 9 | The ITC measured gankyrin against a graft of the S6 ATPase domain onto E. coli FtsH; the crystal holds S6 ATPase. |
| 3MZG, 3N06, 3N0P, 3NCB, 3NCC | rule 9 | The crystals are of the prolactin antagonist, a deletion mutant carrying G129R; the SPR used full-length wild-type hPRL. The affinity is also strongly pH dependent and the recorded value carries no pH. |
| 4HRN | rule 9, two ways | The paper disclaims its own absolute value: the recorded 3.3 nM is about 30-fold weaker than the DARPin's known 90-100 pM because the DARPin was randomly amine-coupled, and serves only to rank the HER2 mutants. Separately, the crystallized HER2 domain IV carries N530D and N571D, which the SPR construct does not; N571D is 3.1 A from the DARPin. *Reason corrected 2026-12-05; see the note below.* |

> **Correction, 2026-12-05 — 4HRN's citation was wrong and its reason was incomplete.**
> Rechecking this row found that `data/primary_paper_check.csv` cited the affinity to
> "PLoS One 2013;8:e73851". That article is a study of *Streptococcus pyogenes* diversity
> and has nothing to do with HER2. The affinity actually comes from Epa VC et al., PLoS
> One 2013;8(3):e59163 (doi 10.1371/journal.pone.0059163, PMC3602593), which is the paper
> SKEMPI cites for this value (PMID 23527120) and is open access. The quote recorded in
> the row is verbatim from that paper; only the article number was wrong, and it was wrong
> in a way that pointed at a real but unrelated paper. Note also that the affinity does not
> come from 4HRN's own primary citation (Jost C et al., Structure 2013;21:1979-1991, PMID
> 24095059), which is subscription-only and was not read.
>
> Reading the correct paper strengthened the verdict rather than changing it. The recorded
> quote, about the HER2-623 expression vector, establishes which construct was measured but
> says nothing about the substitutions, so on its own it did not support the reason given.
> Two things in the paper do. First, the authors disclaim the absolute value: they report
> KD = 3.3 nM for wild-type HER2 with the DARPin, state that random amine coupling of the
> DARPin lowered its known KD of 90-100 pM about 30-fold, and say the figure is usable
> because "only relative affinities of HER2 mutants were needed". Converted at 298 K, the
> recorded 3.3 nM is dG = -11.57 kcal/mol against -13.64 to -13.70 for the authors' own
> 90-100 pM, a gap of 2.10 kcal/mol. A value its own authors describe as an artefact of the
> coupling chemistry cannot serve as an absolute dG, which is rule 9's concern. Second, the
> substitution argument holds, from the structure file rather than from the quote: 4HRN's
> SEQADV records give N530D and N571D against UniProt P04626, DBREF maps chain D residues
> 7-103 to P04626 529-625, and `results/crystal_substitutions.csv` puts residue 49 (N571D)
> 3.1 A from the DARPin. The paper's own interface list names "Asp 549", which under its
> numbering (UniProt minus 22, confirmed on all fourteen residues it lists) is that
> mutated position.
>
> 4HRN was already out of the hold-out, so no filter, count, metric or interval changes.
> The row in `data/primary_paper_check.csv` now carries the correct citation, both reasons
> and three quotes.
>
> **1N8Z, raised by this and settled: it stays.** 1N8Z takes its affinity from the same
> paper (PMID 23527120, KD 1.31 nM, dG -12.11) and **is** in the analysis set, in the
> antibody-antigen group, so it contributed to Part A. Three things were checked. The
> amine-coupling disclaimer does not reach it: trastuzumab was captured on Protein G', not
> amine-coupled, and the authors neither disclaim the trastuzumab figure nor offer another
> in its place, which is what made 4HRN's case decisive. The constructs agree: 1N8Z's DBREF
> maps chain C to P04626 residues 23-629, the whole extracellular domain, mature residues
> 1-607, against the measured 1-623, and the entry carries no SEQADV substitutions. What
> remains is that the paper reports that for the trastuzumab-HER2 complex "complete
> dissociation was not achievable in a practicable timeframe", which bears on k_d and so on
> K_D = k_d/k_a, and that the crystal holds a Fab where the measurement used whole IgG.
>
> **It stays, and the reason is about procedure.** `DECISION 1c`'s check covers the primary
> group only; the antibody-antigen and TCR-pMHC papers were deliberately not read, as the
> scope paragraph above says. This paper was read because 4HRN pointed at it, not because
> 1N8Z's turn had come. Removing 1N8Z would apply a preregistered rule to one complex of
> 277, chosen by the accident of which other complex shares its citation, and would do it
> after Part A's numbers are known. That is a worse error than leaving a questionable value
> in a group of 277 whose papers were all left unread by design. The Fab-against-IgG point
> would in any case reach most of the group, not this complex alone. The fact is recorded
> in `LIMITATIONS.md` instead, and the asymmetry it creates is recorded with it.

**What it kept with a note.** 1REW, 3M62, 3M63, 4CVW, 3S9D, 2DSQ, 2NOJ, 2J1K and 2AW2
raised a question that the rules do not remove them for; each is written out in the
table. The three unexplained construct differences that survive are 3M62 and 3M63
(S102L, 7.8 and 7.0 A) and 4CVW (three substitutions, 19 to 31 A).

**Scope.** The check covers the primary group only. The antibody-antigen and TCR-pMHC
complexes were not read against their papers, and 24 and 12 of them respectively carry a
substitution within 5.5 A of the other side. This is recorded in `LIMITATIONS.md`.

**What was seen.** The papers, the structure files and the recorded Kd values, which rule
9 admits as evidence of which measurement a value came from. No prediction and no metric
was read; the prediction column of the hold-out table was not opened for any of these
complexes.

The verdicts are committed as `data/primary_paper_check.csv`, one row per primary
complex, with the sentence each rests on and its source. The build removes the rows
marked `remove` in a step of its own, so the filter log counts them separately.

**Exclusion is done by PDB code, never by source label.** All 81 training complexes are
present in the candidate pool, but only 56 of them are reachable through rows labelled
"Affinity Benchmark v5.5"; the other 25 arrive via PDBbind and SKEMPI. Filtering on the
source label would leave a quarter of the training set inside the hold-out.

**The exclusion list is now in hand** (closed 2026-11-27, was recorded here as an open
gap). The Kastritis 2011 benchmark table was transcribed from the Supporting Information
of that paper into `data/raw/kastritis2011_benchmark.tsv`, and
`scripts/build_exclusion_set.py` derives `data/kastritis2011_exclusion_set.txt` from it:
**144 entries over 143 unique PDB codes**, 1NVU appearing twice with two different chain
pairings.

Three independent checks on the transcription, all of which hold:

- All 81 complexes PRODIGY was fit on appear in the benchmark it was drawn from. A
  dropped row would almost certainly have broken this.
- The rows carrying a bounded rather than a point Kd are exactly 1IQD, 1NSN and 1UUG,
  which are the three the eLife paper names as removed for a non-unique dG.
- Methods across the 144 split 94 on PRODIGY's reliable list against 50 others. The
  published chain 144 to 122 to 81 then requires 13 reliable and 9 other entries to drop
  between 144 and 122, at the bounded-Kd and interface-gap steps together, leaving 81 and
  41 — and 41 is the count the paper states.
  Per-method naming differs slightly between the benchmark table and the paper's prose,
  so only the totals are treated as verified.

### 3.3 Reproduction check (Part A step 2)

PRODIGY is first run over the 81-complex training set. This is a pipeline check, not a
result. If it does not reproduce, the bug is assumed to be in this project's pipeline,
and no further step runs until it does.

> **DECISION 2 — what counts as a reproduction failure.** **Settled 2026-11-27.**

Reproduction is checked at every level PRODIGY produces, not only on the final dG. The
dataset file reports all nine PRODIGY outputs per complex — six contact classes and three
NIS values — so each level can be compared complex by complex.

Checking only dG would be insufficient for two reasons. First, dG is a linear combination
and an error in one input can be masked by an error in another. Second, AIC selection gave
`ICs_charged-polar`, `ICs_apolar-apolar` and `NIS_polar` a weight of exactly zero in Model
6, so a parsing bug affecting those inputs — `ICs_apolar-apolar` is the largest contact
class, mean 16.6, just ahead of `ICs_charged-apolar` at 16.5 — would be invisible to a dG
comparison while still corrupting
FS1 in Part B, where those features are used.

**Reproduction counts as successful only if all seven criteria below pass.** Not "mostly
agreed".

| # | Criterion | Threshold |
|---|---|---|
| 1 | Complexes where all six contact classes match **exactly** | >= 90% (>= 73 of 81) |
| 2 | Worst disagreement on any single contact class, any complex | <= 2 contacts |
| 3 | Disagreement on each of the three NIS values, any complex | <= 1.0 percentage point |
| 4 | Median disagreement on `DG_pred` across the 81 | <= 0.15 kcal/mol |
| 5 | Worst disagreement on `DG_pred`, any complex | <= 0.5 kcal/mol |
| 6 | Complexes that fail to run at all | 0 |
| 7 | Overall Pearson R against measured values | \|R - 0.737\| <= 0.01 |

Reasoning behind the thresholds:

- **1 and 2.** Contacts are deterministic geometry at a 5.5 A cut-off and do not depend on
  tool versions, so they should match exactly. Criterion 1 is what catches a global bug: a
  wrong chain selection would derange every complex, not a tenth of them. Criterion 2
  allows for structure-specific quirks (altloc, insertion codes, HETATM); 2 contacts is
  about 3% of a typical 64-contact interface.
- **3.** Disagreement here is **expected and is not by itself a bug**: the paper computed
  SASA with NACCESS, while `prodigy-prot` uses freesasa. The threshold is derived from
  what the error costs rather than from the literature — 1 percentage point of NIS is
  roughly 0.19 kcal/mol. The true NACCESS-vs-freesasa discrepancy is not known to this
  project. If NIS turns out to drift systematically beyond this threshold, that is a
  finding for `LIMITATIONS.md`, not grounds for quietly widening the tolerance.
- **4.** The floor is 0.05 kcal/mol: the `DG_pred` column is printed to one decimal, so no
  pipeline can agree with it more closely than that. 0.15 leaves threefold headroom.
- **5.** A quarter of the model's own RMSE of 1.88, so even a complex sitting at the
  tolerance edge cannot change any conclusion. It is tighter than criteria 2 and 3 taken
  together: one contact class off by 2 and both weighted NIS values off by 1 point would
  move dG by up to 2 x 0.227 + 1.0 x 0.187 + 1.0 x 0.138 = 0.78 kcal/mol, so criterion 5
  can fail on a complex that passes 2 and 3. (Corrected 2026-11-29: this sum was first
  given as 0.45, which is the contact term alone, and the criterion was described as what
  accumulates when 2 and 3 are saturated. The threshold of 0.5 is unchanged, and the
  reproduction's worst disagreement, 0.10, is below both figures.)
- **6.** These 81 are the set the model was built on. A complex that will not run means a
  missing dependency on this end, not a problem with the data.
- **7.** A tripwire, not a criterion. If the per-complex checks pass, R follows
  automatically. If the per-complex checks pass and R does not, the bug is in how R is
  being computed.

**Debugging order if reproduction fails:** top to bottom. The first level that disagrees
localizes the fault — contacts point to chain selection or parsing, NIS to the SASA
engine, and dG with contacts and NIS both agreeing points to the wrong coefficients
(Table 3 used in place of Equation 2).

Criterion 1 was set at 90% rather than 95% so that the project does not stall over three
malformed structures. This is a deliberate trade and is recorded as such.

### 3.3a Residues PRODIGY silently deletes

Added 2026-12-09, after every part had been scored, when an external review of the
repository found it. The flaw is in the tool, the asymmetry it creates is in this
project's data, and neither was known when Parts A to C ran.

> **DECISION 20 — insertion-code residues, and the renumbering that answers them.**
> **Settled 2026-12-09, after the effect was measured on a sample and before anything was
> rescored.**
>
> **The flaw.** `prodigy_prot/modules/parsers.py` (version 2.5.1, lines 98-102) deletes
> every residue whose PDB insertion code is not blank, with no warning and no entry in any
> log:
>
> ```python
> # Insertion code check
> for c in chains:
>     for residue in c.get_residues():
>         if residue.get_id()[2] != " ":
>             c.detach_child(residue.id)
> ```
>
> **Why it matters here and not in the paper.** The 81 training structures come from the
> authors' own archive, which is renumbered: **not one** of them carries an insertion code.
> The hold-out structures come straight from RCSB and do. Counted over the analysis set:
> 96 of 277 antibody-antigen complexes lose 1054 residues between them, 23 of 54 TCR-pMHC
> lose 31, and 2 of 48 primary lose 6. For antibodies the Kabat scheme puts those
> insertions in the CDR loops that touch the antigen. So the model was fitted on whole
> interfaces and tested here on truncated ones, and the degradation Part A reports is
> measured across that asymmetry.
>
> `ics_total` is parsed from PRODIGY's own output, so the contact counts section 3.7 uses
> are truncated in the same way.
>
> **What was measured before deciding.** Fourteen affected complexes were rescored twice,
> once as the project scored them and once after renumbering each chain's residues
> sequentially so that no insertion code remains. The direction could not be reasoned out
> in advance, because Equation 2 carries mixed signs — polar/apolar at +0.22671 and
> polar/polar at -0.19577 — so losing residues can push the prediction either way
> depending on which contacts go with them.
>
> | Class | Sampled | Mean change in predicted dG on renumbering |
> |---|---|---|
> | antibody-antigen | 6 | **-0.483 kcal/mol** (predicted more strongly) |
> | TCR-pMHC | 6 | +0.033 |
> | primary | 2 | -0.050 |
>
> The sample is representative of the affected antibody complexes by residues lost: 11.8 on
> average against 11.0 over all 96. Restoring the residues adds 3 to 9 interface contacts
> per antibody complex and essentially none for the other two classes, whose insertion-code
> residues lie away from the interface.
>
> **The decision.** Every hold-out structure is renumbered — residues numbered sequentially
> within each chain, insertion codes removed, nothing else altered — and the whole pipeline
> is rerun on the renumbered structures. **The renumbered run becomes the primary result**,
> because the training archive is renumbered and only this makes the two sides comparable.
>
> **The figures as first reported are kept and shown beside it**, labelled as PRODIGY
> scored on structures as deposited. That is how a reader runs the tool on a PDB file, so
> the pair is informative rather than merely a correction: it measures what the silent
> deletion costs in practice.
>
> **What this does not change.** The hold-out's membership, the filters, the exclusion set
> and the grouping are untouched; only the scoring input changes. `dg_exp` is a measured
> quantity and does not move. No verdict rule is rewritten, and every figure that moves is
> reported beside the figure it replaces.
>
> **Expected effect, written down before the rerun.** On the measured sample the antibody
> group's mean signed error should fall by roughly 96/277 x 0.48, about 0.17 kcal/mol, from
> -0.83 toward about -0.66. The TCR-pMHC and primary groups should barely move, which means
> sections 3.6 and 3.7 should stand. The effect on the antibody correlation is **not**
> predicted here: a systematic shift applied to a third of a group adds scatter, and
> whether R rises or falls is left to the rerun rather than guessed at now.
>
> **Status.** Not a new analysis and not exploratory: the same preregistered analyses on
> corrected input. Reported with the same rules as before.
>
> **Addition, 9 December 2026: which records follow the new numbering.** Renumbering the
> coordinates leaves the header records pointing at residue numbers that no longer exist.
> Two scripts in this project read such records, so the choice matters and is recorded here
> rather than left to the code.
>
> MODRES records are rewritten along with the coordinates. `measure_modified_residue_bias.py`
> reads them to find a modified residue and its standard parent, and it checks that the dG
> it recomputes equals the dG the build recorded, which forces it onto the same files the
> build scores. Across the hold-out every MODRES record names a residue that has
> coordinates, so the rewrite cannot make its lookup miss or land on a different residue.
>
> SEQADV records are **also** rewritten where they name a residue that has coordinates, but
> `crystal_substitutions.py` keeps reading the deposited files, because 2586 SEQADV records
> across the hold-out name a residue the crystal never resolved, an expression tag most
> often. Renumbering cannot give those a residue to point at, and for 897 of them the number
> they carry is the new number of some other residue; reading the rewritten files would make
> that script report a substitution where the crystal has none. It therefore reports
> deposited numbering, which a reader can also check against the PDB entry.
>
> HELIX, SHEET, SITE, SSBOND, LINK, CISPEP and DBREF are left as deposited. Nothing in this
> project reads them and PRODIGY ignores them, so in a rewritten file they disagree with the
> coordinates. Any later script that reads them must use `data/structures/holdout`. This is
> recorded in `LIMITATIONS.md` so that it is not rediscovered the hard way.
>
> This addition changes no endpoint, no filter and no prediction. It states which files each
> script reads, and why.
>
> **Erratum, 15 December 2026: the flaw is narrower than stated.** Found while checking the
> rescored results independently, after every part had been rerun. The text of this decision
> is left as written, so that the history shows what was believed when it was settled. Two
> statements in it are inexact.
>
> 1. *"Deletes every residue whose PDB insertion code is not blank."* The loop quoted above
>    removes items from the list it is walking, so it skips the neighbour of each residue it
>    deletes, and that neighbour survives. PRODIGY deletes most residues that carry an
>    insertion code, not all of them. Run through PRODIGY's own `validate_structure` on the
>    168 hold-out files that carry any, 2271 insertion-coded residues become 824: 1447 are
>    deleted and 824 survive.
> 2. *"Lose 1054 residues between them"*, and the 96 of 277, 23 of 54 and 2 of 48 that go
>    with it, count residues and complexes that carry an insertion code **anywhere in the
>    two partner chains**, not residues lost at the interface. What restoring the residues
>    changed at the interface is smaller: 600 contacts added, in 80 of the 379 analysis-set
>    complexes (76 antibody-antigen, 4 TCR-pMHC), and none in the 48 primary complexes, whose
>    interface contacts did not change at all. The non-interacting surface of one of them,
>    1FY8, did, which moved its predicted dG by 0.1 kcal/mol.
>
> The decision itself, to renumber every structure and make the renumbered run primary, is
> unaffected: it removes every deletion whether PRODIGY would have made it or skipped it.
> The 600, the 76 + 4 and the 0 of 48 follow from the committed tables
> (`results/holdout.csv` against `results/holdout_as_deposited.csv`). The 2271, 824 and 1447
> were counted by a check that is not part of `run_all.py` and are not yet reproducible from
> it.

---

### 3.4 Metrics

Pearson R, Spearman rho, MAE and RMSE, each with a bootstrap 95% confidence interval,
resampled by cluster as `DECISION 14` requires.

> **DECISION 15 — the comparator and metric of Part A's primary test.**
> **Settled 2026-12-02.**
>
> `DECISION 10` made Part A's performance against its published figure the first of four
> primary tests, but this section did not say which figure. Section 1.5 offers two honest
> resampling estimates that differ, 0.654 under leave-one-out and 0.636 under 4-fold, and
> each can be measured on all 81 training complexes or on the 69 outside functional
> classes A and AB. Leaving the choice open until the hold-out result existed would have
> let it be made to suit that result.
>
> **Comparator: leave-one-out, measured on the 69 training complexes outside classes A
> and AB.**
> R = 0.642, MAE = 1.63, RMSE = 2.21. That is the headline figure the hold-out is compared
> against.
>
> **Any verdict of degradation must also hold against the 4-fold figure on the same 69**,
> R = 0.622 and MAE = 1.67, which is printed beside it. Because 4-fold is the lower
> number, a claim of degradation against it is strictly the harder claim; requiring both
> means the verdict cannot rest on which resampling scheme was picked. The figures on all
> 81 complexes (LOO R = 0.654, MAE = 1.56) are reported too, since the published 0.737 is
> on all 81 and a reader will want the chain back to it.
>
> **Primary metric: Pearson R, with MAE always beside it.** R is the quantity the
> published figure is in, and the premise this whole project examines is a claim about R.
> But section 3.5 shows R falls when the target varies less, however accurate the
> predictions are: on this hold-out that is a real risk, because the groups differ in the
> spread of their measured affinities. MAE does not have that property. Hence the reading
> rule, fixed here: **a fall in R with no rise in MAE is reported as an effect of spread,
> not as degradation**, and the README says so in those terms.
>
> **Why leave-one-out for the headline.** It fits on 80 of the 81 complexes, so it
> estimates the out-of-sample behaviour of the model that was actually published and that
> the hold-out tests. 4-fold fits on about 61, which is a smaller model, so its figure is
> low by construction rather than by any property of PRODIGY.
>
> **Why the 69 rather than all 81.** The primary hold-out group contains no antibody and
> no TCR-pMHC complex, and the training set contains no TCR-pMHC complex at all, so the 69
> non-antibody training complexes are the closest match in composition that exists.
> Comparing a group with no antibodies against a training figure that is 15% antibody
> would fold a difference in composition into a claim about distribution shift, which is
> the one thing Part A is supposed to isolate.
>
> **Recorded in advance: the choice barely matters.** The four candidate comparators span
> R = 0.622 to 0.654, a range of 0.032. Any degradation worth reporting will be far larger
> than that, so the verdict is unlikely to turn on this decision. It is settled anyway,
> before the hold-out is scored, so that nobody has to take that on trust.
>
> **What was seen.** Training-set figures only, all of them already in section 1.5 or
> computed by `scripts/resample_training_fit.py`, which now prints all four comparators.
> No hold-out prediction and no hold-out metric was looked at.
>
> ***Correction, 2026-12-03, after Part A had run.*** **The 69 are not all
> non-antibody.** They are the training complexes outside functional classes A and AB.
> By their RCSB titles two of them are antibody-antigen complexes filed as NC: 1MLC
> ("monoclonal antibody Fab D44.1 raised against chicken egg-white lysozyme complexed
> with lysozyme") and 2VIS ("influenza virus hemagglutinin, (escape) mutant ... complexed
> with a neutralizing antibody"). A third, 1E4K in class OR, is an IgG1 Fc fragment with
> an Fc receptor: it contains an antibody fragment but not an antigen-binding interface.
> The training set therefore holds 14 antibody-antigen complexes, not 12. The two labels
> above that called the 69 "non-antibody" have been replaced by the accurate description.
> The reasoning, including its description of the 69 as non-antibody, is left as it was
> written, because it is the reason the author gave at the time.
>
> Without 1MLC and 2VIS the comparator would be leave-one-out R = 0.656, MAE = 1.611, and
> 4-fold R = 0.637, MAE = 1.646. **Against those figures the primary group's verdict under
> `DECISION 15a` would be degradation instead of mixed**: the upper end of the hold-out's R
> interval, 0.628, lies below 0.637 but not below 0.622.
>
> The error was found after the verdict was known, and correcting it would move the
> headline in the direction the project expected. **The author kept the preregistered 69
> as the comparator.** The 67-complex figures are a disclosed check: they are printed by
> `scripts/resample_training_fit.py` and `scripts/part_a_holdout.py`, and they appear
> beside the verdict wherever the verdict is reported, never in its place.
>
> Two other statements in this decision were wrong, and are recorded here rather than
> rewritten:
>
> - "**The choice barely matters**" was wrong. The verdict turned on 0.006 in R against the
>   4-fold comparator, and on whether two complexes count as antibodies.
> - The reasoning names the bias of 4-fold (it fits on fewer complexes, so its figure is
>   low) but not the bias of both resampling figures in the other direction. The published
>   model chose its six terms by AIC on all 81 complexes, and neither resampling scheme
>   redoes that choice inside its folds, so both comparators are somewhat too high in R
>   (section 1.5 already calls the optimism figure a lower bound). A comparator that is too
>   high makes a fall on the hold-out look larger. The two errors in this decision — two
>   antibodies inside the 69, and no re-selection of terms — push the comparator in
>   opposite directions, and their sizes are not known to cancel.

> **DECISION 15a — the verdict when R and MAE disagree in strength.**
> **Settled 2026-12-02, after the Part A numbers were known. This is stated first,
> because it is the thing a reader has to weigh.**
>
> `DECISION 15` says R is primary, that MAE is reported beside it, that a fall in R with
> no rise in MAE is an effect of spread, and that any verdict of degradation must hold
> against the 4-fold comparator as well. It does not say what the verdict is when the two
> metrics move in the same direction but with different certainty. The first run of Part A
> landed in exactly that case: the MAE interval excluded both comparators while the upper
> end of the R interval sat 0.006 above the 4-fold comparator. `scripts/part_a_holdout.py`
> had to resolve the ambiguity to print anything, and it resolved it by implementation
> rather than by decision, which is not a preregistered rule.
>
> **The honest exposure, recorded plainly.** This clarification is written with the Part A
> figures in hand: primary group R = 0.463 [0.304, 0.628] and MAE = 2.258 [1.775, 2.803],
> against comparators of 0.642 and 1.631 under leave-one-out and 0.622 and 1.668 under
> 4-fold. Knowing a result before writing the rule that reads it is the move this project
> exists to criticize. Two things limit the damage, and neither removes it: every
> verdict below is defined, not only the one that applies; and the requirement that a
> verdict hold against the 4-fold comparator is left untouched, although weakening it
> would have delivered a cleaner headline. A reader who discounts this decision for being
> post-hoc is entitled to, and section 3.4 carries this paragraph so that they can.
>
> *Corrected 2026-12-03.* This paragraph first gave a third mitigation: that the gap
> "could not have been found before a run, because it is about a pattern in the numbers".
> That was false. Two metrics read against two comparators give a small, finite set of
> outcomes; `DECISION 15` named only some of them, and listing the rest would have found
> the gap before any number existed. It was missed when `DECISION 15` was drafted.
>
> **Three verdicts, the same shape `DECISION 5` uses for Part B.** Let the hold-out's
> bootstrap intervals be compared with both comparators of `DECISION 15`:
>
> 1. **Degradation.** The whole R interval lies below both comparator values **and** the
>    whole MAE interval lies above both. Both signals agree and both are certain.
> 2. **Effect of spread.** The whole R interval lies below both comparator values and the
>    MAE interval does **not** lie entirely above them. This is `DECISION 15`'s original
>    sentence, unchanged: the correlation fell because the target varies less, not because
>    the predictions got worse.
> 3. **Mixed.** Everything else. It covers the case that occurred — MAE established, R
>    short of the stricter comparator — and it also covers nothing moving at all. A mixed
>    verdict is reported with both intervals, both comparators and the difference the
>    sample size could have detected. **It is never written up as degradation, and never
>    as the absence of degradation.** Calling a mixed result "no degradation" would be the
>    same error in the other direction: `DECISION 15` set no equivalence threshold, so
>    this design cannot establish that PRODIGY holds up.
>
> **Why not the two alternatives.** Letting R alone decide would discard the more certain
> of the two signals and report nothing where MAE says something definite. Letting either
> metric establish degradation on its own would be two chances at one claim, which is the
> multiplicity `DECISION 10` exists to prevent.
>
> **Scope.** This fixes how Part A's primary test is read. It changes no filter, no
> comparator, no metric and no interval, and it does not touch Parts B or C.

Headline sentence form: "on an independent set of N primary complexes the contact model
gives R = X [CI] and MAE = Y [CI], against R = 0.642 and MAE = 1.63 under leave-one-out
resampling on the 69 complexes of its own training set outside classes A and AB; the
verdict under
`DECISION 15a` is V."


### 3.5 Hold-out composition

The candidate pool is dominated by antibody-antigen complexes: 369 of the 584 that pass
the method filter come from SAbDab, 63%. (One of the 584 carries no recorded resolution and
is left out of that split.) That is a lower bound on the antibody share, since SKEMPI
contributes antibody complexes of its own. The training set is 15% antibody by
functional class (classes A and AB, 12 of 81). *Corrected 2026-12-03:* by RCSB titles it
is 17%, 14 of 81, because 1MLC and 2VIS, filed as NC, are antibody-antigen complexes too;
the spread table below is by functional class and is labelled so. Pooling a hold-out of that composition into one number would not be comparable
to the published figure, for a reason that is about the metric rather than the model.

**The measured affinities of antibody complexes span a much narrower range.** Within the
training set:

| Group | n | mean \|dG\| | SD | range |
|---|---|---|---|---|
| antibody by class (A, AB) | 12 | 12.04 | 1.07 | 10.3 – 13.6 |
| every other class | 69 | 9.77 | 2.87 | 4.3 – 18.6 |

The ratio of spreads is 2.68, bootstrap 95% CI [1.99, 4.46]; no resample out of 10000 put
it below 1. Pearson R measures how well a prediction tracks variation in the target, so it
falls when the target barely varies, however accurate the predictions are in absolute
terms. Consistently, mean absolute error on those 12 is *lower* than on the rest, 1.09
against 1.46.

**What is and is not claimed here.** The antibody subgroup is n = 12, below the
15-complex floor this project applies to strata. Its correlation is therefore not used:
R on those 12 is 0.360 with a bootstrap CI of [-0.33, 0.77], which supports nothing. The
statement used is about spread, not about association, and spread is estimated far more
stably at this sample size. The floor rules out a class of claims about a small group, not
every look at it.

> **DECISION 11 — hold-out composition.** **Settled 2026-11-27.**

The hold-out is split by complex type **before any metric is computed**, and the split is
determined from curated structural annotation (`DECISION 11a`), not from results.

- **Primary:** complexes of kinds the training set contains, whose composition is
  comparable to it.
- **Secondary:** antibody-antigen complexes, reported separately with their own interval.
- **Third group, added 2026-11-28:** TCR-pMHC complexes, reported separately as well.
- The groups are never pooled into a single headline correlation.

**Why TCR-pMHC is its own group.** The training set contains none at all. Its functional
classes are A, AB, EI, ER, ES, NC, OG, OR and OX; there is no T-cell receptor category
among them. Folding these complexes into the primary set would mix two different things
in one number — a model that fails to generalize, and a model shown a kind of complex it
has never seen. That is the same confound this decision already separates out
for antibodies, and it is handled the same way: by splitting, not by discarding. Every
complex stays in the hold-out.

This keeps all the data, unlike subsampling to match the training composition, and yields
two interpretable numbers instead of one that mixes a model effect with a composition
effect.

**A hypothesis this raises, recorded as unverified.** Range restriction of this kind is a
candidate explanation for part of the 0.74 to 0.31 drop reported by PPI-Affinity, which
draws on the same antibody-heavy sources. If their hold-out is antibody-dominated, some of
that drop measures composition rather than generalization. Neither their numbers nor their
composition have been checked against the original paper. This is a question to settle,
not a finding to cite.

> **DECISION 11a — how complex type is assigned.** **Settled 2026-11-28**, opened the same day.

**Why it had to be decided.** The first implementation assigned type by the source dataset of
whichever row of a code sorted first: SAbDab meant antibody, ATLAS meant TCR-pMHC,
anything else primary. That is wrong in two ways, found on the assembled hold-out before
any metric was computed:

- SKEMPI carries antibody-antigen and TCR-pMHC complexes of its own (HyHEL-5, -10 and -63
  with lysozyme, D1.3, Herceptin, cetuximab; A6, 1G4, DMF5 and other TCRs), and many ATLAS
  codes also have a SKEMPI row, which may sort first. Of 147 complexes the rule called
  primary, roughly 30 are antibody complexes and roughly 30 TCR-pMHC, judged by hand from
  the names in the structures' own records; the exact counts are what this decision will
  produce.
- PPB-Affinity's `Subgroup` column cannot replace it. It is not defined in the paper, is
  never set for a SKEMPI antibody complex, and is set to TCR-pMHC for SAbDab antibodies
  that bind MHC (1W72, 3GJF, 3HAE, 6DDM).

Name matching on the structures' COMPND records is not reliable enough either: names such
as "D5", "NB474" or "XA4813" give no sign that a chain is an antibody, and "immunoglobulin-
like" and "immunoglobulin G-binding" match receptors that are not.

**Options.**

- (a) Use the curated databases: a complex is antibody-antigen if one side contains a chain
  SAbDab lists as an antibody heavy or light chain for that PDB code, and TCR-pMHC if one
  side contains a chain STCRDab lists as a TCR chain and the other an MHC. Needs the two
  databases' summary files.
- (b) Combine every annotation available here (source, `Subgroup`, names in the pool and
  in COMPND) and resolve disagreements by hand, each with a written reason in a committed
  table.

**Cases either option must settle**, since they are neither of the two classes and not
obviously like the training set: 1SBB (a TCR beta chain with a superantigen, no MHC),
4N8V (an NK-cell receptor, KIR2DS2, with HLA), and engineered non-antibody binders (an
affibody in 3MZW, a DARPin in 4HRN).

**Chosen: (a), the curated databases**, as SAbDab2 and STCRDab, implemented in
`scripts/classify_complex_type.py`:

- **Antibody-antigen** if either side contains a chain that SAbDab2 lists as an antibody
  heavy or light chain for that PDB entry. This includes single-domain antibodies (VHH,
  VNAR) and antibody-antibody complexes such as the anti-idiotype pair in 1DVF.
- **TCR-pMHC** if one side contains a chain STCRDab lists as a TCR chain and the other a
  chain it lists as MHC class I or II. MHC-like presenters (CD1, MR1) are not included.
- **Primary** otherwise.

Both databases use the depositors' chain identifiers, the ones in the structure files used
here. Where one physical chain carries two antibody domains, as in an scFv, SAbDab2 names
them by chain plus digit (N1, N2), and those are mapped back to the chain.

**Why (a).** It is the only option whose answer does not depend on judgement exercised on
this hold-out. Both databases assign chain types from sequence and structure, for every
entry in the PDB, independently of any affinity value.

**What it gives**, on the 439 complexes: 298 antibody-antigen, 54 TCR-pMHC, 87 primary,
counting the supplementary rule below. Against the source-of-first-row rule it replaces,
31 complexes move from primary to antibody and 30 from primary to TCR-pMHC. Without the
supplementary rule, 3 would have moved from antibody to primary. (The counts include seven scFv complexes,
3UX9, 5AAM, 5DFW, 5JYL, 5KVE, 6EJG and 6EJM, recovered after this decision was first
written, and 2B2X, admitted under `DECISION 1b`; see the change log. All eight are
antibody-antigen by SAbDab2. Rule 8 of `DECISION 1b` later removed 2B2X again, and
`DECISION 1c` removed 12 primary complexes, so the rule now runs on 429 and gives 297
antibody-antigen, 54 TCR-pMHC and 78 primary.)

**An independent check came out of it.** STCRDab records which TCR, MHC and peptide chains
belong together in each structure. For all 48 TCR-pMHC complexes whose chains
`scripts/resolve_tcr_chains.py` assigned, STCRDab's pairing agrees with it; for the other
six, whose chains come from SKEMPI, it agrees with SKEMPI's.

**Snapshots.** SAbDab2 is updated weekly; the copy used was downloaded on 2026-11-28 and is
pinned by checksum in `scripts/download_data.py`. STCRDab's summary file is older than its
site suggests: the server dates it 2024-09-09 and its newest entry was deposited on
2024-08-21. No TCR-pMHC complex in this hold-out is affected, since all 54 are in it, but a
later structure would be missed.

**Flagged by the script, to be settled by the author.** The rule is applied mechanically,
and the script flags cases where other annotations disagree with it. Six were flagged, all
assigned to primary by the rule as first written:

- **3L5Y, 3RVV, 3RVW** — Fab complexes by their own structure records (M1295 and 4C1 heavy
  and light chains), and listed under SAbDab in PPB-Affinity, but absent from SAbDab2
  altogether: its API returns no entry for any of the three.
- **1SBB** — a TCR beta chain bound to a superantigen, staphylococcal enterotoxin B, with
  no MHC. A TCR chain, but not TCR-pMHC.
- **4N8V** — an NK-cell receptor, KIR2DS2, bound to HLA-A*11:01. MHC, but no TCR.
- **3MZW** — an affibody, an engineered domain derived from protein A, bound to HER2.
  Flagged only because its chain is named "immunoglobulin G-binding protein A"; it is not
  an antibody.

**Decision on the flagged cases.** Taken one at a time, by the author.

- **3L5Y, 3RVV, 3RVW: antibody-antigen**, settled 2026-11-28, by a supplementary rule
  rather than an exception for three codes. *An entry absent from SAbDab2 altogether is
  antibody-antigen if the structure's own records name a heavy and a light chain on one
  side, and PPB-Affinity marks the complex antibody-antigen, by its `Subgroup` or by a row
  taken from SAbDab.* Reason: `DECISION 11a` rests on external annotation, and here three
  independent annotations agree while one database is incomplete; leaving the three in
  primary would put antibody complexes into the group that is compared with the training
  set, which is what `DECISION 11` exists to prevent. The rule applies to exactly these
  three. Neither measured affinity nor predictions were looked at in deciding it.
- **1SBB: primary**, settled 2026-11-28. A TCR beta chain bound to the superantigen
  staphylococcal enterotoxin B, with no MHC; the superantigen binds the TCR from the side,
  bypassing peptide and MHC, so it is not a TCR-pMHC interface. The reason the TCR-pMHC
  group exists — that the training set contains nothing of the kind — does not hold here:
  the training set contains 2AQ3, a TCR V beta domain bound to the related superantigen
  SEC3 (checked against the RCSB entry). Recorded in the script as reviewed. Neither measured
  affinity nor prediction was looked at. **Left for `DECISION 8`:** 2AQ3 carries the
  non-cognate label (NC) in the training set, its TCR being an engineered variant, so
  whether 1SBB counts as non-cognate for the directional prediction in section 6.1 is to be
  settled there, by whatever rule `DECISION 8` adopts for labelling the hold-out.
- **4N8V: primary**, settled 2026-11-28. The NK-cell receptor KIR2DS2 bound to
  HLA-A*11:01 with a vaccinia peptide; no TCR. Same test as for 1SBB: the training set
  does contain MHC class I bound by a non-TCR immune receptor, 1AKJ (HLA-A2 with the
  coreceptor CD8, class OX). **Caveat, recorded so that it stays visible:** the two bind
  different parts of the MHC. CD8 binds the alpha3 domain, below the groove, and does not
  touch the peptide; KIR binds the alpha1/alpha2 platform and contacts the peptide's C
  terminus, closer in geometry to a TCR. Placing 4N8V in the TCR-pMHC group instead would
  have meant redefining that group, now defined by STCRDab alone, for one complex. Neither
  measured affinity nor prediction was looked at.
- **3MZW: primary**, settled 2026-11-28. The affibody ZHER2:342, a 58-residue three-helix
  domain engineered from the Z domain of staphylococcal protein A and affinity-matured
  against HER2. It is not an antibody: it has no immunoglobulin fold and SAbDab2 does not
  list it; it was flagged only because its chain is named "immunoglobulin G-binding
  protein A". The training set contains the same fold with its natural partner (1FC2,
  fragment B of protein A with Fc) and contains non-natural pairs (the eight of class NC).
  Neither measured affinity nor prediction was looked at. **Left for `DECISION 8`**, like
  1SBB: whether an engineered binder counts as non-cognate.

With this the six flagged cases are settled, and the split stands at **298 antibody-antigen,
54 TCR-pMHC, 87 primary**. Rule 8 of `DECISION 1b` later admitted three barnase-barstar
complexes, primary by the databases, and took out 2B2X: 297, 54 and 90. `DECISION 1c`
then took out 12 primary complexes whose cited papers do not support the recorded value:
**297 antibody-antigen, 54 TCR-pMHC, 78 primary**.

---

### 3.6 Removing the systematic error

Added 2026-12-09, after Parts A, B and C had been scored. Part A found that PRODIGY's
error on TCR-pMHC complexes is not scatter around zero but a one-sided offset: 53 of the
54 complexes are predicted to bind more strongly than measured. Whether that offset can be
removed is a question none of Parts A to C asks.

> **DECISION 18 — can the systematic error be removed by a constant?** **Settled
> 2026-12-09, before any constant was computed.**
>
> **Why it exists.** Part A found TCR-pMHC complexes predicted to bind more strongly than
> measured in 53 of 54 cases, by 4.59 kcal/mol [+3.92, +5.27]. An audit that stops at "the
> error is large" leaves open whether it is a removable offset or irreducible scatter, and
> those have different consequences for anyone using the tool.
>
> **What this check cannot deliver, stated before it runs.** Subtracting a constant leaves
> both Pearson R and Spearman rho exactly unchanged, and so does any affine map of the
> predictions. Whatever it finds, PRODIGY will still rank TCR-pMHC complexes no better than
> it does now (R 0.08 [-0.19, 0.33]). Only the systematic part of the error can move. This
> is written down here so that a positive result is not later described as fixing the model.
>
> **The correction.** One constant per complex type, subtracted from `dg_pred`. The
> constant is the **mean** signed error over the complexes of that type in the training
> folds. The median would minimise mean absolute error directly, which is the quantity the
> endpoint below judges; the mean is used instead because it is the plain bias Part A
> already reports and is not chosen to flatter the metric. No claim of optimality is made.
>
> **Estimation.** Repeated 5-fold cross-validation split by cluster, 5 repeats with seeds 0
> to 4, the scheme of `DECISION 6` and `6a`. The constant is computed on the training folds
> and applied to the held-out fold, so no complex contributes to its own correction.
> Reported figures average the five repeats.
>
> **Endpoint, one comparison.** On TCR-pMHC, the reduction in mean absolute error,
> uncorrected minus corrected, with a 95% cluster bootstrap (`DECISION 14`, 10 000
> resamples, seed 0). The correction counts as working if the interval excludes zero.
> Antibody-antigen and primary are reported beside it without a verdict, so this is one
> comparison and not a family: `DECISION 10`'s correction for multiplicity does not apply,
> and the power it would have cost is not spent on two types the question is not about.
>
> **Also reported.** The corrected mean absolute error itself; the fold constants with
> their spread; and a restatement that the correlations are unchanged.
>
> **Status: exploratory** under `DECISION 10`. It is not a fifth primary test.
>
> **What it would and would not license.** The constant is learned from measured affinities
> inside the hold-out. A positive result therefore supports "given a modest number of
> measured complexes of a class, PRODIGY's predictions for that class can be de-biased",
> not "here is a universal correction that can be applied without data". The README states
> it that way or not at all.

---

### 3.7 Where the systematic error comes from

Added 2026-12-09, after section 3.6 had been scored. Section 3.6 established that the
TCR-pMHC error is an offset of about 4.6 kcal/mol and that a constant removes it. It did
not say why the offset is there. This project otherwise answers how badly the model fails
rather than why, and this is the one place where why looks reachable.

> **DECISION 19 — does the contacts-to-affinity relationship account for the TCR-pMHC
> offset?** **Settled 2026-12-09, before any figure was computed.**
>
> **The hazard this design avoids.** PRODIGY's prediction is a linear function of its
> contact counts and NIS terms, so its error is mechanically tied to contacts, and
> regressing the error on contacts would rediscover the model's own equation. Nothing here
> uses `dg_pred`. Both axes carry measured quantities: interface contacts counted from the
> structure, and dG measured in the laboratory.
>
> **The quantity.** An ordinary least-squares line of measured dG on total interface
> contacts, fitted on PRODIGY's 81 training complexes, using the contact counts this
> project computed for them rather than the published ones, since the hold-out's come from
> the same code. That line is the relationship the model was fitted on. It is applied to
> each TCR-pMHC complex of the analysis set, and the quantity is the mean of
> `dg_exp - dG_line`, in the sign convention of Part A: positive means the complex binds
> more weakly than its interface size would suggest.
>
> **Endpoint, reported without a threshold.** Two figures, each with a cluster bootstrap
> (`DECISION 14`, 10 000 resamples, seed 0): the offset the relationship predicts, and the
> fraction it is of the 4.59 kcal/mol measured in Part A. Each draw resamples TCR-pMHC
> clusters and the 81 training complexes together, so that the numerator and the
> denominator move together and the ratio's interval accounts for it. **No verdict is
> attached and no threshold is set**: the result is "this much of the offset is accounted
> for by interface size alone", whatever that turns out to be. Fixing the line and
> resampling only the TCR-pMHC side would give a narrower interval and a dishonest one,
> since the line is itself estimated from 81 points.
>
> **Range overlap, checked before the figure is read.** A line fitted on the training
> complexes says nothing reliable where TCR-pMHC complexes have contact counts outside the
> training range. The share of TCR-pMHC complexes inside that range is reported, and the
> endpoint is repeated on that subset as a sensitivity.
>
> **Reported beside it, with no verdict.** The same offset for the antibody-antigen and
> primary hold-out groups. The primary group's should come out near zero if the method is
> sound, since Part A found that group has almost no bias.
>
> **What this cannot establish.** That interface size *causes* the error. A matching figure
> is consistent with the mechanism and does not prove it. The line is also a one-predictor
> simplification of a model with six contact classes and three NIS terms, so the fraction
> is a statement about interface size and not a decomposition of PRODIGY's equation.
> Measured dG in the two sets comes from different methods, temperatures and eras; Part A
> step 2 reproduced the training contacts exactly, which limits that worry without removing
> it. Near-copies inside the 81 are not grouped when resampled, which makes that part of
> each interval slightly narrow.
>
> **Status: exploratory** under `DECISION 10`. Not a primary test.

---

## 4. Part B — head-to-head

### 4.1 Design

- **Train** = the 81-complex cleaned dataset.
- **Test** = the Part A hold-out.
- PRODIGY only predicts; it is already trained.
- Own models are trained on the same 81 with nested CV for hyperparameters.
- Both are measured on the same test, with the same metrics, and the bootstrap is taken
  on the **difference**, not on each metric separately.

### 4.2 Feature sets

- **FS1** = PRODIGY's own features: 6 contact classes by polarity, plus NIS apolar and
  NIS charged. Answers: is the limitation the functional form?
- **FS2** = FS1 + interface mobility, loop fraction, resolution, hydrogen bonds, salt
  bridges. Answers: is the limitation the feature set?

No third feature set. No fourth model class.

### 4.3 Model classes

Ridge, gradient boosting, random forest. No neural networks: on 81 training points they
overfit, and that is shown with a number rather than hidden.

### 4.4 Validation

**Settled by project rules:** repeated nested CV, 5x5, split by complex rather than by
row. Every random seed fixed. *How the cross-validation becomes a prediction on the
hold-out, the grids and the seeds: `DECISION 16`.*

### 4.5 Learning curve

R on the hold-out against training-set size at **20, 40, 60, 81**, for PRODIGY, FS1-ML
and FS2-ML on the same axes, with spread across repeats shown. Drawn regardless of how
anything else turns out.

*Amended 2026-12-05 by `DECISION 16`:* the curve plots MAE, with R beside it, on the
primary hold-out, and is exploratory. Points 1, 2 and 3 of `DECISION 16` also fix which
model predicts the hold-out, the search grids and seeds, and the FS2 features.

> **DECISION 4 — primary metric for the head-to-head.** **Settled 2026-11-30.**
>
> One metric is named as primary in advance; the others are reported alongside it.
>
> Context added 2026-11-27, from section 3.5: Pearson R depends on the spread of the
> target as well as on the quality of the predictions, and the hold-out's composition
> differs from the training set's in exactly that respect. RMSE and MAE do not have this
> property. That is an argument for not making R primary, but the choice is still open,
> and R remains what the published work reports, which is worth something for
> comparability.
>
> **Chosen:** MAE, in kcal/mol, on the primary hold-out. Pearson R, Spearman rho and RMSE
> are reported alongside it for every model, each with its interval, together with the MAE
> of a constant prediction (the mean measured dG of the 81 training complexes) as a
> reference. If MAE and another metric rank the models differently, the README says so.
>
> **Reason:** Part B asks whose predictions are closer to the measured dG, and MAE answers
> that in kcal/mol. It is the quantity Part C models. Unlike R it sees a constant shift, and
> it does not get worse merely because the affinities span a narrow range; the constant
> prediction shows when that range makes a small MAE easy. Unlike RMSE it does not rest on a
> few complexes: on the training set the 4 worst of 81 carry 44% of PRODIGY's squared error
> and 19% of its absolute error (`scripts/training_set_composition.py`).

> **DECISION 5 — what difference counts as meaningful.** **Settled 2026-11-30.**
>
> For example: dR >= 0.10 with a confidence interval on the difference that excludes
> zero. The number is fixed here, before any comparison is run.
>
> **Chosen:** a threshold of 0.25 kcal/mol on the difference in MAE (the metric of
> `DECISION 4`) between a model and PRODIGY, with three possible verdicts, the same in both
> directions. The interval is the 95% bootstrap interval on the difference, resampled by
> cluster as `DECISION 14` requires.
>
> 1. **Meaningfully better or worse:** the difference is at least 0.25 and its interval
>    excludes zero.
> 2. **Practically the same:** the whole interval lies within +/-0.25.
> 3. **Unclear:** anything else. The interval and the detectable difference are reported.
>    Unclear is never written up as "the same".
>
> **Reason:** 0.25 kcal/mol is a factor of 1.5 in Kd at 25 C and 18% of PRODIGY's own
> training MAE of 1.41. It is the author's judgement of what matters in practice and comes
> from no paper. Without a threshold, a difference too small to matter could count; at 0.50
> a model that cut the error by 30% would not.
>
> **What the primary complexes can resolve, stated in advance**
> (`scripts/head_to_head_power.py`, spread of paired differences on the training set; which
> model was better was not computed). The low end treats every complex as independent, the
> high end treats the near-copies in a group as one complex. The training set may
> understate the spread on new complexes.
>
> | Against PRODIGY | 95% half-width | Detected with 80% power |
> |---|---|---|
> | ridge | 0.14 – 0.19 | 0.20 – 0.27 |
> | random forest | 0.30 – 0.35 | 0.42 – 0.50 |
> | gradient boosting | 0.35 – 0.42 | 0.51 – 0.60 |
>
> So for the forest and boosting a true difference of 0.25 would usually come out as
> unclear, and "practically the same" is out of reach; only ridge can reach it.
>
> *Recomputed 2026-12-02 on the 48 primary complexes that `DECISION 1c` leaves, worth 35
> to 48 independent ones; the table as first written was for 60, worth 35 to 60. The
> threshold of 0.25 is unchanged — it was chosen from what matters in practice, not from
> what this sample can detect — and the conclusion drawn from the table is unchanged too.
> The best case is what narrowed: the figures stated on the right of each range, which
> assume the near-copies behave as one complex, are the same, because the smaller sample
> happens to carry the same effective size.*

> **DECISION 5a — how test 2 is corrected for multiplicity, and what it contains.**
> **Settled 2026-12-03, before any Part B model was trained or scored.** Part A's result
> was known by then; no Part B prediction, difference or metric was.
>
> **The gap.** `DECISION 10` applies Holm's procedure to the comparisons of test 2. Holm
> works on p-values: it sorts them and compares each with 0.05/3, 0.05/2 and 0.05. The
> verdicts of `DECISION 5` are read off an interval, not a p-value, and nothing said how
> one meets the other. Left open, the script would have settled it, which is what
> happened in Part A and led to `DECISION 15a`. A second gap: Part B has three model
> classes and two feature sets, so six comparisons with PRODIGY, while `DECISION 10`
> speaks of three without saying which.
>
> **Correction: Bonferroni intervals.** Each of the three comparisons is read off a
> **98.3% interval** (1 – 0.05/3) on the difference in MAE instead of a 95% one. The
> three verdicts of `DECISION 5` and the threshold of 0.25 kcal/mol are unchanged; only
> the width of the interval they are read from changes. The three intervals hold together
> with 95% confidence, so the chance of any false verdict among them is at most 5%, for
> "meaningfully better or worse" and for "practically the same" alike.
>
> This replaces Holm with Bonferroni inside this one family. With three comparisons the
> two differ little, and Holm has no simple interval form: its step-down order would make
> each comparison's interval depend on the others' p-values, and leave unsaid what verdict
> a comparison gets after the procedure stops.
>
> **Test 2 holds the three comparisons on FS1:** ridge, random forest and gradient
> boosting, each trained on PRODIGY's own features, against PRODIGY. That is the question
> of section 4.2, form or features, and it is the head-to-head the project may never cut.
> The three comparisons on FS2 form a separate family, read off 98.3% intervals in the
> same way, and are **exploratory** under `DECISION 10`: FS2 is the second item on the list
> of things to cut, and a primary test cannot rest on it.
>
> **What this costs, stated in advance** (`scripts/head_to_head_power.py`, same spreads as
> the table above, primary group only):
>
> | Against PRODIGY | 98.3% half-width | Detected with 80% power |
> |---|---|---|
> | ridge | 0.17 – 0.23 | 0.23 – 0.31 |
> | random forest | 0.36 – 0.43 | 0.49 – 0.58 |
> | gradient boosting | 0.43 – 0.51 | 0.58 – 0.70 |
>
> Intervals widen by a factor of about 1.22. For the forest and boosting a true
> difference of 0.25 was already likely to come out as unclear and now is more so;
> "practically the same" stays within reach for ridge only, and only if its observed
> difference is small. The threshold is not moved to make up for this, because it was
> chosen from what matters in practice and not from what the sample can detect.

> **DECISION 16 — how Part B is run.** **Settled 2026-12-05, before any Part B model was
> trained or scored and before any FS2 feature was computed.** Part A's result was known by
> then; no Part B prediction, difference or metric was.
>
> **The gap.** Sections 4.1 to 4.5 named the models, the feature sets and "nested CV, 5x5",
> but not which model predicts the hold-out, which settings are searched, how the FS2
> features are measured, or what the learning curve plots. Left open, the script would
> have settled each of these, which is what happened in Part A and led to `DECISION 15a`.
>
> **1. One model per class, fitted on all 81, predicts the hold-out.** For each model class
> and feature set, the inner search of point 2 is run once on all 81 training complexes;
> the chosen setting is refitted on all 81, and that one model predicts the hold-out. This
> is the model compared with PRODIGY, which was also fitted on all 81. The nested 5x5
> cross-validation is kept for what it measures, the performance of the whole procedure on
> the training set: its MAE and R are reported beside PRODIGY's leave-one-out and 4-fold
> figures of `DECISION 15`, as descriptive context, and decide nothing. Averaging the 25
> outer-fold models was rejected: each saw about 65 complexes, and the average is an
> ensemble that none of the three model classes is. The bootstrap on the hold-out resamples
> clusters with the fitted model held fixed, so the variation from training is not in the
> interval; `LIMITATIONS.md` records this, as it does for Part C.
>
> **2. Search grids, seeds and the selection criterion.** Every grid is fixed here and is
> not widened after the first run.
>
> | Model | Searched | Fixed |
> |---|---|---|
> | ridge | `alpha`: 20 values evenly spaced on a log scale from 0.01 to 1000 | features standardized inside each fold, on its training part only |
> | random forest | `min_samples_leaf` in {1, 5, 10} x `max_features` in {0.33, 0.67, 1.0} | 500 trees; the grid of `DECISION 6a` |
> | gradient boosting | `max_depth` in {1, 2, 3} x `n_estimators` in {100, 200, 400} | `learning_rate` 0.05 |
>
> Anything not named is left at its scikit-learn 1.9.1 default. The inner search is 5-fold
> cross-validation repeated 5 times, split by complex; it chooses the setting with the
> lowest mean **MAE**, the metric of `DECISION 4`, so a setting is chosen by the quantity
> it is judged on and not by a few large errors. A tie goes to the setting listed first.
> Seeds: the five repeats of every cross-validation use seeds 0 to 4, and every model with
> a random element uses `random_state = 0`.
>
> **3. The FS2 features.** "Interface" means the same in all of them: the residues with any
> heavy atom within **5.5 A** of a heavy atom of the other partner, PRODIGY's own contact
> cut-off. Each feature is computed the same way on the 81 training structures and on the
> hold-out.
>
> - **Interface mobility** — the normalized interface B-factor of `DECISION 3`: the mean
>   B over the heavy atoms of the interface residues, divided by the mean B over the heavy
>   atoms of all amino-acid residues of both partners. Heavy atoms with occupancy 0 are
>   left out of both means: they were placed in the model but not seen in the electron
>   density, and some files give them B = 0, which would read as a perfectly rigid atom.
>   They still count for the interface and for every other feature, as they do in
>   PRODIGY's contacts. *Amended 2026-12-06, see the change log.* It is computed on **every**
>   structure Part B uses, the training set's up to 3.3 A and the hold-out's up to 3.0 A,
>   not only on those at 2.5 A or better. Resolution is in FS2 beside it, which is what
>   section 5.4 requires of any use of B. At poor resolution the ratio compresses toward 1
>   and so hides mobility rather than inventing it; `LIMITATIONS.md` records this. The
>   alternative, FS2 only on structures at 2.5 A or better, was rejected: it would train on
>   about 50 complexes and test on 35 primary, so FS2 would be compared with PRODIGY on
>   other complexes than FS1 and the question of section 4.2 would no longer be fair. This
>   definition is also that of feature 2 of `DECISION 7`, whose interface was not defined
>   either.
> - **Loop fraction** — the fraction of interface residues, both partners together,
>   that lie in no HELIX record (of any class) and no SHEET record of the PDB file from
>   RCSB. The hold-out files carry these records; the authors' archive of the 81 does not,
>   so the 81 are downloaded from RCSB, their chains matched to the archive's A and B
>   through the labels of the Kastritis table, and the sequences checked against the
>   archive's. If a training complex cannot be matched, the script stops and reports it; it
>   does not guess. DSSP was not chosen because it is an external program outside Python,
>   and its Python port requires PyTorch. This definition is also the one section 5.3 uses.
> - **Hydrogen bonds** — the number of pairs of a nitrogen or oxygen atom of one partner
>   and a nitrogen or oxygen atom of the other within **3.5 A**. Crystal structures rarely
>   carry hydrogens, so no angle is tested, and some pairs counted, such as two backbone
>   oxygens, are not hydrogen bonds; `LIMITATIONS.md` records this.
> - **Salt bridges** — the number of pairs of residues, one from each partner, in which
>   a carboxylate oxygen of Asp or Glu (OD1, OD2, OE1, OE2) lies within **4.0 A** of a
>   side-chain nitrogen of Lys (NZ) or Arg (NE, NH1, NH2). Each pair of residues counts
>   once. The 4.0 A criterion is that of Barlow and Thornton, J Mol Biol 1983;168:867-885
>   (PMID 6887253), checked against its abstract. His is left out because its charge in
>   the crystal is unknown.
> - **Resolution** — in angstroms, from the structure's header, as in `DECISION 7`.
>
> **4. The learning curve.** Section 4.5 is replaced as follows. It plots **MAE**, with R in
> a second panel beside it for comparison with the literature; MAE leads, for the reasons of
> `DECISION 4` and `DECISION 9a`. It is computed on the **primary** hold-out, the group of
> test 2. At training sizes 20, 40 and 60, 20 random subsets of the 81 are drawn without
> replacement (seeds 0 to 19), and on each the whole procedure of points 1 and 2 is run;
> at 81 there is one subset, so no spread, and the plot says so. Each subset is drawn as a
> point and the median as a line. "PRODIGY" at a given size is its six-term equation
> refitted on that subset; the published PRODIGY is drawn as a horizontal line. The curve
> is **exploratory**, is added to `DECISION 10`'s list by name, and is drawn whatever it
> shows.
>
> *Amended 2026-12-06, before the curve was computed.* Section 4.5's "FS1-ML and FS2-ML"
> did not say which model class. The curve has **all three**: one row of panels per
> class, MAE and R side by side, and every panel shows PRODIGY refitted, the class on FS1,
> the class on FS2 and the published PRODIGY. Every model at a given size and seed is
> trained on the same subset. The spread shown is over the 20 subsets; no bootstrap over
> hold-out clusters is added to the curve. At 81 the three classes are the models of
> point 1, whose intervals the head-to-head already reports.

---

## 5. Part C — the error model

### 5.1 Target

```
y = |dG_pred - dG_exp|
```

on each hold-out complex. Absolute error, not signed: the question is when the model can
be trusted. Signed error is a single secondary figure, not a second branch of analysis.

### 5.2 Primary endpoint

> **DECISION 6 — the primary endpoint of Part C.** **Settled 2026-12-02.**
>
> Background: the best available in-sample proxy for conformational rearrangement
> (i_rmsd, a directly measured quantity) showed essentially no relationship with PRODIGY's
> error (rho = 0.034, CI [-0.187, +0.253]). A weaker proxy is unlikely to do better
> in-sample. All of that was measured inside the training set, where R is high; the
> hold-out is a different regime and nobody has looked there.
>
> - (a) Keep normalized interface B-factor as the primary endpoint, accepting that the
>   better proxy gave zero in-sample.
> - (b) Make the out-of-distribution question itself primary: does the mobility-error
>   relationship on the hold-out differ from the known in-sample value of rho ~ 0.03?
> - (c) Make general error predictability primary, with mobility as one candidate feature
>   among several.
>
> An earlier review recommended (b), on the grounds that the benchmark is known in
> advance, the test is directional, and the result is informative either way. That
> recommendation was computed at n = 90. The subset Part C actually has is smaller, and at
> its size (b) cannot work: comparing two correlations carries the error of both, so
> detecting a difference from the in-sample 0.034 with 80% power would need a hold-out rho
> of 0.52 to 0.54 on the primary complexes, or 0.36 to 0.37 on all three types pooled
> (corrected 2026-12-05 for the Fieller factor, see section 5.7),
> against an in-sample interval that tolerates nothing above +0.253
> (`scripts/part_c_power.py`). The recommendation is recorded here; it was not followed.
>
> **Chosen: (c), general error predictability.** The primary endpoint is the
> cross-validated Spearman correlation between the error the model predicts and the error
> PRODIGY actually makes, with its 95% bootstrap interval resampled by cluster. The model
> is a **random forest** with hyperparameters and seed fixed in the script before it is
> run, fitted on the features of `DECISION 7` in repeated nested cross-validation (5x5)
> split by cluster, never by complex, as `DECISION 14` requires. Variance explained (R^2)
> against an intercept-only model, which predicts the mean error for every complex, is
> reported alongside it as a secondary figure and never in its place.
>
> **Fitted on all three complex types, with complex type as a feature.** This settles the
> question section 5.4 left open. Part C's subset carries the 2.5 A threshold of
> `DECISION 3` and is X-ray only, which leaves 219 complexes in 178 clusters: 160 antibody
> in 138, 35 primary in 30, 24 TCR-pMHC in 10. Fitting on the 35 primary alone is the
> cleaner question but has no power (see 5.7). Pooling without complex type as a feature is
> excluded, because 73% of the subset is antibody-antigen and the training set shows that
> group has a 2.7x smaller spread (SD) of affinities and a *lower* mean absolute error (1.09
> against 1.46, section 3.5): a correlation on the pooled set could be a difference between
> groups reported as a relationship within them. Complex type as a feature holds that
> difference, so the other features answer what is left. `DECISION 11` forbids pooling the
> groups into one headline *correlation* of prediction against measurement; the quantity
> here is predicted error against actual error, a different object, so that prohibition
> does not reach it.
>
> **The 35 primary complexes are reported every time**, as a pre-specified secondary
> result with their own interval and their own power, whatever they show. (Secondary
> here means exploratory in the sense of `DECISION 10`, which allows four primary tests
> and no more.) If the pooled
> result is positive and the primary subset's interval does not exclude zero, that is the
> finding, stated in those words: the relationship is visible on the pooled subset, and
> 30 clusters cannot resolve it on the primary group.
>
> **One-sided, in the direction of predictability.** The alternative is rho > 0: the error
> model does better than chance. The mobility hypothesis is carried separately, by the
> directional statement in section 6.2. A relationship in the opposite direction is
> reported as what was found and never counted as support.
>
> **Reason:** three, in order of weight.
>
> 1. It is the question `CLAUDE.md` sets for Part C — whether the absolute error can be
>    predicted from interface properties — rather than a narrower one put in its place.
> 2. A null result means something under (c) and nothing under (a) or (b). The better proxy
>    already gave zero in-sample, so a zero from the B-factor cannot be told apart from the
>    proxy being poor. Under (c) mobility is one named feature of several and its failure is
>    a result about mobility, not about whether error is predictable at all.
> 3. It is the only option with power at the sample size that exists.

> **DECISION 6a — what the endpoint of Part C measures, how it is read, and what the inner
> loop tunes.** **Settled 2026-12-05, before any Part C feature was computed or any error
> model was fitted.**
>
> **What was known when this was written, recorded first.** Part A had been scored. Its
> README reports PRODIGY's mean absolute error by complex type on the analysis set: 2.26
> kcal/mol on the primary group, 2.03 on antibody-antigen, 4.64 on TCR-pMHC. That is the
> group mean of Part C's target, on a superset of Part C's subset. The first change below
> was prompted by it. The flaw it corrects was visible without it: `DECISION 6` itself cites
> the training set's difference in error between groups (1.09 against 1.46). And the change
> goes against the convenient outcome: it takes away a correlation the pooled endpoint would
> have produced for free, so it makes a positive result harder, not easier.
>
> **1. The endpoint is ranked within complex type.** `DECISION 6` made complex type a feature
> so that "the other features answer what is left". The endpoint it fixed did not measure
> what is left: a Spearman correlation over all 219 complexes credits the model with the
> difference between the groups too. A model that knew nothing but complex type would rank
> every TCR-pMHC complex above the rest and score a positive rho, without a single interface
> property, and the question `CLAUDE.md` sets for Part C is about interface properties.
>
> The endpoint is therefore the **within-type rank correlation**. Inside each complex type,
> the predicted error and the actual error are each converted to ranks (ties averaged) and
> divided by the size of the group, so that every group is on the same 0-to-1 scale. The
> Pearson correlation of these within-type ranks, over all complexes together, is the
> endpoint. A difference between the groups cannot enter it, because every group's ranks
> span the same range. What is left is whether the model puts the complexes of one type in
> the right order. It weights each group by its number of complexes, so it remains mostly a
> statement about antibody-antigen complexes, as `LIMITATIONS.md` says.
>
> Complex type stays a feature. It no longer earns the model anything in the score, but it
> lets the forest learn a different relationship in each group.
>
> The secondary R^2 changes in the same way: it is measured against a model that predicts
> each type's mean error, taken from the training folds, not against a single mean. On the
> 35 primary complexes, a single type, the within-type rank correlation is the ordinary
> Spearman correlation, so that secondary result is unchanged.
>
> **2. The one-sided test is read off the 5th percentile.** `DECISION 6` set a one-sided
> test of rho > 0 but gave the interval as a 95% one, and a two-sided 95% interval that
> excludes zero is a one-sided test at 0.025, not the 0.05 of the power table in 5.7. The
> rule: **the endpoint is positive if the 5th percentile of its cluster bootstrap is above
> zero**, a one-sided test at 0.05. The two-sided 95% interval is reported beside it for
> reading and decides nothing.
>
> The bootstrap resamples whole clusters of the out-of-fold predictions, as `DECISION 14`
> requires, and recomputes the within-type ranks in every resample. With five repeats of
> the cross-validation, the endpoint is the mean of the five repeats' correlations, in the
> point estimate and in every resample, which is how Part A's comparator was formed. The
> bootstrap treats the out-of-fold predictions as fixed and does not refit the model, so
> the interval is somewhat narrower than the truth; `LIMITATIONS.md` records this. A
> permutation test of the whole pipeline would not have this flaw, but it takes hours and
> needs its own rule for permuting clusters, and it is not run.
>
> **3. The inner loop tunes a small grid.** `DECISION 6` fixed the forest's hyperparameters
> and called the cross-validation nested, which leaves the inner loop nothing to do;
> `CLAUDE.md` requires nested cross-validation. The grid, fixed here:
> `min_samples_leaf` in {1, 5, 10} and `max_features` in {0.33, 0.67, 1.0}, nine
> combinations, with 500 trees. Outer loop: 5 folds split by cluster, repeated 5 times with
> seeds 0 to 4. Inner loop: 5 folds split by cluster inside each outer training set, choosing
> the combination with the lowest mean squared error on the absolute error. The grid is not
> widened or changed after the first run.
>
> **Power.** The table in 5.7 describes a correlation over n complexes, and the within-type
> correlation is one, so it applies approximately, with about three degrees of freedom
> fewer for the three groups ranked apart. That changes no figure at two decimals: power
> at rho = 0.20 on 219 complexes is 0.89 at n and at n - 3 (`scripts/part_c_power.py`;
> corrected 2026-12-05 for the Fieller factor, see section 5.7; before the correction it read 0.88 and 0.87). What it cannot say is how large the effect is once the
> difference between groups is taken out; that effect is likely smaller than a pooled one
> would have been, and that is the honest price of asking the right question.

> **DECISION 6b — how complex type enters the model, how importance is measured and when
> it is above zero, what the direction of a feature is, and what counts as agreement.**
> **Settled 2026-12-07, before any Part C feature was computed for Part C or any error
> model was fitted.**
>
> **What was known when this was written, recorded first.** Part A, the head-to-head of
> Part B on FS1 and FS2, its learning curve and the strata of `DECISION 9a` had all been
> scored, and their results are in the README. Two of them touch Part C. The strata showed
> that PRODIGY's MAE does not differ detectably between thirds of interface contacts
> (`ics_total`, feature 4 of `DECISION 7`), while its mean signed error does: complexes
> with few contacts are predicted too weak and those with many too strong. And
> `scripts/fs2_features.py` had computed the B-factor ratio and the loop fraction on the
> hold-out for Part B; their medians by complex type had been seen (B-factor ratio 0.92
> primary, 0.85 antibody-antigen, 0.76 TCR-pMHC; loop fraction 0.42, 0.55, 0.51). Neither
> had been set against PRODIGY's error, and nothing below depends on either.
>
> The cover of this document listed three terms Part C left undefined. Writing them down
> found a fourth: section 6.2 asks for the "partial direction" of the B-factor ratio to be
> positive and does not say how it is measured. All four are fixed here. The author chose
> each from the options put to her.
>
> **1. Complex type is three 0/1 columns, permuted as one feature; every other feature is
> permuted within its type.** Each complex has a 1 in the column of its type (antibody-
> antigen, TCR-pMHC, primary) and 0 in the other two. A single column coded 0, 1, 2 was
> rejected: the order of the codes is arbitrary, and a tree could not split the middle code
> from the other two in one step. For importance, the type of each test complex is shuffled
> among the test complexes and the three columns are rewritten from the shuffled type, so
> complex type gets one importance, not three. Every other feature is shuffled only among
> test complexes of the same type. The endpoint of `DECISION 6a` ranks errors within type,
> and importance should measure the same thing; shuffling across types would give an
> antibody-antigen complex the contact count of a TCR-pMHC one, a combination that does not
> occur, and would let importance credit the difference between types that `DECISION 6a`
> took out of the score. Where a type has a single complex in a test fold, shuffling it
> changes nothing and its contribution is zero.
>
> **2. Importance is the rise in squared error, and it is above zero when the 5th
> percentile of its cluster bootstrap is.** Each outer fold of each of the five repeats has
> a fitted model and its test complexes. For each feature the test complexes' values are
> shuffled 10 times, with seeds fixed in the script; for each complex, the rise is the mean
> over the 10 shuffles of its squared error with the feature shuffled, minus its squared
> error without. A fold's importance is the mean rise over its complexes, and the 25 fold
> importances are reported with their mean and spread (minimum, quartiles, maximum), as
> section 5.6 requires. Squared error is what the inner loop tunes on (`DECISION 6a`, point
> 3); the drop in the endpoint itself was rejected, because on a fold of about 44
> complexes, five of them TCR-pMHC, a within-type rank correlation is too noisy to compare
> twice. The test: every complex's rise is averaged over the five repeats, whole clusters
> are resampled 10 000 times with seed 0 as everywhere else, and the importance is **above
> zero if the 5th percentile of the resampled mean rise is above zero**, a one-sided test
> at 0.05, read the same way as the endpoint. The two-sided 95% interval is reported beside
> it and decides nothing. Like the endpoint's, this bootstrap holds the fitted models
> fixed, which makes it somewhat narrower than the truth. Importance is computed and
> reported for all eight features; only the B-factor ratio's is a named test (section
> 6.2), and the others are descriptive.
>
> **3. The direction of a feature is read off partial dependence.** For each of the 25
> fold models, the feature is set to the 75th percentile of its values in that fold's
> training complexes for every test complex, and the mean predicted error is taken; then
> the same at the 25th percentile. The fold's direction is the first minus the second.
> The direction is **positive if the mean of the 25 is above zero**, and the 25 are
> reported with their spread. The rank correlation between the feature and the predicted
> error was rejected: it mixes the feature's own effect with that of features correlated
> with it, resolution above all. The direction is a sign and not a second test. It is read
> only when importance is above zero: section 6.2's prediction is **supported** if the
> B-factor ratio's importance is above zero and its direction is positive, and not
> supported otherwise. Importance above zero with a negative direction is reported as a
> relationship opposite to the prediction, as section 6.2 already says, and never counted
> as support.
>
> **4. Agreement in section 5.3 is the same verdict on section 6.2.** The robustness check
> runs everything again with the loop fraction in place of the B-factor ratio, predicting
> the same direction: more loop at the interface, larger error. The two runs **agree** if
> both give section 6.2's prediction the same verdict, supported or not supported, by the
> rules of points 2 and 3. If they disagree, that is the finding and the README states
> which proxy carries the result. The endpoint of both runs is reported side by side and
> does not decide agreement: a single feature of eight barely moves it, and the check is
> about the proxy for mobility.
>
> **These rules hold in every Part C run:** the primary run, the loop-fraction check of
> section 5.3, the 3.0 A subset of `DECISION 3` and the ten-feature set of `DECISION 7`.

### 5.3 Pre-specified robustness check

The same test run with **loop fraction** substituted for B-factor. Agreement means the
conclusion is robust; disagreement shows which proxy is producing an artefact.
*Defined 2026-12-07 by `DECISION 6b`, point 4:* agreement is the same verdict on section
6.2's prediction in both runs.

### 5.4 B-factor handling

Raw B-factors are not used. Mean B depends on resolution, refinement protocol, overall
scaling and solvent content roughly as strongly as it depends on genuine mobility. Using
raw B and resolution as two separate features would leave them confounded, permutation
importance would split the contribution arbitrarily, and a test of the entropy hypothesis
would become a test of crystal quality.

Three measures, all three fixed here:

1. Normalize B within each structure.
2. Apply a resolution threshold.
3. Exclude NMR and cryo-EM structures, where B is either absent or not the same physical
   quantity.

Normalization and threshold are both needed. At low resolution B-factors become more
uniform and the interface-to-chain ratio compresses toward one; normalization removes
global scale but not that effect. The residual bias is a line in `LIMITATIONS.md`, not
something to be fixed to zero.

> **DECISION 3 — normalization scheme and resolution threshold.** **Settled 2026-11-28.**

**Normalization chosen: the ratio of mean interface B-factor to mean chain B-factor.**

Both candidates degrade at poor resolution, and they degrade in opposite directions. As
resolution worsens, B-factors become more uniform, so the within-protein standard
deviation shrinks: a Z-score is divided by a smaller number and inflates, while the ratio
compresses toward 1. A Z-score can therefore manufacture apparent mobility on a poor
structure, whereas the ratio can only hide real mobility.

The ratio is chosen because its bias works against the hypothesis rather than for it. A
project whose value rests on not overclaiming should prefer the measure that fails
conservatively. The ratio also has a natural null value of 1.0, meaning the interface is
exactly as mobile as the rest of the chain, which can be explained in one sentence.

**Thresholds chosen: two, both fixed here.**

| Applies to | Threshold | Complexes available |
|---|---|---|
| Hold-out assembly, used by Parts A and B | **3.0 A** | 485 total, 180 not from SAbDab |
| Part C subset, where B-factors are used | **2.5 A** | 305 total, 122 not from SAbDab |

These are counts before the structural filters. "Not from SAbDab" overstates the
non-antibody count, since some SKEMPI complexes are antibody-antigen or TCR-pMHC; the
counts by actual complex type are the ones `DECISION 11` produces.

**Reason for two rather than one.** The threshold serves two purposes with different
stringency requirements. Contact counting at a 5.5 A cut-off needs usable atomic
positions. B-factors need considerably more than that to carry information about mobility.
A single compromise value is worse for both: it discards complexes Parts A and B could
have used, while still admitting structures whose B-factors mean little.

**Reason the hold-out threshold is 3.0 A and not stricter.** The training set is itself not
clean: its 81 structures have a median resolution of 2.40 A and run to 3.30 A, and only 62%
are at or below 2.5 A. Filtering the hold-out at 2.5 A would make the test set *cleaner*
than the set the model was fit on, which reintroduces a train-test mismatch in the opposite
direction from the usual one. 3.0 A keeps the hold-out inside the training set's own range.

Sample size is not what drove either number. Even at 2.0 A, 57 complexes not from SAbDab
would remain before the structural filters, above any floor used here, though some of
those are antibody or TCR complexes. Both thresholds were chosen on data quality.

**What comparing the two thresholds may and may not be used for.** Part C's primary result
is computed at 2.5 A. The same analysis at 3.0 A is a **pre-specified sensitivity check**:
it is reported whatever it shows, alongside the primary, and it never replaces it. If the
two disagree, that disagreement is the finding and the README states it — the conclusion
depends on structure quality, by this much. Choosing between the thresholds after seeing
which produces a better number is excluded, and this paragraph exists so that doing so
later would be visible in the history.

**Settled by `DECISION 6` on 2026-12-02**, and recorded here because this section raised
it: Part C is fitted on all three complex types pooled, with complex type as a feature,
and the 35 primary complexes are reported as a pre-specified secondary result. The reason
and the counts are in `DECISION 6`.

### 5.5 Features

At most 8–10 features, named here in advance, chosen by hypothesis rather than by search.
Candidate pool from which they are drawn: number of contacts; BSA; contact fractions by
polarity (6 classes); NIS apolar and NIS charged; normalized interface B-factor; loop
fraction at the interface; resolution; complex type; measured-affinity range; spatial
contact features (cluster count, contact density).

> **DECISION 7 — the final feature list.** **Settled 2026-12-02.**
>
> **Eight features, the primary set.** Each is named here, and each is here because a
> hypothesis puts it here, not because a search found it.
>
> 1. **Complex type** — antibody-antigen, TCR-pMHC or primary, as `DECISION 11a` assigns
>    it. Required by `DECISION 6`: it holds the difference between the groups, so that the
>    other seven answer what is left inside them. *Encoded as three 0/1 columns and
>    permuted as one feature: `DECISION 6b`, point 1 (2026-12-07).*
> 2. **Normalized interface B-factor** — the ratio of mean interface B to mean chain B,
>    as `DECISION 3` fixes it. This feature is the entropy hypothesis.
> 3. **Resolution**, in angstroms. Section 5.4 explains why it cannot be left out: feature
>    2 is confounded with crystal quality, and without resolution beside it a test of the
>    hypothesis is partly a test of refinement.
> 4. **Number of interface contacts** (`ics_total`) — the sum of the six contact classes.
>    Model 6 does not use the total itself; it uses four of the six classes.
> 5. **Fraction of apolar-apolar contacts** — `ics_apolar_apolar / ics_total`, the
>    largest of the six classes and one of the two Model 6 leaves out.
> 6. **Fraction of charged-charged contacts** — `ics_charged_charged / ics_total`.
>    Model 6 already counts these contacts, so the feature asks something else: whether an
>    interface whose contacts are largely electrostatic is predicted worse, which a linear
>    term in the count does not express. *Corrected 2026-12-03:* this line first said
>    counting contacts does not distinguish electrostatics, which is wrong for a model with
>    a charged-charged term.
> 7. **NIS apolar** — apolar percentage of the non-interacting surface.
> 8. **NIS charged** — charged percentage of the non-interacting surface.
>
> **Sensitivity set, ten features:** the eight above plus **contact cluster count** and
> **contact density** (contacts per 100 A^2 of buried surface). It is reported whatever it
> shows, beside the primary set and never in place of it — the same arrangement
> `DECISION 3` uses for its two resolution thresholds. The author asked for both sets to be
> run and compared, and this is how that is done without giving the project two chances at
> a positive result. Choosing between them after seeing which produced the better number is
> excluded, and this sentence exists so that doing it later would be visible in the history.
>
> **Excluded, with reasons.**
>
> - **BSA.** It correlates strongly with the number of contacts, and section 5.6 warns that
>   permutation importance divides the contribution between correlated features
>   arbitrarily. One of the two is kept, and it is the one PRODIGY uses. BSA is reported as
>   a correlate of feature 4, not as a feature. Contact density, in the sensitivity set,
>   brings BSA back as a denominator, which is one reason that set is not the primary one.
> - **The other four contact fractions.** The six fractions sum to one, so any one of them
>   can be recovered from the other five. Four of the ten slots would buy redundancy at the
>   cost of features that test something.
> - **Loop fraction at the interface.** Reserved for the robustness check of section 5.3,
>   where it is substituted *for* the B-factor. Inside one model the two would compete for
>   the same importance and the check would lose its meaning.
> - **Measured affinity (dG_exp).** The target is |dG_pred - dG_exp|, so dG_exp enters it
>   directly; and any regression pulls its predictions toward the middle of the range,
>   which makes a larger error at an extreme affinity partly mechanical rather than
>   informative. It would most likely come out as the most important feature for that
>   reason and drown the rest. `CLAUDE.md` also asks Part C about interface properties, and
>   an affinity is not one. The question it would answer — does PRODIGY fail on the
>   tightest binders — is asked instead as a stratum under `DECISION 9`.
>
> **What still has to be computed.** Feature 1 comes from
> `results/holdout_analysis_set.csv`; features 3 to 8 are in `results/holdout.csv` or are a
> ratio of two of its columns. Feature 2, the loop fraction of section 5.3 and the two
> sensitivity features need scripts that do not exist yet.
>
> **Addition, 15 December 2026: the two sensitivity features, defined.** This decision named
> the two extra features of the ten-feature set but did not say how to compute either, and
> the set was therefore never run. It is defined here, **after every Part C result was
> known and before either feature has been computed for any complex**, so that no value of
> either has been seen. The author chose these definitions from the options put to her on
> 2026-12-15; the cutoff below is a convention, not something measured, and it is not tuned.
>
> - **Buried surface area (BSA)**, needed only as the denominator of contact density. For a
>   complex, BSA = SASA(partner A) + SASA(partner B) - SASA(complex), in A^2, computed with
>   freesasa, which is the engine PRODIGY itself uses, with a probe radius of 1.4 A. The
>   partners are the two sides the build already uses for scoring, on the renumbered
>   structures of `DECISION 20`.
> - **Contact density** = `ics_total` / (BSA / 100), contacts per 100 A^2 of buried surface,
>   as this decision already states.
> - **Contact cluster count**, the number of spatial patches the interface falls into. An
>   interface residue is one with at least one heavy-atom pair, across the two partners,
>   within the 5.5 A of PRODIGY's own contact definition. Take the C-alpha atoms of the
>   interface residues of **both** partners together. Join two residues when their C-alpha
>   atoms are within **8 A** of each other (single linkage). The feature is the number of
>   connected groups so formed. The 8 A is a conventional patch size, chosen here for being
>   easy to state and easy to check; no other cutoff will be run, because a second one would
>   be a free parameter.
>
> **How the set is used.** The ten-feature run is the primary run with these two columns
> added: the same model, settings, folds, seeds, bootstrap and endpoint, and permutation
> importance as `DECISION 6b` fixes it. It is reported beside the primary set and never in
> its place, and the sentence above excluding a choice between the two sets stands. A
> complex for which either feature cannot be computed is reported and counted, not dropped
> silently.

### 5.6 Importance

Permutation importance, never gradient boosting's built-in importance, which misreports
on correlated features — and contacts correlate strongly with BSA. Importances are
averaged over folds and reported **with the spread between folds shown**, not as a single
number. *How it is computed, and when it is above zero, is fixed in `DECISION 6b`, points 1
and 2 (2026-12-07).*

### 5.7 Power

Power for the primary endpoint is recomputed on the final n and reported. The earlier
estimate assumed n = 90, which no longer exists: the 2.5 A X-ray subset of `DECISION 3`
holds 219 complexes in 178 clusters, of which 35 in 30 clusters are primary.

Recomputed (Fisher z with the Spearman efficiency correction: variance 1.06 / (n - 3),
one-sided, alpha 0.05; the cluster count is the conservative n, since `DECISION 14`
resamples whole clusters):

| n | rho = 0.20 | 0.25 | 0.30 | 0.40 | rho needed for 80% power |
|---|---|---|---|---|---|
| 219 (pooled, complexes) | 0.89 | 0.98 | 1.00 | 1.00 | 0.17 |
| 178 (pooled, clusters) | 0.83 | 0.95 | 0.99 | 1.00 | 0.19 |
| 35 (primary, complexes) | 0.30 | 0.40 | 0.52 | 0.75 | 0.42 |
| 30 (primary, clusters) | 0.27 | 0.36 | 0.47 | 0.69 | 0.46 |

*Corrected 2026-12-05.* Fieller, Hartley and Pearson's 1.06 is a factor on the variance of
Fisher's z for a Spearman correlation, so the standard error is sqrt(1.06 / (n - 3)).
`scripts/part_c_power.py` had multiplied the standard error by 1.06, which made every
figure in this table, in section 7's table and in the text quoting them about 3% too
conservative. The table above is the corrected one; the old one read 0.88, 0.81, 0.29 and
0.26 at rho = 0.20 and 0.18, 0.20, 0.43 and 0.47 for 80% power. No decision rested on the
difference.

On the pooled subset a moderate effect is detectable and a weak one is borderline. On the
primary group alone nothing below rho = 0.42 is detectable, which is why `DECISION 6`
fits on the pooled subset and reports the primary group as a secondary result with this
table beside it. `scripts/part_c_power.py` reproduces the numbers.

---

### 5.8 Measured entropy instead of a structural proxy

Sections 5.3, 5.4 and 6.2 test the entropy hypothesis through structural proxies: the
normalized interface B-factor ratio and the loop fraction. `DECISION 6` records why that
makes section 6.2 a secondary result and not the headline — a zero there cannot tell a
wrong hypothesis from a poor proxy. This section tests the same hypothesis with a
**measured** quantity, on the complexes of the analysis set whose affinity was determined
by isothermal titration calorimetry, which reports an enthalpy beside a dissociation
constant.

> **DECISION 17 — the measured-entropy check: its quantity, set, endpoint, temperature
> rule and stopping threshold.** **Settled 2026-12-08, before any enthalpy value was
> read.**
>
> **Why it is here at all.** `CLAUDE.md` restricts the project to dG and says SKEMPI is
> used only for measurement method and temperature metadata. The author authorized this
> check on 2026-12-08 and chose its terms. It does not touch ddG, and the target stays
> what it has been throughout Part C: PRODIGY's absolute error on dG. The enthalpy enters
> as a **predictor**, not as a target, and every enthalpy is read from the paper the
> affinity record cites, not from a database's thermodynamic columns. Whether
> `CLAUDE.md`'s scope line is reworded is a separate decision, and the author has not been
> asked to make it.
>
> **1. The quantity: -T*dS* = dG_exp - dH.** The enthalpy is read from the paper; the
> entropic term is the difference. The author chose this over taking dH and dS only as a
> paper prints them, which would have kept fewer complexes. The cost of the choice is
> point 3's problem, and point 3 states the control for it.
>
> **2. The set: every ITC complex of the analysis set, with no structural filter.** 50
> complexes in 43 clusters — 29 antibody-antigen in 24 clusters, 20 primary in 18, and 1
> TCR-pMHC. No filter on structure method or resolution is applied, because this check uses
> no structural feature at all: only measured quantities and PRODIGY's already-computed
> prediction. The single TCR-pMHC complex is **dropped and logged**: point 3's endpoint
> ranks within complex type, and a type of one has no rank. That leaves **49 complexes in
> 42 clusters**, and both remaining types stay above the 15-cluster floor of `DECISION 9`.
>
> **3. The endpoint, and the control that point 1 makes necessary.** -T*dS* is built from
> dG_exp, and PRODIGY's absolute error |dG_pred - dG_exp| is built from the same dG_exp,
> so a plain correlation between the two would be partly mechanical. This is the same
> objection for which `DECISION 7` excluded the measured affinity from the error model's
> features.
>
> All three quantities (-T*dS*, the absolute error, and dG_exp) are converted to
> ranks **within complex type**, divided by the size of that type, as `DECISION 6a`'s
> endpoint does. The endpoint is the **partial correlation of -T*dS* with the absolute
> error, holding dG_exp fixed**, on those ranks. Reported beside it, and never read as the
> verdict: the same correlation without the control, and the correlation of dG_exp with the
> absolute error.
>
> **Prediction, one-sided:** a larger entropic penalty carries a larger absolute error, so
> the partial correlation is positive. It counts as positive if the 5th percentile of a
> cluster bootstrap (`DECISION 14`, 10 000 resamples, seed 0) is above zero, the reading
> `DECISION 6a` and `DECISION 6b` already use.
>
> **Power.** At 49 complexes and 42 clusters, 80% power is reached at rho 0.37 and 0.40
> respectively (`scripts/part_c_power.py`, one-sided, alpha 0.05). Nothing weaker is
> detectable, and the report says so whatever the result.
>
> **4. The temperature rule.** dG and dH may only be subtracted at the same temperature. 29
> of the 50 complexes carry a reported affinity temperature, spread from 277 to 338 K; for
> the other 21 the recorded dG_exp was computed at an assumed 298.15 K. For every complex
> the temperature at which the paper measured dH is recorded and compared with the
> temperature behind that complex's dG_exp. A difference of **more than 2 K excludes the
> complex**, and the exclusion is logged with both temperatures. The author chose this over
> keeping only the 29 with a reported temperature, which would very likely have fallen
> below point 5's threshold, and over recomputing dG at the paper's temperature, which
> would have put two different dG values in the project.
>
> **5. Missing values, and when the check is abandoned.** A complex whose paper does not
> report dH, or reports it in a form that cannot be converted, is excluded and logged with
> the reason, as every other filter in this document is. **If fewer than 25 complexes
> survive points 4 and 5, the check is declared underpowered and no correlation is reported
> from it** — not a null result, no interval, nothing to cite. The threshold is fixed
> here, before extraction, so that it cannot be moved once the count is known.
>
> **Status: exploratory.** `DECISION 10` makes everything it does not name exploratory,
> anything added after its date included. This check is reported with the word, it is not a
> finding, and it does not enter the README's summary without the word.
>
> **What is already published against this design, recorded before the result exists.**
> Chodera and Mobley (2013, *Annu Rev Biophys* 42:121–42,
> doi 10.1146/annurev-biophys-083012-130318) find the evidence for severe
> entropy-enthalpy compensation weak, because the errors in measured enthalpic and entropic
> contributions to binding are large **and correlated**, and they recommend working with
> the binding free energy directly rather than with its decomposition. That is an objection
> to the quantity of point 1 itself, and point 3's control does not answer it. Marillet,
> Boudinot and Cazals (2016, *Proteins* 84:9–20, doi 10.1002/prot.24946) report that
> interface flexibility and the hardness of affinity prediction do not correlate, which
> points the same way as Part C's own result on both structural proxies. The author chose
> to run the check with both of these on the record.

> **DECISION 17a — three extraction cases `DECISION 17` left open.** **Settled 2026-12-08,
> after the enthalpies printed in the text and tables of the 49 papers had been read and
> before any value printed only in a figure or a supplement was read, and before -T*dS* or
> any correlation was computed.**
>
> **What was known when this was decided.** Reading the papers sorted the 49 complexes as
> follows: 28 (in 26 clusters) with a dH in the text or a table and nothing wrong with it;
> 4 with a dH the paper itself makes doubtful (rule 3); 7 whose dH appears only inside a
> figure (rule 1); 2 whose dH the authors place in the Supporting Information (rule 2); 5
> whose cited paper reports no dH; and 3 whose cited paper measured the affinity by surface
> plasmon resonance, not ITC, although the affinity database records ITC. The 28 already
> clear the floor of 25 in `DECISION 17` point 5, so none of these rules was needed to
> rescue the check. Every complex that survived so far meets the 2 K temperature rule.
> The values of the 4 doubtful enthalpies were seen; the 9 values of rules 1 and 2 were not.
>
> **1. Figures.** A dH printed **as a number** inside a figure — the inset of an ITC panel,
> or a table set as an image — counts as reported, and is taken at the precision and in the
> unit printed. A value that would have to be read off a plotted curve or an axis does not
> count; that complex is excluded and logged as "dH only graphical". Applies to 2VYR, 4JGH,
> 3MA9, 3MAC, 4X7D, 4X7E and 4X7F.
>
> **2. Supplements.** The paper's Supporting Information counts as part of the paper. Where
> it gives more than one row for the complex (another pH, construct or buffer), the row
> taken is the one whose conditions and dissociation constant match the record behind that
> complex's dG_exp. If no row matches, or more than one matches with different dH, the
> complex is excluded and logged as "no unambiguous row"; if the supplement cannot be
> obtained, as "supplement unavailable". Applies to 3R9A and 3QSK.
>
> **3. Doubtful values.** A dH is **flagged** if (a) the paper gives it only as an
> approximation; (b) the paper's own Kd, dG, dH and T*dS* disagree, so that dG computed
> from its Kd and dG computed as dH - T*dS* differ by more than 0.5 kcal/mol; or (c) the
> paper states that the value depends on an assumed fraction of active protein. Flagged
> complexes are **excluded from the endpoint** and logged with the reason. The four found
> in text and tables are:
>
> - 3NVQ — the text gives only an approximate value, about -2 kcal/mol (a);
> - 4DGI — its dH and T*dS* cannot be reconciled with its Kd of 0.45 uM (b);
> - 4KHT — the fit holds only if 42% of the trimer is assumed active (c);
> - 3WIH — its table gives Kd 19 nM beside a Ka and a dG that correspond to about 1.9 nM
>   (b). Our dG_exp for 3WIH comes from the 19 nM, so if that is a misprint the error
>   reaches -T*dS* directly.
>
> The same three tests are applied to every value read under rules 1 and 2.
>
> **One pre-specified sensitivity run** repeats the endpoint of `DECISION 17` point 3 with
> every flagged complex that meets the temperature rule added back, taken as printed. It is
> reported beside the endpoint, and the verdict is read from the endpoint alone. In it 3WIH
> keeps the dG_exp the project already uses: whether that value is corrected is a question
> about Part A's data, not about this check, and it has not been decided.
>
> **For the record.** The 3 complexes whose cited paper used surface plasmon resonance
> (6DDM, 6DDR, 6DDV) report no dH and are excluded under `DECISION 17` point 5, logged with
> the method the paper actually used. The 5 complexes whose paper reports no dH (1YCS,
> 1FY8, 3TGK, 1OHZ, 2CCL) are excluded under the same point.

---

## 6. Pre-registered directional predictions

Two tests have a known in-sample value to be compared against. Both are stated here with
their direction before the hold-out is touched.

### 6.1 Non-cognate complexes

In-sample, all 8 non-cognate complexes in the training set were predicted stronger than
measured, with a mean signed error +1.97 kcal/mol above the rest (CI [+0.93, +3.17]).
This was discovered, not predicted, and does not survive correction for having inspected
nine functional classes.

**Prediction:** on the hold-out, non-cognate complexes are predicted stronger than
measured more often than chance, in the same direction.

*Withdrawn 2026-12-05 by `DECISION 8a`:* the NC class is the weaker member of a pair of
closely related complexes, chosen by measured affinity, so the in-sample finding follows
largely from how the class is defined, and no labelling rule can carry it to the hold-out
without selecting on the outcome. This prediction is not tested.

> **DECISION 8 — how this is tested.** **Settled 2026-12-02.**
>
> Needs: the test (sign test, or difference in mean signed error), one-sided or
> two-sided, and the minimum number of non-cognate complexes in the hold-out below which
> the test is not run at all.
>
> Also needs, added 2026-11-28: how hold-out complexes are labelled non-cognate at all,
> since PPB-Affinity carries no functional class. One case is already known to depend on
> it: 1SBB, a TCR beta chain with a superantigen, whose training-set analogue 2AQ3 is
> labelled NC (see `DECISION 11a`). So do the engineered binders in the primary group:
> the affibody in 3MZW, the designed ankyrin repeat protein H10-2-G in 4HRN, and R11.1.6,
> a 61-residue engineered binder on a scaffold from *Saccharolobus solfataricus* (per its
> RCSB entry), with K-Ras in 5UFE and K-Ras G12D in 5UFQ. The training set's NC class
> includes engineered and mutant partners, such as 2AQ3, so the question is a real one.
>
> *Updated 2026-12-02.* `DECISION 1c` has since removed 4HRN, 5UFE and 5UFQ from the
> hold-out: their cited papers do not measure the complex that was crystallized, or use a
> method the hold-out does not admit. Of the five candidates named above, **1SBB and 3MZW
> remain**. The labelling rule below may find others, but the engineered binders it was
> written for are mostly gone.
>
> **Chosen: a one-sided sign test.** The statistic is how many non-cognate complexes are
> predicted stronger than measured, against a null of half. Signed error is
> predicted minus measured on the magnitude of dG, so a positive signed error means the
> model predicts a stronger complex than was measured
> (`scripts/resample_training_fit.py` uses the same convention, and the in-sample figure
> of +1.97 is on that scale). One-sided, in the direction section 6.1 states in advance:
> more than half predicted stronger. The difference in mean signed error between the
> non-cognate complexes and the rest, with its bootstrap interval, is reported beside it as
> a descriptive figure, because it is directly comparable with the in-sample +1.97
> (CI [+0.93, +3.17]); it is not the test.
>
> The sign test is chosen over that difference because it is what section 6.1 literally
> predicts — more often than chance, in the same direction — and because it keeps its
> meaning at the sample size this test will actually have, where an interval on a mean
> difference would be too wide to constrain anything.
>
> **Labelled non-cognate by a written rule**, fixed here before the labels are assigned. A
> hold-out complex is non-cognate if either holds:
>
> 1. at least one partner is an engineered or designed protein — an antibody mimetic or
>    a binder built on a scaffold (affibody, DARPin, monobody, designed repeat protein),
>    or a protein described by its own RCSB entry as designed, engineered or selected for
>    this target;
> 2. the two partners come from different species and no natural complex between them is
>    recorded.
>
> The rule is applied from the structure's RCSB entry and the source databases, never from
> judgement exercised while the hold-out is in front of us, and the label for every
> complex it marks is written to a table with the sentence it rests on, as
> `data/primary_paper_check.csv` does for `DECISION 1c`. An antibody raised against its
> antigen is cognate under this rule: raising an antibody is not designing a scaffold, and
> treating all 277 as non-cognate would make the class meaningless. 1SBB is non-cognate
> under clause 2, which matches its training-set analogue 2AQ3.
>
> **Minimum n: 5.** Below five the test is not run, and the README says so rather than
> reporting a result. Five is not a round number chosen for comfort: at n = 4 a one-sided
> sign test cannot reach p < 0.05 even when every complex falls the predicted way
> (0.5^4 = 0.0625), and at n = 5 it can (0.5^5 = 0.031). A minimum below the point where
> the test can produce a significant result would be a test in name only.
>
> **Expected outcome, recorded in advance:** with 1SBB and 3MZW known to qualify and the
> other three candidates removed, this test will most likely not be run. That is a
> stopping rule firing, listed in section 9, and not a result. It is written here so that
> the test's absence from the README can be checked against a decision made before anyone
> looked.

> **DECISION 8a — test 4 is withdrawn.** **Settled 2026-12-05. No hold-out complex had
> been labelled, and the test had not run.**
>
> **What the NC class is.** Until now this document treated NC as a functional class whose
> definition was unknown; `LIMITATIONS.md` said it could not be read off a structure's
> title. It is defined in the source. Kastritis et al. 2011 (Protein Science 20:482–491),
> Table II, "Cognate vs. Noncognate Complexes", lists nine pairs of closely related
> complexes and labels the more affine member of each pair cognate. The NC class is the
> less affine member. All eight NC complexes of the training set are noncognate members of
> those pairs, and for six of them the cognate partner is in the training set too:
>
> | Cognate | measured / predicted \|dG\| | Noncognate | measured / predicted \|dG\| |
> |---|---|---|---|
> | 1EMV | 18.6 / 11.0 | 2WPT | 10.7 / 11.9 |
> | 2PTC | not in the 81 | 1CBW | 10.7 / 11.3 |
> | 2PTC | not in the 81 | 2TGP | 7.5 / 12.3 |
> | 2PCC | 7.9 / 8.1 | 2PCB | 6.8 / 7.4 |
> | 2VIR | 12.3 / 10.9 | 2VIS | 7.4 / 11.0 |
> | 1P2C | 13.6 / 11.4 | 1MLC | 9.6 / 10.3 |
> | 1EFN | 10.1 / 8.0 | 1AVZ | 6.5 / 8.4 |
> | 3BZD | 9.6 / 9.4 | 2AQ3 | 6.7 / 7.4 |
>
> (`scripts/resample_training_fit.py` prints this table. The pairs were read from the
> paper's Table II on PubMed Central, PMC3064828, and checked on 2026-12-05 against the
> typeset article, page 485, where Table II lists the same nine pairs.)
>
> **What follows.** The class is selected on measured affinity, and the members of a pair
> form complexes of similar geometry, so a contact model gives them similar predictions.
> The weaker member is then expected to be overpredicted and the stronger one
> underpredicted, whatever else is true of PRODIGY, and the table shows exactly that. The
> in-sample finding of section 6.1 — all eight predicted stronger than measured, +1.97
> kcal/mol above the rest — is therefore largely a consequence of how the class is
> chosen. It stays in section 1.5 as a measured fact, with this reading attached.
>
> **Why the test cannot be repaired.** `DECISION 8`'s labelling rule (an engineered
> partner, or partners from different species with no natural complex) describes a
> different class: it would not label 1CBW, 2WPT, 1MLC or 2VIS, which are half of the
> class the hypothesis came from, so a test under that rule would test a hypothesis with no
> support in the training set. Reproducing the source's definition on the hold-out would
> mean finding pairs of related complexes and labelling the weaker member, which is
> selection on the outcome and guarantees the result; the quantity it compares, the
> difference in affinity within a pair, is also a ddG, which `CLAUDE.md` excludes. A
> labelling rule that does not look at affinity and still reproduces the class does not
> exist.
>
> **Decision.** Test 4 is withdrawn. `DECISION 10` now has three primary tests. Section 6.1's
> prediction is not tested, and the README says why rather than reporting the test as
> "not run for lack of complexes". The one-sided sign test, the minimum of five and the
> labelling rule of `DECISION 8` are kept in the text above as the record of what had been
> decided, and none of them is applied.
>
> **A correction this exposes.** `DECISION 11a` gave 2AQ3's NC label as the reason 1SBB
> might be non-cognate, describing 2AQ3's TCR as an engineered variant, and `DECISION 8`
> then placed 1SBB in the class under its clause 2. Neither holds: 2AQ3 is NC because its
> pair partner 3BZD, with an affinity-matured SEC3, binds more tightly. 1SBB has no such
> partner. The question is moot now that the test is withdrawn, and it is recorded only so
> that the earlier reasoning is not read as correct.

### 6.2 Interface mobility

In-sample, Spearman(i_rmsd, absolute error) = 0.034, CI [-0.187, +0.253], on the
79-complex subset that carries i_rmsd.

**Prediction:** on the hold-out, a more mobile interface carries a larger absolute error.
Stated, as `DECISION 6` requires, in the terms Part C actually measures: the permutation
importance of the normalized interface B-factor is above zero, and the partial direction
of that feature in the fitted model is positive — larger B-factor ratio, larger error.
One-sided. The robustness check of section 5.3 repeats it with loop fraction in place of
B-factor.

This is a named secondary result, not the primary endpoint. `DECISION 6` explains why: the
direct proxy gave zero in-sample, so a zero here would not distinguish a wrong hypothesis
from a poor proxy, and the project will not put its headline on that.

*Defined 2026-12-07 by `DECISION 6b`, points 2 and 3:* importance is the rise in squared
error when the feature is shuffled within type, above zero if the 5th percentile of its
cluster bootstrap is above zero; the direction is the partial dependence from the 25th to
the 75th percentile, positive if its mean over the 25 folds is. The prediction is
supported only if both hold.
*Added 2026-12-08 by `DECISION 17`:* section 5.8 tests this same prediction once more, with
a measured entropic term in place of a structural proxy, on the ITC subset of the analysis
set. It is exploratory, and it does not change this section's verdict, which rests on the
B-factor ratio as written above.

---

## 7. Stratification

Stratification is diagnostic, not the foundation of the project. At n = 15–25 per group a
correlation has a 95% confidence interval roughly +/-0.4 to +/-0.5 wide, and strata at R = 0.25 and
R = 0.55 are statistically indistinguishable.

**Settled by project rules:** no stratum with fewer than 15 complexes is analysed.
`DECISION 9` reads that floor in **clusters**, not complexes, which is stricter: a stratum
of 20 complexes in 8 clusters holds 8 independent observations, not 20. The floor in
`CLAUDE.md` is written in complexes, and counting clusters never admits a stratum that
reading would exclude — it only excludes more.

**What a stratum can resolve** (Fisher z, Spearman efficiency factor 1.06 on the variance,
two strata compared, two-sided, alpha 0.05, 80% power; the table is printed by
`scripts/part_c_power.py`; corrected 2026-12-05, see section 5.7, from 0.82, 0.72, 0.55,
0.36 and 0.30):

| n per stratum | detectable difference in R |
|---|---|
| 16 | 0.81 |
| 24 | 0.71 |
| 50 | 0.53 |
| 126 (a tertile of 379) | 0.35 |
| 190 (half of 379) | 0.29 |

Candidate strata: interface size (contact count, BSA); complex type; contact composition
by polarity; measured-affinity range; measurement method and temperature; structure
resolution.

If no stratum shows a difference, the README states the detectable difference given the
sample size, not "no pattern was found".

*Amended 2026-12-05 by `DECISION 9a`:* strata are compared in MAE, not R, and the
detectable difference in MAE is given there. The table above is kept because it shows why
R was the wrong quantity to stratify.

> **DECISION 9 — stratum list and split thresholds.** **Settled 2026-12-02.**
>
> An earlier review suggested 3–4 groups of roughly equal size rather than nine narrow
> bins, on the grounds that R values are then comparable across groups; it also computed
> that at n = 90 only dR >= 0.33 is distinguishable. The first suggestion is followed. The
> second figure **does not reproduce** and is not used: with 90 complexes in each of two
> strata the detectable difference is 0.41, and with 90 split into two strata of 45 it is
> 0.56 (corrected 2026-12-05 for the Fieller factor, see section 5.7; they read 0.42 and 0.57). The table in section 7 holds the figures this
> project uses.
>
> **Computed on the whole analysis set, 379 complexes in 297 clusters** (300 before the
> grouping correction of 2026-12-05, section 3.1). Not on the
> primary group alone: inside 48 complexes any split leaves at most 24 a side, where only
> a difference of 0.71 in R could be seen (0.72 before the correction in section 5.7), and differences that large do not occur. The
> primary group is not lost by this — it is itself a level of the first stratum, with its
> own interval.
>
> **Three strata chosen.** Each is split **by rank**, into tertiles of equal size, and not
> by a threshold on the value:
>
> 1. **Complex type** — antibody-antigen (277 complexes, 235 clusters), TCR-pMHC (54, 20),
>    primary (48, 42). Three levels given by `DECISION 11a`, not by rank. This is the
>    stratum that answers Part A's own question, and all three levels clear the floor.
> 2. **Interface size** — tertiles of the total number of interface contacts. PRODIGY's
>    leading quantity: whether it has a working range of interface sizes.
> 3. **Measured affinity** — tertiles of dG_exp. This is where the question excluded from
>    `DECISION 7`'s feature list is asked: whether PRODIGY fails on the tightest binders.
>
> **Why by rank.** A threshold on a value has to be chosen, and the only way to choose one
> sensibly is to look at the distribution first — which for dG_exp means looking at half
> of the error before any result exists. Tertiles by rank need no such look: the rule is
> fully specified here, the group sizes are known in advance (126, 126, 127 complexes), and
> nothing about the distribution has been seen. The distribution of dG_exp in the hold-out
> has not been examined and will not be before Part A runs.
>
> **A caution that must be repeated wherever stratum 3 is reported.** The target of Part C
> is |dG_pred - dG_exp|, and dG_exp enters it directly; any fitted model pulls its
> predictions toward the middle of its range. A larger error in the outer affinity tertiles
> is therefore expected for a partly mechanical reason, and the stratum cannot separate
> that from a genuine failure on tight binders. It is reported with this sentence attached,
> and `DECISION 7` gives the same reason for keeping dG_exp out of the features.
>
> **Strata not chosen, and why:** measurement method (SPR 327 complexes against ITC 50, SP
> dropped at 2) and whether the temperature was reported (132 against 240) were both
> available and both clear the floor. They are left out to keep the number of tests down;
> either can be run later and labelled exploratory under `DECISION 10`, never promoted to
> primary. Contact composition by polarity and resolution are already features of
> `DECISION 7`, where they are tested with more power than a three-way split gives.
>
> **Reported whatever they show.** If no stratum differs, the README states the detectable
> difference at the sizes above, as section 7 requires, and not "no pattern was found".

> **DECISION 9a — what the strata compare, the affinity stratum, and how tertiles are
> drawn.** **Settled 2026-12-05. No tertile had been assigned and no stratum metric
> computed.** Part A had been scored, and its README reports R and MAE for each complex
> type, so the result of stratum 1 is already known; that is recorded where stratum 1 is
> reported. The power figures below use only the group MAE and RMSE Part A had published.
>
> **1. Strata are compared in MAE, not R.** Section 7 and `DECISION 9` compared strata in
> R. R falls whenever a stratum narrows the spread of what it correlates, which is what
> stratifying does: tertiles of the predicted affinity narrow the spread of the predictions,
> tertiles of interface size narrow the spread of PRODIGY's leading input, and Part A has
> already shown that complex types differ in spread. A difference in R between strata would
> mix the model's quality with the width of the stratum. MAE does not have that property,
> which is why `DECISION 4` and `DECISION 15` lean on it too. The comparison is in MAE, with
> the mean signed error beside it; R is printed for every level and compared with nothing.
>
> **2. The affinity stratum uses the predicted dG, not the measured one.** Tertiles of
> dG_exp give an answer known in advance. Any model with R below 1 pulls its predictions
> toward the middle, so the tightest measured binders are underestimated and the weakest
> overestimated, whatever PRODIGY does; `DECISION 9`'s caution said so, but a stratum whose
> result is fixed by arithmetic measures nothing. Stratum 3 is therefore **tertiles of
> dG_pred**, and asks a question that can come out either way: when PRODIGY predicts tight
> binding, is it right? The prediction does not contain the measured value, so this split
> carries no mechanical bias. The caution in `DECISION 9` no longer applies to any stratum
> and is kept only as the reason for this change.
>
> **3. Tertiles are drawn within each complex type, then pooled.** Over all 379 complexes,
> 73% of them antibody-antigen, a tertile could be filled mostly by one type, and with
> TCR-pMHC's mean error at 4.6 kcal/mol a difference between tertiles could be a difference
> between types. So each type is split into its own tertiles and the three low tertiles form
> the low tertile of the stratum, and so on. Every tertile then holds about a third of each
> type, and the types cannot enter a comparison between tertiles. Within a type of n
> complexes, they are sorted by the stratifying value, **ties broken by PDB code in
> alphabetical order**, and the complex at position i (counting from 0) goes to tertile
> floor(3i / n). That fixes every assignment with no look at the data, and gives tertiles of
> 126 or 127 complexes. "Top" is the most interface contacts for stratum 2 and the strongest
> predicted binding, the most negative dG_pred, for stratum 3.
>
> Near-copies of one cluster can fall into different tertiles. The bootstrap resamples the
> clusters present in each tertile, so where a cluster straddles a boundary the two tertiles
> are not quite independent. This is recorded, not corrected: the strata are exploratory.
>
> **4. How levels are compared.**
>
> - **Interface size and predicted affinity:** one contrast each, fixed here: MAE of the top
>   tertile minus MAE of the bottom tertile, with a 95% cluster-bootstrap interval,
>   two-sided because no direction is predicted. One test per stratum, so no correction is
>   needed. The middle tertile is reported beside it and tested against nothing.
> - **Complex type**, which has no order: the three pairwise differences in MAE, read off
>   98.3% intervals, Bonferroni over three, as `DECISION 5a` does for test 2.
>
> This replaces Holm within strata in `DECISION 10`, for the reason `DECISION 5a` gives: the
> comparisons are read off intervals. Every stratum stays exploratory.
>
> **What the contrast can resolve** (`scripts/part_c_power.py`; two-sided 0.05, 80% power,
> tertiles of 126 complexes or about 99 clusters; recomputed 2026-12-05 after the grouping
> correction of section 3.1, which moved the upper figure in the second row from 0.75):
>
> | SD of absolute error taken from | SD | detectable difference in MAE |
> |---|---|---|
> | training set, which understates it | 1.26 | 0.44 – 0.50 kcal/mol |
> | Part A's reported MAE and RMSE, mixed as in a tertile | 1.90 | 0.67 – 0.76 kcal/mol |
>
> Against the 0.25 kcal/mol that `DECISION 5` calls meaningful, the strata can see only
> differences two to three times that size. When none is seen, the README gives these
> figures and not "no pattern was found".

---

## 8. Multiplicity

> **DECISION 10 — multiplicity policy.** **Settled 2026-12-02.**
>
> The project will run more than one test on the hold-out: the Part C primary endpoint,
> its robustness check, the non-cognate prediction, the head-to-head comparison, and the
> strata. Without a policy fixed in advance, the temptation is to report whichever came
> out best.
>
> **Four primary tests, one for each question the project asks.** Nothing else is primary,
> and no fifth can be added later without a change-log entry explaining why.
>
> *Amended 2026-12-05 by `DECISION 8a`:* test 4 is withdrawn, so three primary tests remain.
> Its number is kept so that references to tests 1 to 3 stay valid.
>
> | # | Primary test | Where |
> |---|---|---|
> | 1 | PRODIGY's performance on the primary hold-out group, against the comparator of `DECISION 15` | Part A, section 3.4 |
> | 2 | Head-to-head on FS1: does any model beat PRODIGY in MAE by at least 0.25 kcal/mol | Part B, `DECISION 4`, `DECISION 5`, `DECISION 5a` |
> | 3 | Cross-validated rank correlation of predicted against actual absolute error, within complex type | Part C, `DECISION 6`, `DECISION 6a` |
> | 4 | ~~Sign test on the non-cognate complexes~~ *withdrawn by `DECISION 8a`* | section 6.1, `DECISION 8` |
>
> **Correction: Holm within a family, none across families.** A family is a set of tests of
> one hypothesis; the four primary tests are four different questions, and correcting
> across them would trade power the project does not have against a multiplicity that is
> not there. Each of the four is reported with its confidence interval, which is the
> protection that matters.
>
> Holm applies inside these families:
>
> - **Test 2**, where one hypothesis — a model beats PRODIGY — is tested three times,
>   against ridge, random forest and gradient boosting. Holm across the three.
>   *Amended by `DECISION 5a` (2026-12-03): Bonferroni intervals at 98.3% instead of Holm,
>   because the verdicts are read off intervals; test 2 is the three comparisons on FS1, and
>   the three on FS2 are a separate, exploratory family corrected the same way.*
> - **The strata of `DECISION 9`**, where three strata are examined for a difference. Holm
>   across the levels within each stratum, and the strata are not primary in any case.
>   *Amended by `DECISION 9a` (2026-12-05): one top-against-bottom contrast for each ordered
>   stratum, and 98.3% Bonferroni intervals for the three pairs of complex types.*
>
> **Everything else is exploratory and labelled so in the README.** By name: the 3.0 A
> sensitivity subset of `DECISION 3`; the ten-feature sensitivity set of `DECISION 7`; the
> loop-fraction robustness check of section 5.3; the R^2 reported beside test 3; the
> difference in mean signed error reported beside test 4; the primary-group subset of
> Part C; the PRODIGY-CRYSTAL sensitivity analysis of `DECISION 12`; the strata; the
> learning curve of section 4.5 (added 2026-12-05 by `DECISION 16`); and any stratum or
> split added after this date. An exploratory result is never written up as a
> finding, and never appears in the README's summary without the word.
>
> **Reason.** Correcting across unrelated questions is not standard practice and would
> cost what little power Part C has: at a Holm-adjusted 0.0125 its endpoint would need a
> rho of about 0.24 instead of 0.19. *(Corrected 2026-12-05. The figures read 0.26 and
> 0.20: 0.26 was the two-sided value although the test is one-sided, and both carried the
> Fieller error described in section 5.7. Both are on the 178 clusters.)* Correcting within a family is standard and costs
> almost nothing, because the three model comparisons of test 2 are not expected to be
> near the threshold together. The part of this decision that does the real work is not
> the correction at all — it is fixing the number of primary tests at four, before any of
> them has been run.

---

## 9. Stopping rules

- PRODIGY does not reproduce on the training set → stop, debug the pipeline, run nothing
  else. This is a bug, not a result.
- A stratum falls below 15 complexes → it is not analysed.
- The hold-out contains fewer non-cognate complexes than `DECISION 8`'s minimum → that
  test is not run, and the README says so. *Moot since `DECISION 8a` withdrew the test.*
- Any result without a confidence interval is not reported as a result.
- No tuning to improve a number after seeing it.

---

## 10. Change log

Every post-push change to a decision above gets one line here, plus its own commit.

| Date | What changed | Why |
|---|---|---|
| 2026-11-26 | Document drafted | — |
| 2026-11-27 | Closed the open data gap under DECISION 1 | The 144-entry exclusion list was obtained and verified. No decision changed; a gap that was recorded as open is now filled. |
| 2026-11-28 | Corrected the pool counts under DECISION 1 and section 3.5 | The survey script had been excluding only the 81 training complexes, not the full 144-entry benchmark. Excluding the benchmark removes 60 complexes rather than 41, so 19 benchmark members had been counted as available. No decision changed. The corrected counts put fluorescence at exactly 15, on the floor rather than above it, which is now recorded as a risk to the secondary comparison. |
| 2026-11-28 | **Changed filter 3.** PRODIGY-CRYSTAL no longer removes complexes; it is recorded and used for a pre-specified sensitivity analysis (`DECISION 12`) | A pilot found it calls 37 of 54 interfaces crystallographic although every one has a measured Kd, so as a filter it would have deleted two thirds of the hold-out. Its premise — that an interface may be a packing artefact — is already excluded by selecting on measured affinity. This was found before any hold-out result existed. |
| 2026-11-28 | Filter 1 reworded from "dimeric complexes" to "binary complexes, 30 residues per side" | The original wording was ambiguous about multi-chain sides. Reading it as exactly two chains would have excluded complexes of a kind present in the training set, which has sides such as C:AB. No substantive filter changed; the pilot applied the binary reading. |
| 2026-11-28 | Opened `DECISION 12a` on the unit of analysis | The pilot found 156 of 485 codes carry more than one chain pairing. The preregistration never said whether an entry is a code or a pairing, and it affects a third of the set and every bootstrap interval. |
| 2026-11-28 | Settled `DECISION 12a`: one entry per PDB code | Examining the duplicated rows showed they are the same complex recorded more than once — asymmetric-unit copies, differing database annotations, repeated measurements — with an identical KD in 141 of the 156 cases. Counting one per pairing would be pseudo-replication. |
| 2026-11-28 | Corrected a claim in `DECISION 12a` | It said no code met the 10x exclusion rule. One does: 3IDX, where SKEMPI and SAbDab disagree by 72x on the same chains. The original count covered only codes with several chain pairings, missing those whose several rows share one pairing. The rule is unchanged; the claim about it was wrong. |
| 2026-11-28 | `DECISION 11` gains a third group: TCR-pMHC | The hold-out turned out to contain 24 of them, a class with no representative at all among the training set's functional classes. Keeping them in the primary set would mix failure to generalize with never having seen the kind of complex. Same treatment as antibodies: split out, not discarded. |
| 2026-11-28 | ATLAS chain annotations replaced by ones read from the structures | ATLAS names TCR-pMHC chains by a canonical scheme rather than by the structure's own identifiers. Ten entries failed outright and six of the fifteen that passed were silently assigned the wrong chains; the scheme also omits beta-2 microglobulin from the pMHC side, which changes NIS and so changes Model 6's prediction. `scripts/resolve_tcr_chains.py` reads the roles from each file's COMPND records and resolves all 79. No complex was discarded over this. |
| 2026-11-28 | TCR-pMHC chain resolution corrected | The first resolver took the first-listed copy of each molecule. In 7 of 79 structures with several copies of the complex that mixed copies: in 3TF7 and 4H1L the chosen receptor did not touch the chosen pMHC at all, and in 4GG6, 4OZG and 4Z7U-W the peptide came from another copy. The resolver now assembles each side as a whole unit and pairs the first receptor with the pMHC it touches; every chain of all 79 is checked to be in contact. Four hold-out predictions moved, three of them by 3.5 to 4.7 kcal/mol. No decision changed; this was a bug. |
| 2026-11-28 | Experimental dG computed at the measurement temperature (section 3.2) | The build had used 25 C for every row. The benchmark the training set comes from uses each measurement's own temperature, and 25 C only where none is stated (137 of its 141 point-Kd rows reproduce under that rule, 99 under a uniform 25 C). Using a different convention on the hold-out would have put the two sets on different scales. SKEMPI's `298(assumed)` is read as not reported. Recorded before any metric was computed. |
| 2026-11-28 | Filter order written down; structural checks reordered to match it | The build had checked modified residues before the 30-residue rule, the reverse of section 3.2. The surviving set is the same either way; only which filter a complex is logged under changes. 2FX9, 3EYS and 3UIG are now logged under filter 1. |
| 2026-11-28 | DECISION 13's residual re-measured | The 0.05 / 0.10 kcal/mol figures came from a one-off proxy (deleting a standard surface residue in six complexes) that was not kept as a script. `scripts/measure_modified_residue_bias.py` now measures the bias directly on the 18 kept complexes: 0.012 to 0.016 on average, 0.039 at most. The rule is unchanged. |
| 2026-11-28 | Opened `DECISION 11a`, how complex type is assigned | Assigning type by the source of a code's first row put roughly 30 antibody and 30 TCR-pMHC complexes from SKEMPI into the primary group. Found on the assembled hold-out before any metric was computed. |
| 2026-11-28 | Settled `DECISION 11a`: complex type from SAbDab2 and STCRDab | Chosen by the author as the only option not resting on judgement exercised on this hold-out. Gives 287 antibody, 54 TCR-pMHC, 90 primary. Six complexes are flagged where other annotations disagree and are left for the author to assign. STCRDab's pairings independently confirm the TCR-pMHC chain assignments. No metric had been computed. |
| 2026-11-28 | `DECISION 11a`: supplementary rule for entries absent from SAbDab2 | 3L5Y, 3RVV and 3RVW are Fab complexes by their own structure records and by PPB-Affinity, but SAbDab2 has no entry for them. The author chose a written rule over a three-code exception; it moves exactly these three to antibody-antigen (now 290 / 54 / 87). Decided without reference to affinities or predictions. |
| 2026-11-28 | `DECISION 11a`: 1SBB settled as primary; `DECISION 8` gains a labelling question | 1SBB is a TCR beta chain with a superantigen and no MHC. The training set contains the same kind of complex (2AQ3), so the reason for a separate TCR-pMHC group does not apply. Its non-cognate status is deferred to `DECISION 8`, which now also has to say how hold-out complexes are labelled non-cognate. |
| 2026-11-28 | `DECISION 11a`: 4N8V settled as primary | KIR2DS2 with HLA-A*11:01, no TCR. The training set contains MHC class I with a non-TCR immune receptor (1AKJ, HLA-A2 with CD8), found by checking all 81 training entries against their RCSB titles. The difference in binding site is recorded as a caveat. |
| 2026-11-28 | `DECISION 11a`: 3MZW settled as primary; flagged cases closed | An affibody, flagged only by the word "immunoglobulin" in its chain name. Not an antibody. The training set contains its fold (1FC2) and non-natural pairs. Its non-cognate status, and that of the other engineered binders (4HRN, 5UFE, 5UFQ), goes to `DECISION 8`. Final split 290 / 54 / 87. |
| 2026-11-29 | Seven scFv complexes recovered; hold-out 431 to 438 | 3UX9, 5AAM, 5DFW, 5JYL, 5KVE, 6EJG and 6EJM had been dropped as "annotated chains absent". All seven are scFvs, with both antibody domains on one physical chain; the original SAbDab annotated the second domain as a chain of its own (B,b, or H,L where only L exists), which no structure file contains. SAbDab2 records the physical chain, and the build now reads the antibody side as that chain when SAbDab2 lists it as an scFv. No filter changed; this was a reading error. All seven are antibody-antigen, giving 297 / 54 / 87. No metric had been computed. |
| 2026-11-29 | Settled `DECISION 1b`: method of "Other" complexes looked up in the cited papers | 18 SKEMPI complexes carry the method "Other" and fit neither set. Benchmark stopped-flow complexes appear under "Other", so some may belong in the primary set. The author chose a lookup in the cited publications; the procedure and assignment rule were written here before any paper was read. |
| 2026-11-29 | `DECISION 1b` gains rule 6, for a Kd built from two techniques | The procedure, written before any paper was read, did not cover a Kd formed from an association rate measured one way and a dissociation rate or Ki measured another. The author chose to classify by the measurement that fixes the equilibrium constant, following the benchmark's own treatment of 1DFJ, the same system as 1Z7X, which it records as "Inhibition" and which its filter removed. 1A4Y, 1Z7X and 1JTD go to the secondary set. Decided without reference to any affinity value or prediction. |
| 2026-11-29 | `DECISION 1b` gains rule 7, for several techniques in one paper | Also uncovered by the first papers read. Where a paper reports the wild-type Kd by several techniques and says the values agree, the author chose to classify by the one on the training set's list, which keeps the rule clear of the recorded value. 2B2X joins the primary set as SPR; 2NYY, measured only by KinExA, still joins neither. |
| 2026-11-28 | Corrections to counts and wording, no decision changed | DECISION 1 said "not among the PRODIGY 81" where the counts exclude the 144-entry benchmark, and that every excluded method occurs only in SKEMPI (8 SAbDab ELISA complexes do not). DECISION 1a called 27 of 34 BLI complexes antibody; 27 are from SAbDab and a 28th is a Fab. The n = 15 correlation interval is +/- 0.51 around zero, not +/- 0.45. "Non-antibody" counts under DECISION 3 are counts not from SAbDab. Stopped-flow cannot be identified in PPB-Affinity. The DECISION 12a caveat about ATLAS peptides was checked and resolved. The i_rmsd figure now states which predictions it uses and has a script. |
| 2026-11-29 | Opened `DECISION 14`, overlap beyond the PDB code | An independent review of the code found that excluding by PDB code leaves other structures of the same complexes in the hold-out, mostly point mutants. `scripts/check_sequence_overlap.py` finds 44 of 439 hold-out complexes matching a training complex on both sides at 90% sequence identity or more, 24 of them among the 87 primary. Measured from sequence alone; no affinity or prediction was looked at. The choice is left to the author. |
| 2026-11-29 | Corrections from a second re-verification, no decision changed | Criterion 5's rationale in `DECISION 2` gave 2 x 0.227 + 1.0 x 0.187 + 1.0 x 0.138 as 0.45; it is 0.78, so the criterion is tighter than criteria 2 and 3 together rather than their sum. The 0.5 threshold is unchanged. `ICs_apolar-apolar` is the largest contact class, not the second largest. The 13 reliable and 9 other benchmark entries drop between 144 and 122, not at the interface-gap step alone. Complex type is assigned by `DECISION 11a`, not "from the structures". At the 3.0 A threshold, fluorescence in SKEMPI is already at 11, below the floor, recorded under `DECISION 1`. The reproduction check now also compares NIS_polar, divides criterion 1 by all 81 and no longer takes the absolute value of R; all seven criteria still pass with the same figures. |
| 2026-11-29 | Hold-out structures cut to the two partners before PRODIGY (section 3.2) | Found by an independent review of the code and confirmed in the `prodigy-prot` 2.5.1 source: `--selection` restricts the contacts but not %NIS, which is computed over every residue in the file. The training archive holds only the two partners, so 225 of 438 hold-out files, which also carried other copies or molecules, were scored on a different surface. After the fix no contact count and no PRODIGY-CRYSTAL class changed; %NIS changed in 204 complexes and the predicted dG in 119, by 0.04 kcal/mol on average over all 438 and 0.4 at most (2VYR, 4KRP). `DECISION 13`'s residual was re-measured on the cut-down files: 0.014 to 0.020 on average, 0.039 at most. This was a bug; no decision changed and no metric had been computed. |
| 2026-11-29 | The build reads `DECISION 1b`'s lookup table; hold-out 438 to 439 | `DECISION 1b` says the build takes its assignments from `data/other_method_lookup.csv`, but no script read that file, so 2B2X, assigned to the primary set under rule 7, was still filtered out as "Other". It now passes the method filter and every structural filter, and is antibody-antigen by SAbDab2: 298 / 54 / 87. The build also no longer resumes from an earlier table, which could keep rows computed by older code; a failed download now stops the build instead of being logged as a dropped complex; the modified-residue test counts only amino-acid atoms of the other side, which changes none of the 5 removals; and `kd_m` is now the geometric mean, matching `dg_exp`. No metric had been computed. |
| 2026-11-29 | `DECISION 14`: overlap checked against the whole benchmark | The other 63 benchmark entries (62 codes) were downloaded from RCSB, with the author's agreement, and their sides taken from the benchmark's chain labels; all 63 could be read. Against all 144 entries, 47 of 439 hold-out complexes match on both sides at 90% identity or more, 27 of them among the 87 primary (against the 81 alone: 44 and 24). The added matches are barnase-barstar (1X1W, 1X1X, matching 1BRS) and urokinase with its receptor (3BT1, matching 2I9B). Sequence only; no affinity or prediction looked at. The decision is still open. |
| 2026-11-29 | Settled `DECISION 14`: overlap removed by sequence, clusters resampled together | The author chose (b): every hold-out complex matching one of the 144 benchmark entries on both sides at 90% identity or more is removed as part of filter 2 and listed, with no metric computed on it; 47 go, leaving 278 antibody-antigen, 54 TCR-pMHC and 60 primary. 90% falls in an empty stretch of the primary distribution (74% to 93%); it was chosen after that distribution was known, from sequence alone. The 144 rather than the 81 keeps the rule consistent with the exclusion by code, at a cost of three complexes. Near-copies left inside the hold-out are grouped by the same rule and resampled as whole clusters in every bootstrap and cross-validation split. No affinity or prediction had been looked at. |
| 2026-11-29 | Section 3.1's reason for excluding all 144 corrected; exclusion unchanged | Re-reading the eLife paper for `DECISION 14` showed the reason overstated what the 144 went through: the 22 entries removed first were never used in any calculation, and the AIC selection used the 81 only. The cut-off scan and the per-method comparison behind the method filter used the 122. The paragraph now says this; the exclusion of all 144 stands. |
| 2026-11-29 | `DECISION 14` applied | `scripts/check_sequence_overlap.py` now removes the hold-out complexes that match one of the 144 benchmark entries on both sides at 90% or more, lists them in `results/benchmark_near_copies.csv` and adds the filter's line to the filter log (52 pool rows, 47 codes), then groups the remaining 392 by the same rule and writes `results/holdout_analysis_set.csv`. The counts are those the decision recorded: 278 antibody-antigen, 54 TCR-pMHC and 60 primary, in 239, 20 and 48 groups. It runs after the complex type is assigned, so it is the last filter applied. No affinity or prediction was used. |
| 2026-11-29 | `DECISION 1b` gains rules 8 and 9; 2B2X and 1Z7X reassigned; analysis set 392 to 391 | The author chose to read "wild type" in step 1 as the complex as crystallized, since PPB-Affinity's wild-type row is the complex in the structure and some structures are mutants (rule 8). Three papers the author supplied were read. 1B2S, 1B2U and 1B3S (barnase-barstar double mutants) join the primary set as stopped-flow; 1E50 was measured by EMSA and joins neither. For 1C1Y the author chose neither over ITC, recorded as rule 9. Checking the rows assigned earlier against the two rules changed two of them. 2B2X, admitted as SPR under rule 7, is a quadruple mutant measured only by ELISA and KinExA, and joins neither; 1Z7X is human RNase 1, while the paper measured bovine RNase A, and moves from the secondary set to neither. 1C1Y had not been in the hold-out, so it changes no count. The three new primary complexes pass every structural filter and match 1BRS at 93%, so `DECISION 14` removes them: the hold-out before it is 441 (297 / 54 / 90), the filter removes 50, and 391 are left (277 / 54 / 60). Of the 7 complexes still unread, 1FR2, 2GYK and 1TM1 match benchmark entries at 94-99% and 1SMF has a 9-residue side, so only 1DAN, 1K8R and 3KUD could still reach the hold-out. What was seen: the recorded Kd values, compared with the papers; and, after rule 8 was chosen but before 2B2X was reassigned, its row of the hold-out table, with its PRODIGY prediction and measured dG, printed while locating the entry. The reassignment follows from rule 8 and the paper's tables, not from that row. The rebuild ran PRODIGY on the three new complexes before this entry was committed, as it does for every entry; those predictions were not looked at and `DECISION 14` removes all three. No metric was computed. |
| 2026-11-30 | Settled `DECISION 4`: MAE is the primary metric of the head-to-head | The author chose MAE on the primary hold-out, with R, Spearman rho and RMSE reported for every model and a constant prediction as a reference. The reasons and the figures behind them come from the training set with PRODIGY's published predictions; no model was fitted and nothing on the hold-out was used. Part A is unaffected and still reports all four metrics. The header's list of settled decisions also gains `DECISION 1b`, which it had left out. |
| 2026-11-30 | Settled `DECISION 5`: 0.25 kcal/mol in MAE, three verdicts | The author chose a threshold of 0.25 kcal/mol with the verdicts meaningful, practically the same and unclear, applied in both directions. What the hold-out can resolve was estimated by fitting simple models on the training set and taking only the spread of the paired differences; the mean differences were never computed or printed. From the hold-out the estimate reads the group sizes. While it was being prepared the spread of repeated Kd values of hold-out complexes was also looked at; it was not used. No metric was computed. |
| 2026-12-02 | Settled `DECISION 1c`: rules 8 and 9 applied to every primary complex; analysis set 391 to 379 | The author chose to extend rules 8 and 9 of `DECISION 1b` from the 18 complexes whose method is recorded as "Other" to all 60 primary complexes of the analysis set, with a threshold of 5.5 A - PRODIGY's own contact cut-off, the one `DECISION 13` already uses - for construct differences the cited paper does not explain. All 60 papers were read. Twelve complexes go: three because the method the paper used is not on `DECISION 1`'s list (1F5R, an inhibition constant from enzyme kinetics; 5UFE and 5UFQ, yeast surface display read by flow cytometry), and nine because the paper did not measure the complex that was crystallized (1WQJ, 2DVW, 3MZG, 3N06, 3N0P, 3NCB, 3NCC, 4HRN, 5K39). The verdict for each, with the sentence it rests on, is in `data/primary_paper_check.csv`, which the build reads. `scripts/crystal_substitutions.py` measures how far every SEQADV substitution sits from the other side of its complex: 155 of 505 are within 5.5 A, in 51 complexes, 15 of them primary. Distance alone decides nothing - most of those 15 are chimeras and engineered binders measured in exactly the form crystallized - so the paper decides and the threshold only sharpens the case where the paper is silent. The hold-out is now 429 (297 / 54 / 78) and `DECISION 14` leaves 379 (277 / 54 / 48); the head-to-head's power was recomputed on 48 and its threshold of 0.25 kcal/mol is unchanged. The 331 antibody and TCR-pMHC complexes were not checked this way, which `LIMITATIONS.md` records. Also corrected in passing: the antibody cost under `DECISION 14` reads 5 of 297, not 5 of 298. What was seen: the recorded Kd values, compared with the papers, and the code, chain and type columns of the hold-out tables. No affinity prediction and no metric was looked at. |
| 2026-12-02 | Settled `DECISION 6`: Part C's primary endpoint is general error predictability, fitted on all three complex types | The author chose option (c). The endpoint is the cross-validated Spearman correlation between predicted and actual absolute error, one-sided, from a random forest with fixed hyperparameters and seed, in repeated nested cross-validation (5x5) split by cluster; R^2 against an intercept-only model is secondary. Option (b), which an earlier review had recommended, was rejected on power: that recommendation assumed n = 90, and the subset DECISION 3 actually fixes for Part C (X-ray, 2.5 A or better) holds 219 complexes in 178 clusters, of which only 35 in 30 clusters are primary. At that size (b) would need a hold-out rho of 0.53 to 0.55 on the primary complexes, or 0.37 to 0.38 pooled, against an in-sample interval that tolerates nothing above +0.253. This also settles the question section 5.4 left open: Part C is fitted on all three types with complex type as a feature, because 73% of the subset is antibody-antigen and a correlation on the pooled set without that feature could be a difference between groups reported as a relationship within them; the 35 primary complexes are reported every time as a pre-specified secondary result with their own interval and power. Section 6.2's mobility prediction is restated in the terms Part C measures: the permutation importance of the normalized interface B-factor is above zero and its direction is positive, one-sided, with loop fraction as the robustness check. `scripts/part_c_power.py` computes the power table of section 5.7; it reads only the code, resolution, structure method, complex type and cluster columns. No affinity, no prediction and no feature value was looked at, and no metric was computed. |
| 2026-12-02 | Settled `DECISION 7`: eight features named, ten as a pre-specified sensitivity set | The author chose eight features as the primary set — complex type, normalized interface B-factor, resolution, number of contacts, the apolar-apolar and charged-charged contact fractions, NIS apolar and NIS charged — and asked that a ten-feature set adding contact cluster count and contact density be run and compared. To keep that from being two chances at a positive result, the eight are primary and the ten are a pre-specified sensitivity analysis reported whatever it shows, the arrangement `DECISION 3` already uses for its two resolution thresholds. Excluded with reasons recorded: BSA (collinear with the contact count, which section 5.6 warns about), the other four contact fractions (the six sum to one), loop fraction (reserved for the robustness check of 5.3, where it replaces the B-factor) and the measured affinity, which enters the target directly and would make a larger error at an extreme affinity partly mechanical; that question becomes a stratum under `DECISION 9` instead. No feature value was looked at. |
| 2026-12-02 | Settled `DECISION 8`: one-sided sign test, minimum of five, non-cognate labelled by a written rule | The author chose a one-sided sign test on how many non-cognate complexes are predicted stronger than measured, with the difference in mean signed error reported beside it as a descriptive figure comparable with the in-sample +1.97. The minimum is five, the smallest n at which a one-sided sign test can reach p < 0.05 at all (0.5^4 = 0.0625, 0.5^5 = 0.031). Labelling is by a written rule fixed before any label is assigned: an engineered or designed partner, or two partners from different species with no natural complex recorded, applied from RCSB entries and the source databases and written to a table with the sentence it rests on. An antibody raised against its antigen is cognate. Recorded in advance: `DECISION 1c` removed 4HRN, 5UFE and 5UFQ, so of the five known candidates only 1SBB and 3MZW remain and this test will most likely not run — a stopping rule firing, not a result. No affinity or prediction was looked at. |
| 2026-12-02 | Settled `DECISION 9`: three strata, split by rank, computed on the whole analysis set; the floor is read in clusters | The author chose complex type, interface size and measured affinity, each split by rank into tertiles rather than by a threshold on the value, so that no boundary has to be chosen after seeing a distribution; the distribution of dG_exp in the hold-out has not been examined. The strata are computed on all 379 complexes in 300 clusters, because inside the primary group of 48 any split leaves at most 24 a side, where only a difference of 0.72 in R could be seen; the primary group is a level of the first stratum instead. The 15-complex floor is read in clusters, which is stricter than the wording in `CLAUDE.md` and never admits a stratum that wording would exclude. Measurement method and whether the temperature was reported were available and clear the floor, but are left out to hold the number of tests down and may only be run as exploratory. The review's figure of dR >= 0.33 at n = 90 does not reproduce and is replaced by a computed table in section 7; it was recorded as unverified. The affinity stratum carries a caution repeated wherever it is reported: dG_exp enters the target directly, so a larger error in the outer tertiles is partly mechanical. |
| 2026-12-02 | Settled `DECISION 10`: four primary tests, Holm within families and none across them | The author fixed four primary tests, one per question the project asks: Part A's performance against the published figure, Part B's head-to-head in MAE, Part C's cross-validated Spearman, and the non-cognate sign test. No correction is applied across the four, because they are four different hypotheses and correcting across unrelated questions would cost power that does not exist — at a Holm-adjusted 0.0125 Part C's endpoint would need rho 0.26 instead of 0.20. Holm applies inside the two families where one hypothesis is tested several times: the three model comparisons of Part B, and the levels within each stratum. Everything else is named and labelled exploratory, including the 3.0 A subset, the ten-feature set, the loop-fraction check, R^2, the mean signed error, Part C's primary-group subset, the PRODIGY-CRYSTAL analysis of `DECISION 12` and anything added later. The decision's real work is fixing the count at four before any of them runs. |
| 2026-12-02 | Settled `DECISION 15`: Part A compares against leave-one-out on the 69 non-antibody training complexes, in R with MAE beside it | `DECISION 10` had made Part A's performance against its published figure a primary test while section 3.4 still did not say which figure, and section 1.5 offers four candidates. The author chose leave-one-out on the 69 training complexes that are not antibody-antigen (R 0.642, MAE 1.63, RMSE 2.21) as the headline, with the requirement that any verdict of degradation hold against the 4-fold figure on the same 69 as well (R 0.622, MAE 1.67), which is the stricter claim; the all-81 figures are reported for the chain back to the published 0.737. Leave-one-out for the headline because it fits on 80 of 81 and so estimates the model that was published, where 4-fold fits on about 61 and is low by construction; the 69 rather than all 81 because the primary hold-out group holds no antibody and no TCR-pMHC complex and the training set holds no TCR-pMHC complex at all, so comparing against a figure that is 15% antibody would fold composition into a claim about distribution shift. Pearson R is the primary metric, since the published figure and the project's premise are in R, with MAE always beside it and a reading rule fixed here: a fall in R with no rise in MAE is an effect of spread, not degradation. The four candidates span only 0.032 in R, which is recorded so that the smallness of the choice cannot be claimed afterwards. `scripts/resample_training_fit.py` now prints MAE and all four comparators. Training set only; no hold-out prediction or metric was looked at. |
| 2026-12-02 | Added `DECISION 15a`: three verdicts for Part A, written after the numbers were known | The first run of Part A produced a pattern `DECISION 15` did not cover: on the primary group the MAE interval excluded both comparators while the upper end of the R interval sat 0.006 above the 4-fold comparator, so the requirement that a verdict hold against both comparators was met by MAE and not by R. `scripts/part_a_holdout.py` had resolved that by implementation, which is not a preregistered rule. The author chose three verdicts, the shape `DECISION 5` already uses for Part B: degradation when both intervals clear both comparators; effect of spread when R clears them and MAE does not, which is `DECISION 15`'s original sentence; mixed for everything else, reported with both intervals and the detectable difference and written up neither as degradation nor as its absence, since no equivalence threshold exists. Letting R alone decide would discard the more certain signal; letting either metric decide alone would be two chances at one claim. This clarification was written with the Part A figures in hand (R 0.463 [0.304, 0.628], MAE 2.258 [1.775, 2.803]), which is recorded in section 3.4 itself so that a reader can discount it; the 4-fold requirement was deliberately left in place although removing it would have given a cleaner headline. No filter, comparator, metric or interval changed, and Parts B and C are untouched. |
| 2026-12-03 | Corrections found on rechecking; the Part A comparator is disclosed as mislabelled and kept | `DECISION 15` described its comparator as the 69 non-antibody training complexes; they are the 69 outside functional classes A and AB, and two of them, 1MLC and 2VIS (filed as NC), are antibody-antigen complexes by their RCSB titles, so the training set holds 14 such complexes rather than 12. Without them the 4-fold comparator is R 0.637 instead of 0.622, and the primary group's verdict under `DECISION 15a` would be degradation instead of mixed. Found after the verdict was known; the author kept the preregistered 69 and the 67-complex figures are reported beside the verdict as a disclosed check. Also recorded in `DECISION 15`: its statement that the choice of comparator barely matters was wrong, and its reasoning omitted that both comparators are optimistic in R because neither resampling redoes the AIC selection of terms. `DECISION 15a`'s claim that its gap could not have been found before a run was false and is withdrawn. Wording corrected with no decision changed: `DECISION 6` gave a ratio of SDs as a ratio of ranges; `DECISION 7` described `ics_total` as Model 6's leading quantity, which Model 6 does not use, and said counting contacts does not distinguish electrostatics, which is wrong for a model with a charged-charged term; `DECISION 6` and `DECISION 10` called the same Part C result secondary and exploratory, now reconciled. The commit that added Part A said the fall in R is not explained by a narrower target range; the range-restriction correction puts the R expected from spread alone at 0.598, so spread explains about a quarter of the fall from 0.642 to 0.463, and `scripts/part_a_holdout.py` now prints that figure for every group as an exploratory check. |
| 2026-12-03 | Added `DECISION 5a`: test 2 is read off 98.3% Bonferroni intervals and holds the three comparisons on FS1 | `DECISION 10` applied Holm to Part B's comparisons, but Holm works on p-values and the verdicts of `DECISION 5` are read off an interval, and nothing said how the two meet; it also spoke of three comparisons where two feature sets give six. Found while reviewing the open items after Part A, before any Part B model was trained or scored. The author chose Bonferroni intervals, 1 - 0.05/3 = 98.3%, for all three verdicts, which keeps the chance of any false verdict among the three at 5% and changes neither the verdicts nor the 0.25 kcal/mol threshold; Holm has no simple interval form and differs little at three comparisons. Test 2 is ridge, random forest and gradient boosting on FS1 against PRODIGY; the three on FS2 are a separate family, corrected the same way and exploratory, because FS2 is second on the list of things to cut. `scripts/head_to_head_power.py` now prints the cost: on the primary group the half-widths become 0.17-0.23 (ridge), 0.36-0.43 (random forest) and 0.43-0.51 (gradient boosting). The threshold was not moved to compensate. |
| 2026-12-05 | Added `DECISION 6a`: Part C's endpoint ranked within complex type, read one-sided off the 5th bootstrap percentile, with a nine-point inner grid | Three gaps in `DECISION 6`, found while going through the open items after Part A. First, its pooled Spearman correlation credited the model with the difference in error between complex types, which a model knowing only the type would score, while the question is about interface properties; the author chose a within-type rank correlation, in which every group's ranks span the same range, with complex type kept as a feature and the secondary R^2 measured against per-type mean error. This was written after Part A had reported PRODIGY's mean error by complex type (2.26, 2.03, 4.64 kcal/mol), which is the group mean of Part C's target on a superset of its subset, and that is recorded in the decision; the flaw was visible from the training set alone, and the change makes a positive result harder. Second, a one-sided test had been given a 95% interval, which is one-sided 0.025 and not the 0.05 of section 5.7; the rule is now that the 5th percentile of the cluster bootstrap lies above zero, with the two-sided interval reported for reading, the endpoint averaged over the five repeats, and the bootstrap's treatment of out-of-fold predictions as fixed recorded in `LIMITATIONS.md`. Third, the forest's hyperparameters were fixed while the cross-validation was called nested; the inner loop now chooses `min_samples_leaf` in {1, 5, 10} and `max_features` in {0.33, 0.67, 1.0} by mean squared error, 500 trees, 5x5 split by cluster with seeds 0 to 4. No Part C feature had been computed and no error model fitted. |
| 2026-12-05 | Added `DECISION 9a`: strata compared in MAE, the affinity stratum split by predicted dG, tertiles drawn within complex type | Found while going through the open items after Part A; no tertile had been assigned and no stratum metric computed. Stratifying narrows a spread, and R falls whenever its spread narrows, so a difference in R between strata would mix model quality with stratum width; the author chose MAE, with mean signed error beside it and R printed but not compared. Tertiles of measured dG had an answer fixed in advance by regression to the mean, so the affinity stratum now uses predicted dG and asks whether PRODIGY is right when it predicts tight binding. Tertiles are drawn within each complex type and pooled, so no tertile is dominated by one type; ties are broken by PDB code and the complex at position i of n goes to tertile floor(3i/n). Ordered strata are compared by one contrast, top minus bottom tertile, with a 95% cluster-bootstrap interval; complex type by three pairwise 98.3% intervals, as in `DECISION 5a`, which replaces Holm within strata. Stratum 1's answer is already known from Part A, which is recorded. `scripts/part_c_power.py` now prints the detectable difference in MAE, 0.44 to 0.75 kcal/mol, from the training set and from the MAE and RMSE Part A had published. All strata stay exploratory. |
| 2026-12-05 | Added `DECISION 8a`: primary test 4 withdrawn, because the NC class is selected on affinity | Found while going through the open items after Part A; no hold-out complex had been labelled and the test had not run. Kastritis et al. 2011, Table II, defines the NC class: nine pairs of closely related complexes, the more affine member of each labelled cognate and the less affine noncognate. All eight NC complexes of the training set are noncognate members of those pairs, and six of their cognate partners are in the training set as well; PRODIGY predicts similar values for both members, so the weaker one is overpredicted and the stronger one underpredicted, and the in-sample finding of section 6.1 is largely a consequence of the definition. `DECISION 8`'s labelling rule would miss half of that class, and reproducing the source's definition on the hold-out would select on the outcome and compare a ddG. The author withdrew test 4; three primary tests remain, the test's number is kept, and `DECISION 8`'s text stays as the record. `DECISION 11a`'s reading of 2AQ3 as NC because of an engineered TCR, and `DECISION 8`'s placing of 1SBB under its clause 2, are recorded as wrong. `scripts/resample_training_fit.py` now prints the pairs; `LIMITATIONS.md` and the README are updated. The pairs were read from the paper's text on PubMed Central, not from the typeset PDF. |
| 2026-12-05 | `DECISION 8a`'s source checked against the typeset article | The pairs had been read from Kastritis et al. 2011 as converted text on PubMed Central, and `DECISION 8a` said they had not been checked against the typeset PDF. The author obtained the article; its Table II, on page 485, lists the same nine pairs and states that the more affine member of each is labelled cognate. Nothing in the decision changed; only the caveat is replaced, here, in `LIMITATIONS.md` and in a comment of `scripts/resample_training_fit.py`. |
| 2026-12-05 | `DECISION 1c`: 4HRN's citation corrected and its reason completed; no verdict changed | The recorded quote did not support the recorded verdict, so the row was rechecked. The citation was wrong: it named PLoS One 2013;8:e73851, a study of *Streptococcus pyogenes* diversity, where the affinity comes from Epa VC et al., PLoS One 2013;8(3):e59163 (PMID 23527120), the paper SKEMPI cites; the quote was verbatim from the correct paper. Reading it strengthened the removal. The authors disclaim their own absolute value, reporting KD 3.3 nM while stating the DARPin's known KD is 90-100 pM and that random amine coupling cost about 30-fold, the figure serving only to rank HER2 mutants; that is a gap of 2.10 kcal/mol in dG. The substitution argument was re-established from 4HRN's SEQADV and DBREF records rather than from the quote, and the paper's own interface list names the mutated position. 4HRN was already out of the hold-out, so no filter, count, metric or interval moved. The recheck also raised 1N8Z, which draws its affinity from the same paper and is in the analysis set; the author kept it, because `DECISION 1c` covers the primary group only and this paper was read by the accident of a shared citation, so removing one antibody complex of 277 after Part A had run would apply the rule selectively. Recorded in `LIMITATIONS.md`. |
| 2026-12-05 | `DECISION 13`'s residual re-measured after a conversion bug | `scripts/measure_modified_residue_bias.py` replaced pyroglutamate by its parent but dropped its side-chain oxygen, named OE in the PDB, because neither glutamine nor glutamate has an atom of that name; it is the oxygen both call OE1, and it is now renamed. The residual moves from 0.014-0.020 kcal/mol on average and 0.039 at most to 0.014-0.022 and 0.049. No contact count changed, no complex changes status, and the decision is unaffected. Found in a review of the code. |
| 2026-12-05 | Part C power figures corrected for the Fieller factor; `DECISION 10`'s Holm figure corrected to one-sided | `scripts/part_c_power.py` multiplied the standard error of Fisher's z by 1.06, but Fieller, Hartley and Pearson's 1.06 is a factor on the variance, so the standard error is sqrt(1.06 / (n - 3)). Every Spearman power figure was about 3% too conservative: section 5.7's table, section 7's table, and the figures quoted in `DECISION 6`, `DECISION 6a`, `DECISION 9` and `DECISION 10`, each corrected in place with the old value beside it. Separately, `DECISION 10` gave the rho Part C would need under Holm as 0.26 instead of 0.20; 0.26 was the two-sided figure for a one-sided test, and the corrected pair is 0.24 and 0.19. The figures move by 0.01 to 0.03, all in the direction of more power, and no decision rested on them. Found in a review of the code. |
| 2026-12-05 | Near-copy grouping (`DECISION 14`) corrected to test each pair both ways; antibody clusters 238 to 235 | Identity is divided by the query chain's length, so it is not symmetric, and `scripts/check_sequence_overlap.py` tested each pair of hold-out complexes with the alphabetically earlier one as the query only. Four antibody pairs (3L5X-3L5Y, 3L5X-4PS4, 3L5Y-4PS4, 5JHL-5KVG) match at 95% or more in the untested direction and were left in separate clusters. A pair is now grouped if either direction reaches 90%. This is a correction of the implementation, not of the rule, made after Part A was reported: the antibody group goes from 238 to 235 clusters and the analysis set from 300 to 297, no point estimate moves, the antibody intervals widen by 0.01 to 0.02, and the primary and TCR-pMHC groups, and so the verdict, are unchanged. The removal of near-copies of the benchmark was not affected. Found in a review of the code. |
| 2026-12-05 | `results/crystal_substitutions.csv` regenerated on the analysis set | The table had not been rerun after `DECISION 1c` and still held 391 codes, the 12 removed primary complexes among them. Rerun on the 379: 10 primary complexes have a substitution within 5.5 A instead of 15, and the antibody-antigen and TCR-pMHC counts (24 and 12) are unchanged. `DECISION 1c`'s figures for the 60 primary complexes it checked stay as written, with a note saying which run they come from. Nothing was removed or kept differently. Found in a review of the code. |
| 2026-12-05 | `DECISION 12`'s pilot figure corrected: 38 of 54, not 37 | The pilot ran two TCR-pMHC complexes on ATLAS's chain labels instead of the structures' own: 4Z7W as A,B,C against D,E (MHC chains on both sides; the mapping gives C,D,I against E,F) and 5D2N as A,C against D,E (H,L,G against C,F), and recorded both as finished. On the correct chains both are called crystallographic, so PRODIGY-CRYSTAL calls 38 of 54, median P(BIO) 0.26 among them; without the two it is 36 of 52. The pilot also skipped every hetero record and so never saw a modified residue; five sampled complexes carry pyroglutamate, and no outcome changes. The pilot now uses the resolved TCR chains and the build's test for modified residues, and passes UTF-8 to PRODIGY as the build does. The decision stands. Found in a review of the code. |
| 2026-12-05 | Added `DECISION 16`: how Part B is run | Found in a review of the preregistration; no Part B model had been trained and no FS2 feature computed. Sections 4.1 to 4.5 left open which model predicts the hold-out, the search grids and seeds, the definitions of the FS2 features, and the learning curve's metric, group and status. The author chose: one model per class, tuned and refitted on all 81, predicts the hold-out, with the nested 5x5 reported as training-set context; small fixed grids (ridge 20 alphas, the forest grid of `DECISION 6a`, boosting depth x trees), selection by MAE, seeds 0-4 and `random_state` 0; interface mobility as `DECISION 3`'s B ratio on every structure, resolution beside it; loop fraction from RCSB HELIX/SHEET records, the 81 downloaded and matched; hydrogen bonds as N/O pairs within 3.5 A and salt bridges as Asp/Glu-Lys/Arg pairs within 4.0 A (Barlow and Thornton 1983, PMID 6887253); and a learning curve in MAE with R beside it, on the primary group, 20 subsets per size, exploratory. The interface definition also fixes feature 2 of `DECISION 7` and the loop fraction of section 5.3. The header no longer says the design is complete: three terms of Part C remain to be defined. |
| 2026-12-06 | `DECISION 16`: atoms with occupancy 0 left out of the interface mobility ratio | Found while writing `scripts/fs2_features.py`: some structures carry heavy atoms with occupancy 0, placed in the model but not observed. They occur in 15 of the 81 training complexes and 24 of the 379 in the hold-out analysis set, and in 4 training complexes they also have B = 0, up to 15% of the atoms in 1FC2, which would make an interface look rigid for no physical reason. The author chose to leave them out of both means of the B ratio and to keep them everywhere else. The counts of such atoms were the only thing looked at; at the time no model had been fitted and no FS2 feature had been computed on the hold-out beyond the first five complexes while testing the script. The ratio is also feature 2 of `DECISION 7`, so Part C follows the same definition. |
| 2026-12-06 | `DECISION 16`, point 4: which models the learning curve shows, and its spread | Found while writing the learning-curve script: section 4.5 names "FS1-ML and FS2-ML" without saying which of the three model classes. The author chose all three, so that no class is picked after its result is known, with one row of panels per class. `CLAUDE.md` asks for a bootstrap interval on every metric; the author chose to show the spread over the 20 subsets that point 4 already fixes and to add no cluster bootstrap, because the curve is exploratory and at 81 its models are those of the head-to-head, whose intervals are reported. Decided after the FS1 head-to-head was scored and while the FS2 head-to-head was running, with no FS2 result and no point of the curve known. |
| 2026-12-07 | Added `DECISION 6b`: complex type's encoding and permutation, importance and when it is above zero, a feature's direction, and agreement in section 5.3 | The cover listed three terms Part C left undefined; writing them down found a fourth, the "partial direction" section 6.2 requires. Left open, the script would have settled them. The author chose: complex type as three 0/1 columns permuted as one feature, every other feature permuted within its type, so that importance measures what the within-type endpoint of `DECISION 6a` measures; importance as the rise in squared error over 10 shuffles in each of the 25 outer folds, above zero if the 5th percentile of a 10 000-resample cluster bootstrap is, the same one-sided reading as the endpoint; direction as the partial dependence from the 25th to the 75th percentile, positive if its mean over the folds is, read only when importance is above zero; agreement as the same verdict on section 6.2 with the loop fraction in place of the B-factor ratio. Decided after Part A, Part B, its learning curve and the strata were scored. The strata had shown PRODIGY's signed error changing with interface contacts, a Part C feature, and the B-factor ratio and loop fraction had been computed on the hold-out for Part B, their medians by type seen; neither had been set against PRODIGY's error, and no Part C model had been fitted. |
| 2026-12-08 | Added `DECISION 17`: the measured-entropy check on the ITC subset | Part C tested the entropy hypothesis only through structural proxies, the B-factor ratio and the loop fraction, and both came back not supported, the B-factor ratio with the opposite sign. The author asked whether the hypothesis could be tested against a measured quantity instead and authorized the data scope it needs: enthalpies read from the affinity papers of the 50 complexes of the analysis set measured by ITC. ddG is still untouched and the target is still PRODIGY's absolute error on dG. The author chose: -T*dS* as dG_exp - dH, which puts dG_exp inside the predictor; every ITC complex with no structural filter, the single TCR-pMHC complex dropped for want of a within-type rank, leaving 49 in 42 clusters; the endpoint as the partial correlation of -T*dS* with the absolute error holding dG_exp fixed, on within-type ranks, one-sided, positive if the 5th percentile of the cluster bootstrap is above zero, with the uncontrolled correlation and that of dG_exp beside it; a 2 K tolerance between the temperature of dH and that behind dG_exp, wider differences excluded and logged; and a floor of 25 surviving complexes below which the check is declared underpowered and reports no correlation at all. Exploratory under `DECISION 10`. Decided after Part C had been scored on the hold-out, with its three runs known, and before any enthalpy value was read; the only things looked at were how many complexes are ITC, how they fall by type and cluster, how many carry a reported temperature, and the power those counts give. Two published objections to the design are recorded in section 5.8 beside it. |
| 2026-12-08 | Added `DECISION 17a`: how figure values, supplement values and doubtful values are treated in the measured-entropy check | Reading the 49 papers turned up three cases `DECISION 17` did not foresee: 7 complexes whose dH is printed only inside a figure, 2 whose dH is in the Supporting Information, and 4 whose dH the paper itself makes doubtful (an approximate value, figures that contradict the paper's own Kd, or a fit that assumes 42% active protein). The author chose: numbers printed in figures count, values read off curves do not; supplements count, with the row chosen by its match to the Kd behind dG_exp; doubtful values are excluded from the endpoint under a stated three-part test, with one pre-specified sensitivity run that adds them back. Decided after the dH values in text and tables had been read, including the four doubtful ones, and before the 9 figure and supplement values were read or any endpoint computed. The 28 values already clean cleared the floor of 25, so no rule was needed to keep the check alive. |
| 2026-12-09 | Added `DECISION 14a`: the grouping rule is repaired so that it sees every chain of a side, peptides included | `DECISION 14` grouped near-copies by the best matching chain on each side and ignored chains under 10 residues. For TCR-pMHC that is the wrong test: the MHC heavy chain is shared across HLA-A2 complexes and matches at close to 100%, while the peptide that distinguishes them is 8 to 11 residues in 35 of the 54 complexes and never reaches the comparison. The result was one group of 23 complexes holding 19 distinct antigens and affinities from -5.26 to -14.08 kcal/mol. The defect, and the prediction that this group merges different TCRs or peptides, were recorded in `LIMITATIONS.md` on 2026-11-29, four days before Part A was first scored. The rule now requires every chain of a side to find a partner and compares chains down to 5 residues; the threshold, the linkage and the both-ways test are unchanged, and `REMOVE_AT` is untouched, so no complex enters or leaves the hold-out. Settled on group counts alone, with no metric recomputed beforehand, and pushed before the antibody count was obtained. The correction narrows intervals and so favours the author, which is stated in the decision; every figure it moves is reported beside the one it replaces. |
| 2026-12-09 | Added `DECISION 18`: whether the systematic error on TCR-pMHC can be removed by a per-type constant | Part A found that 53 of 54 TCR-pMHC complexes are predicted to bind more strongly than measured, by 4.59 kcal/mol. Nothing in Parts A to C asks whether that offset is removable, and the answer changes what a reader should do with the tool. The author chose: one constant per complex type, the mean signed error of the training folds, estimated by repeated 5-fold cross-validation split by cluster with seeds 0 to 4; the endpoint is the reduction in MAE on TCR-pMHC with a 95% cluster bootstrap, counted as working if the interval excludes zero; the other two types are reported beside it without a verdict, so there is one comparison and no family to correct. Recorded before it ran: a constant, and any affine map, leaves Pearson R and Spearman rho unchanged, so the check can move the systematic error and nothing else; and because the constant is learned from hold-out affinities, a positive result licenses de-biasing a class from measured examples, not a correction applied without data. The mean rather than the median was chosen so that the estimator is not picked to suit the metric it is judged by. Exploratory under `DECISION 10`, and not a fifth primary test. |
| 2026-12-09 | Added `DECISION 19`: whether the relationship between interface size and measured affinity accounts for the TCR-pMHC offset | Section 3.6 showed the offset is about 4.6 kcal/mol and removable by a constant, but not where it comes from. The author chose a test that uses no model output at all: a line of measured dG on total interface contacts, fitted on the 81 training complexes, applied to the TCR-pMHC complexes, with the mean of dg_exp - dG_line as the quantity. Regressing PRODIGY's error on contacts was rejected as circular, since the prediction is a linear function of those same counts. Two figures are reported, the predicted offset and the fraction it is of the measured 4.59, each with a cluster bootstrap that resamples the TCR-pMHC clusters and the 81 training complexes together so the ratio's interval accounts for both; no threshold and no verdict. The share of TCR-pMHC complexes whose contact count lies inside the training range is reported first, and the endpoint repeated on that subset, because a line says nothing reliable outside the range it was fitted on. Recorded before it ran: a matching figure is consistent with the mechanism and does not prove it, and one predictor is a simplification of a model with nine terms. Exploratory under `DECISION 10`. |
| 2026-12-09 | Added `DECISION 20`: hold-out structures are renumbered, because PRODIGY silently deletes residues with an insertion code | An external review of the repository found that `prodigy_prot` 2.5.1 detaches every residue whose insertion code is not blank, without warning. The 81 training structures are renumbered and carry none; the hold-out comes from RCSB and does. Over the analysis set that is 1054 residues in 96 of 277 antibody-antigen complexes, 31 in 23 of 54 TCR-pMHC and 6 in 2 of 48 primary, and for antibodies the Kabat scheme puts them in the CDR loops that contact the antigen. So the model was fitted on whole interfaces and tested on truncated ones. Fourteen affected complexes were rescored before and after renumbering: antibodies move by -0.483 kcal/mol on average, TCR-pMHC by +0.033, primary by -0.050; the direction could not be reasoned out beforehand because Equation 2 carries mixed signs. The author chose to renumber every hold-out structure and rerun, making that the primary result since the training archive is renumbered too, while keeping the as-deposited figures beside it because that is how a reader runs the tool. Membership, filters and grouping are untouched; only the scoring input changes. The expected shifts are written into the decision before the rerun. |
| 2026-12-09 | `DECISION 20` addition: MODRES and SEQADV follow the new numbering, and `crystal_substitutions.py` stays on the deposited files | Renumbering the coordinates left the header records pointing at numbers that no longer exist, and two scripts read such records. `measure_modified_residue_bias.py` finds a modified residue through MODRES and checks that the dG it recomputes equals the dG the build recorded; on the deposited files that check failed for 2J4W (10.509 against 11.6), which is how the inconsistency was found. The author chose to rewrite MODRES and SEQADV along with the coordinates, so that the first script can read the same files the build scores: across the hold-out every MODRES record names a residue that has coordinates, so no lookup can miss or land on another residue. `crystal_substitutions.py` keeps reading the deposited files, because 2586 SEQADV records name a residue the crystal never resolved and for 897 of them the number they carry is the new number of a different residue, which would make it report substitutions the crystal does not have. HELIX, SHEET, SITE, SSBOND, LINK, CISPEP and DBREF are left as deposited and nothing reads them. The same work fixed two things in `scripts/build_holdout.py`: a missing structure was fetched into whichever folder was being scored, so the renumbered folder could have received a file carrying insertion codes under a name promising none, and the as-deposited run wrote over the primary table instead of its own. No endpoint, filter or prediction changes; the renumbered coordinates are byte-identical to those already scored. |
| 2026-12-09 | Added `DECISION 14b`: a robustness check that groups TCR-pMHC peptide variants together | `DECISION 14a` splits peptide variants apart, which is right for measured affinity and may be wrong for the prediction: PRODIGY sees almost the same interface whichever peptide sits in the groove, so the predictions are dependent where the measurements are not. Measuring this first found 24 pairs of TCR-pMHC complexes in different groups whose every chain of 12 residues or more matches at 90%, so that only the peptide separates them; merging them takes the group count from 38 to 28; and within those pairs the predictions differ by 0.60 kcal/mol on average against 1.70 for the measurements. The author chose to keep `DECISION 14a` as the rule and to report the TCR-pMHC endpoints of Part A, section 3.6 and section 3.7 a second time under the merged grouping, each beside the primary figure, with no threshold and no verdict. Merging can only widen the intervals, so a conclusion that survives is safe against the objection and one that does not is shown to depend on treating peptide variants as independent. Everything known before the decision was written is listed inside it. |
| 2026-12-15 | Erratum to `DECISION 20`: PRODIGY's deletion of insertion-coded residues is partial, and two counts in the decision were counts of a wider thing | Found while checking the rescored results independently, after every part had been rerun. The loop in `prodigy_prot` removes items from the list it is walking, so it skips the neighbour of each residue it deletes: of 2271 insertion-coded residues in the 168 hold-out files that carry any, 1447 are deleted and 824 survive. The 1054 residues in 96 of 277 antibody-antigen complexes (and the matching counts for TCR-pMHC and primary) count residues and complexes with an insertion code anywhere in the two partner chains, not residues lost at the interface; at the interface 600 contacts are added, in 80 of the 379 complexes (76 antibody-antigen, 4 TCR-pMHC, none of the 48 primary), and the one primary dG that moves, 1FY8, moves by 0.1 kcal/mol. The original text is left as written so that the history shows what was believed. The decision itself, to renumber every structure and make the renumbered run primary, is unaffected. The 600, 76 + 4 and 0 of 48 follow from the committed tables; the 2271, 824 and 1447 were counted by a check outside `run_all.py` and are not yet reproducible from it. |
| 2026-12-15 | Header of the preregistration lists `DECISION 14b` and counts thirty-four decisions instead of thirty-three | Bookkeeping only. The status line left out `DECISION 14b`, which is settled in the body (2026-12-09). No decision text changed. |
| 2026-12-15 | Addition to `DECISION 7`: how the two extra features of the ten-feature set are computed | `DECISION 7` named contact cluster count and contact density but gave no way to compute either, so the set was never run. The author chose the definitions from options put to her on 2026-12-15: buried surface area by freesasa with a 1.4 A probe, contact density as `ics_total` per 100 A^2 of it, and contact clusters as single-linkage groups of interface C-alpha atoms at 8 A, a conventional patch size that is not tuned and the only cutoff that will be run. Decided after every Part C result was known and before either feature had been computed for any complex, which is stated in the addition. The ten-feature run is reported beside the primary set, never in its place. |
| 2026-12-15 | Addition to `DECISION 1`: what the secondary comparison on the excluded methods compares, and how its set is cut | `DECISION 1` named the comparison and its floor but not what is compared between method groups or how the set is assembled, so it was never run. The author chose, from options put to her on 2026-12-15: Part A's metrics (Pearson R, MAE, signed error) with the difference to the reliable comparator, each from a cluster bootstrap; the comparison over all complex types and within type primary, headline within type; and mixed-method codes excluded and counted. Excluded methods are not pooled, a group below 15 clusters is listed and not analysed, and the floor is not relaxed. Decided after every result of Parts A, B and C was known and before any complex of the secondary set was scored. |
| 2026-12-22 | Correction to how the Part C subset of `DECISION 3` is applied: three X-ray structures that the filter had dropped are admitted; the decision does not change | `DECISION 3` and `DECISION 6` keep X-ray structures at 2.5 A or better for Part C (3.0 A for the sensitivity subset). The filter read a blank Structure Method as not X-ray, and the source leaves it blank for 3L5Y, 3RVV and 3RVW, whose files all state X-RAY DIFFRACTION. It was found by a review of the repository after Part C had been run. `scripts/build_holdout.py` now fills a blank from the structure file's own header. The preregistered subset is 221 complexes in 186 clusters, not 219 (the 3.0 A subset 379, not 376, in 320 clusters). The decision text, section 5.7 and `DECISION 6` still quote 219 complexes and 178 clusters; they are left as written, and `DECISION 14a` had already moved the 178 to 186. Part C was rerun: the endpoint went from -0.086 to -0.066 and no verdict changed. The rule was not chosen after seeing the numbers: it is the one the decision states, applied to the three structures it already covered. The old and the new figures are both in `LIMITATIONS.md` and the README. |
