# Limitations

What this project cannot conclude, and why. Written as the work proceeds rather than at
the end, so that the reasons are recorded while they are still fresh.

Each item carries its status:

- **measured** — established with a number in this repository, reproducible by a script.
- **anticipated** — a known property of the design, not yet quantified here.
- **unverified** — taken from a secondary source and not yet checked against the original.

Nothing marked *unverified* belongs in the README, an application, or a letter.

---

## What the design cannot cleanly separate

### Composition against model quality

**measured.** Pearson R responds to the spread of the target, not only to the accuracy of
the predictions. In PRODIGY's training set, antibody complexes span a much narrower range
of measured affinity than the rest: SD 1.07 against 2.87, a ratio of 2.68 with a bootstrap
95% CI of [1.99, 4.46]. In the candidate pool for the hold-out, 63% of complexes come from
SAbDab alone, against 15% antibody in the training set; SKEMPI adds antibody complexes of
its own, so the true share is higher.

A single pooled correlation on a hold-out of that composition would therefore mix a model
effect with a composition effect. `DECISION 11` splits the hold-out by complex type to
avoid pooling them, which contains the problem but does not remove it: the two subsets
still differ from the training set in ways other than complex type, and only the headline
comparison is protected.

Reproduce with `scripts/training_set_composition.py`.

### Measurement method against complex type

**measured.** In the candidate pool, every measurement method the PRODIGY authors excluded
occurs only in SKEMPI, apart from 8 SAbDab complexes measured by ELISA, while antibody
complexes are measured almost entirely by SPR and ITC. A comparison of reliable against
unreliable methods across the whole pool would therefore be a comparison of complex types wearing a measurement label.

`DECISION 1` restricts that comparison to SKEMPI, where the entanglement is weaker. It is
not absent: SKEMPI itself over-represents the complexes people choose to mutate, mostly
enzyme-inhibitor and antibody-antigen pairs.

Reproduce with `scripts/survey_holdout_source.py`.

### Interface mobility against crystal quality

**anticipated.** Mean B-factor depends on resolution, refinement protocol, overall scaling
and solvent content about as strongly as it depends on genuine mobility. Normalizing
within each structure removes the global scale, and the resolution threshold removes the
worst cases, but neither removes the residual: at low resolution B-factors become more
uniform, so the interface-to-chain ratio compresses toward one regardless of how mobile
the interface actually is.

A test of the entropy hypothesis built on B-factors therefore retains some component of a
test of crystal quality. The pre-specified robustness check using loop fraction instead of
B-factor exists for this reason; agreement between the two is evidence, disagreement
localizes the artefact.

---

## What the available data cannot support

### The hold-out is selected by metadata completeness

**measured.** Of the 3027 PDB codes in PPB-Affinity that carry a wild-type row, only 804
have a measurement method recorded on one; PDBbind and Affinity Benchmark rows carry none
at all. Requiring a recorded method is therefore not a neutral filter: complexes
whose method was curated may differ systematically from those whose was not, in age,
source database, or how carefully the original paper was read.

The resulting hold-out is a sample of what has been well annotated, not a sample of
protein-protein complexes. Nothing in this project corrects for that, and no conclusion
should be phrased as being about protein-protein complexes in general.

Experimental temperature is reported on 446 of the 1140 candidate rows, 39%. Another 91
carry SKEMPI's `298(assumed)`, which means the paper gave none, and 603 are empty, all of
them SAbDab rows. That is why temperature is not used as a stratum.

### Experimental dG is computed at differing temperatures

**measured.** dG = RT ln(KD) uses the temperature of each measurement, and 25 C where none
is reported, which is the convention of the benchmark the training set comes from: 137 of
its 141 point-Kd rows reproduce to rounding under it, against 99 under a uniform 25 C. So
both sets put each complex at its own temperature: mostly 293 to 310 K, three hold-out
complexes at 277 to 288 K, and three complexes of proteins from thermophiles measured at
333 and 338 K (two cohesin-dockerin pairs, 1OHZ and 2CCL, at 338 K, and LysW with LysZ,
3WWN, at 333 K).

Converting every KD to a common temperature would need the binding enthalpy, which is not
available for almost any complex here. The consequence is scatter in the target that no
contact model can explain, the same in kind as in the training set. Where temperature is
missing, the true value is unknown; at 37 C instead of 25 C a 1 nM complex would move by
about 0.5 kcal/mol.

### The recorded affinity may be for a different protein than the structure

**measured on the primary group, unverified for the antibody and TCR-pMHC groups.** Under
`DECISION 1b` the papers of 11 of the 18 "Other" complexes were read: 1Z7X pairs the
structure of human RNase 1 with the affinity of bovine RNase A, the 1C1Y value is not
stated in the paper cited for it, and 2B2X, a quadruple mutant, had first been classified
by the method used for its parent. All three are left out under rules 8 and 9, and 2NYY,
which could not be reopened, is left out on method.

`DECISION 1c` then put the same two questions to every complex of the primary group. All
60 papers were read and 12 complexes were removed: three because the technique is not the
one recorded (1F5R by enzyme inhibition, 5UFE and 5UFQ by yeast surface display read with
flow cytometry), and nine because the paper did not measure the crystallized complex
(1WQJ, 5K39, 2DVW, 4HRN and the five prolactin structures 3MZG, 3N06, 3N0P, 3NCB, 3NCC).
That is one complex in five.

**The antibody-antigen and TCR-pMHC groups were not checked this way**, and they are the
larger part of the hold-out. They take their affinity and method as recorded in
PPB-Affinity. There is direct reason not to treat that as safe:
`scripts/crystal_substitutions.py` finds a substituted residue within PRODIGY's 5.5 A
contact cut-off of the other side in 24 antibody-antigen and 12 TCR-pMHC complexes. In
the primary group that same signal was sometimes innocent — a chimera or an engineered
binder measured in exactly the crystallized form — and sometimes not, and only the paper
could tell the two apart. One in five is the only rate available for what the unchecked
331 may contain, and the groups differ enough that it is a guide and not an estimate.

### Modified residues are invisible to the model, including away from the interface

**measured.** PRODIGY scores only the 20 standard amino acids. Modified residues —
pyroglutamate, phosphoserine and the like — are stored as hetero records and are skipped
entirely: running it on a structure containing them and on the same structure with them
deleted gives identical contacts, identical NIS percentages and an identical dG.

`DECISION 13` removes a complex only when such a residue sits within the 5.5 A contact
cut-off of the other side, since only there can its absence change the contact count. That
argument does not cover %NIS, which is computed over the whole surface, so an invisible
residue anywhere shifts the prediction a little. Replacing each such residue by its
standard parent and re-running PRODIGY moved the predicted dG by 0.014 to 0.022 kcal/mol on
average and 0.049 at most over 17 of the 18 kept complexes, against the model's RMSE of
1.88; no contact count changed. The eighteenth, 5E8E, also carries a residue with no
standard parent and could not be measured.

So 18 complexes are kept carrying a bias of a few hundredths of a kcal/mol each. It is
small, it is not zero, and it is not corrected anywhere. Reproduce with
`scripts/measure_modified_residue_bias.py`.

### Complex type rests on two external databases

**measured.** `DECISION 11a` takes complex type from SAbDab2 and STCRDab. Both can be
incomplete. Three Fab complexes in the hold-out, 3L5Y, 3RVV and 3RVW, are missing from
SAbDab2 altogether although their own structure records name heavy and light chains, and
STCRDab's downloadable summary stops at depositions of August 2024. The script flags such
cases rather than resolving them, and six were flagged. The three Fabs are assigned to
antibody-antigen by a supplementary rule that needs two other annotations to agree. But an
antibody or TCR complex
that neither database lists and that no annotation names as such would pass as primary
unnoticed. Checking the structures' own molecule names (COMPND records) of the primary
complexes for antibody, TCR and MHC terms finds only the three settled by hand, 1SBB, 3MZW
and 4N8V; the three added later are barnase with barstar. A name such as "D5" would slip
past that check too.

STCRDab and SAbDab2 are also moving targets. SAbDab2 serves only its current weekly
summary, so the snapshot used here cannot be downloaded again; `download_data.py` sets a
mismatching download aside rather than using it.

### One antibody complex is known to rest on a value its paper qualifies, and it was kept

**measured.** 1N8Z, trastuzumab with the HER2 extracellular domain, is in the analysis set
and contributed to Part A's antibody-antigen group. Its affinity (KD 1.31 nM, dG -12.11)
comes from Epa VC et al., PLoS One 2013;8(3):e59163, the same paper that supplies 4HRN. In
that paper the trastuzumab measurement is qualified: "complete dissociation was not
achievable in a practicable timeframe", which bears on the fitted off-rate and so on
KD = k_d/k_a. The crystal also holds a Fab where the measurement used whole IgG, though
that is true of most of the 277 antibody complexes rather than this one in particular. The
constructs otherwise agree, and the entry carries no engineered substitutions.

It was kept, and the reason is worth stating plainly because it is about procedure rather
than chemistry. `DECISION 1c`'s paper check covers the primary group only; the
antibody-antigen and TCR-pMHC papers were deliberately left unread, which is recorded in
the preregistration's scope paragraph and below. This paper was read only because 4HRN
cited it. Removing 1N8Z on that basis would apply a preregistered rule to one complex out
of 277, selected by the accident of a shared citation, and after Part A's numbers were
known.

The asymmetry this leaves is the limitation: the antibody group now contains exactly one
complex whose source paper has been read, and it is the one where a qualification was
found. That is not evidence that it is the only such complex. It is evidence that reading
the papers finds things, and that for 276 of them nobody has looked.

### Stratification can only see very large differences

**measured; recorded, not fixed.** `DECISION 9` splits the analysis set into three strata,
each into tertiles by rank. A tertile of the 379 holds about 126 complexes, and two strata
of that size can only resolve a difference in R of 0.35 or more. Inside the primary group
of 48 complexes any split leaves at most 24 a side, where the figure is 0.71 — larger
than any difference that plausibly exists. This is why the strata are computed on the whole
analysis set and why none of them is a primary test under `DECISION 10`.

The consequence for how results are written: when no stratum differs, that is not evidence
that PRODIGY behaves the same across the groups. The README states the difference that
could have been seen at the sizes involved, as section 7 of the preregistration requires.

*Updated 2026-12-05 by `DECISION 9a`.* Strata are now compared in MAE, because R falls
whenever a stratum narrows a spread, and that is what stratifying does. The contrast
between the top and bottom tertile can see a difference in MAE of 0.44 to 0.76 kcal/mol
(`scripts/part_c_power.py`), two to three times the 0.25 that `DECISION 5` calls
meaningful. The affinity stratum, which as first written split by measured dG and so had an
answer fixed in advance by regression to the mean, now splits by predicted dG. Tertiles are
drawn within each complex type, so that a difference between tertiles cannot be a
difference between types. Near-copies of one cluster can still straddle a tertile boundary,
which makes neighbouring tertiles slightly dependent.

*Measured 2026-12-07 (`scripts/stratification.py`):* the two contrasts' 95% intervals came
out at +/- 0.75 and 0.76 kcal/mol, wider than anticipated, so a difference in MAE would
have been detected with 80% power at about 1.1 kcal/mol, not at 0.44 to 0.76. A likely
reason, not checked, was that each third holds 18 TCR-pMHC complexes from only 20 clusters
in all, whose errors are much larger than the rest. *Rerun 2026-12-09 under
`DECISION 14a`:* that reason was part of it. With the TCR-pMHC group in 38 clusters the
half-widths fall to 0.64 and 0.68, and the detectable difference to about 0.9 kcal/mol,
which is closer to the 0.44 to 0.76 expected but still above it. *Rescored 2026-12-10 under
`DECISION 20`:* the half-widths are 0.60 and 0.63 and the detectable difference is still
about 0.9 kcal/mol, so the power did not change in any way that matters. Neither contrast
found a difference, and at this power that says little. Only the complex-type stratum found one: TCR-pMHC
against each other type. The opposite signs of the mean signed error in the top and
bottom thirds are described in the README, not tested.

### Part A's comparator includes two antibody complexes, and correcting that changes the verdict

**measured; disclosed, not corrected.** `DECISION 15` compares the primary hold-out group
with leave-one-out on the 69 training complexes outside functional classes A and AB, and
described them as non-antibody. Two are not: 1MLC and 2VIS, filed as NC, are
antibody-antigen complexes by their RCSB titles. Without them the 4-fold comparator rises
from R = 0.622 to 0.637, the hold-out's R interval [0.302, 0.628] clears it, and the
verdict under `DECISION 15a` becomes degradation instead of mixed.

This was found after the verdict was known, and the correction would move the headline in
the direction the project expected, so the author kept the preregistered comparator. Both
verdicts are printed by `scripts/part_a_holdout.py`, and the README gives them together.

A second bias runs the other way. The published model chose its six terms by AIC on all
81 training complexes, and neither resampling scheme redoes that inside its folds, so both
comparators are somewhat too high in R, which makes a fall on the hold-out look larger.
The two errors push in opposite directions and are not known to cancel.

### The mixed verdict of Part A depends on the random seed of the 4-fold comparator

**measured 2026-12-25; disclosed, not corrected.** `DECISION 15a` gives the verdict
"degradation" only if the hold-out's R interval lies below the 4-fold comparator as well as
the leave-one-out one. The 4-fold comparator is R = 0.622, the mean of ten repeated 4-fold
cross-validations on the 69 training complexes, started from seed 0
(`scripts/resample_training_fit.py`, copied into `scripts/part_a_holdout.py`). The upper end
of the primary group's R interval is 0.6276. The verdict is "mixed" because 0.622 is
0.006 below that bound.

Seed 0 is one draw of the ten shufflings. Run with 200 different seeds, the same procedure
gives a mean of 0.629 (SD 0.010, range 0.602 to 0.658), and in 54% of the seeds the
comparator is above 0.6276, which would have read as degradation. So the preregistered
verdict is mixed because of where one seed happened to fall; a different seed would have
given the other verdict in about half of the cases. The leave-one-out comparator has no
seed, and against it the hold-out's R is clearly lower (upper end 0.628 against 0.642).

What does not depend on the seed is the MAE side. The 4-fold MAE comparator is 1.668 at
seed 0 and 1.651 on average (SD 0.023, range 1.582 to 1.712 over the 200 seeds), and the
lower end of the primary group's MAE interval is 1.776, above every one of them. The error
rises under every seed; what moves with the seed is only whether the R interval clears the
comparator.

The comparator was fixed before the hold-out was scored, and the seed was part of what was
fixed, so the verdict stands as preregistered and is reported as mixed. Nothing here
replaces it; the README should be read with the fact that "mixed" and "degradation" are
separated by less than one standard deviation of the comparator. This was found by an
external check; the 200 seeds were rerun here with the training code unchanged, and seed 0
reproduces 0.622 and 1.668.

### Part C's primary result is mostly about antibody-antigen complexes

**measured; recorded, not fixed.** `DECISION 6` fits the error model on all three complex
types, because the primary group alone has 35 complexes in 30 clusters and cannot detect a
correlation below rho = 0.42. The pooled subset has 221 complexes in 186 clusters, and 162
of them — 73% — are antibody-antigen. Since `DECISION 6a` the endpoint ranks complexes only
against others of their own type, so the difference between the groups no longer counts
in the model's favour; but each group still weighs in by its number of complexes, so a
positive result is in the main a statement about antibodies, and the primary group is the
part of the hold-out the project's question is really about.

This is why the 35 primary complexes are reported every time as a pre-specified secondary
result, with their interval and the detectable effect beside them. The honest reading of a
positive pooled result with an inconclusive primary subset is "visible on the pooled
subset, not resolvable on 30 clusters", and that is how the README states it.

The alternative was to fit on the primary group alone and accept a test with no power,
which would have produced a null result that no reader could distinguish from an absent
effect. Neither option is good; this one at least reports what it can and cannot see.

### Part C's interval treats the error model's predictions as fixed

**anticipated; recorded, not fixed.** `DECISION 6a` reads Part C's endpoint off a cluster
bootstrap of the out-of-fold predictions. Those predictions come from forests fitted on the
same data, and the bootstrap does not refit them, so the variability of fitting is left out
and the interval is somewhat narrower than the truth. A permutation test that reran the
whole nested cross-validation on shuffled errors would not have this flaw. It was not
chosen because it takes hours to run and needs its own rule for shuffling clusters of
near-copies, which would be one more decision made with the hold-out in view.

The size of the effect is not known. A result that clears zero by a small margin should be
read with that in mind, and the README says so if it happens. The 3.0 A sensitivity subset
once did (5th percentile +0.018 before `DECISION 14a`, +0.0007 after it), but not on the
current scoring: its 5th percentile is −0.086 and the endpoint +0.007, not positive by the rule. No
run clears zero now, so the caveat is not live today; it applies to any rerun that puts an
interval just above zero.

### The error model is no better than its baseline, which makes its importances hard to read

**measured; recorded, not fixed.** On the preregistered 2.5 A subset the forest's R^2
against a model that predicts each complex type's mean error is −0.075 [−0.170, +0.013],
and on the 3.0 A subset −0.030 [−0.110, +0.041]. In both it is indistinguishable from that
baseline, and on the primary subset it is now slightly worse than it. (Figures rerun under
`DECISION 20`; they were −0.008 and +0.012 after `DECISION 14a` and −0.024 and +0.013
before that. Every version has had the same reading.)

Permutation importance is still reported, because `DECISION 6b` fixed it in advance and
because section 6.2's verdict is defined through it. But the quantity it measures is how
much a feature contributes to *this* model's predictions, and a model that predicts no
better than a per-type mean has little for a feature to contribute to. The importances
should therefore be read as a description of the fitted forest, not as evidence about which
interface properties govern PRODIGY's error. The one importance that is large and stable,
complex type, is also the one Part A had already established.

The `DECISION 20` rerun made this sharper rather than softer. Before it, `ics_total` and
`nis_apolar` also had importances whose lower bound cleared zero, in all three runs. After
it, neither does, and the only feature left above zero is complex type, with `nis_charged`
on the 3.0 A subset alone. Those two features are PRODIGY's own contact and non-interacting
surface counts, which the renumbering changed directly. Every seed in the run is fixed, so
the shift comes from the data and not from a different random draw. The forest's one
durable finding is which type of complex it is looking at.

This weakens the "not supported" verdict for section 6.2 in a direction worth naming: a
feature can fail to matter to a model that itself does not work, without that saying much
about the hypothesis behind the feature. It is one of the reasons `DECISION 17` added a
test against a measured quantity.

### Part C's endpoint reads low because the test folds are pooled

**measured; post hoc, 2026-12-26; the endpoint is not changed.** `DECISION 6a` computes the
endpoint on the out-of-fold predictions of all five test folds together. Pooled
cross-validation has a known side effect that neither `DECISION 6` nor `6a` foresaw: a test
fold with larger errors than average leaves training folds with smaller ones, so a model
that has learned the level of the error predicts lower for that fold, and the pooled
correlation is pushed below zero with no information about single complexes. The check of
2026-12-26 found it. `scripts/part_c_pooling_check.py` measures it on the saved
predictions.

The size of it: each type's mean error in the training folds, a predictor that is constant
inside every fold and type, has an endpoint of −0.215 on the preregistered subset and
−0.151 on the 3.0 A subset. The forest's own predictions, shuffled inside each type and
test fold so that they carry no information about single complexes, give −0.061 [5th to
95th percentile −0.105, −0.018] on the preregistered subset and −0.028 [−0.065, +0.008] on
the 3.0 A subset. Those, not zero, are where an uninformative forest lands.

What this changes.

- The primary run's endpoint of −0.066 is the uninformative value. The null is, if
  anything, better supported than before; the minus sign carries no meaning, and earlier
  remarks in the README on the endpoint having "turned negative" described this side effect.
- The test of `DECISION 6a` was stricter than intended, by about 0.06 and 0.03. The power
  figures of section 5.7 assumed a statistic centred on zero under the null, so the
  detectable effects quoted from them (rho 0.17 to 0.19, and 0.13 to 0.14 on the larger
  subset) are too small by roughly those amounts. By that rough reckoning "a null with power
  behind it" is still fair for effects of about rho 0.25 and above, and was too confident
  for weaker ones. The power was not recomputed for the shifted null.
- On the 3.0 A subset the endpoint, +0.007, lies at the upper edge of the shuffled range
  (5.7% of shuffles reach it), and the rank correlation inside type and test fold, +0.038,
  is reached by 5.0% of them. This is not a positive result under any rule fixed in
  advance, the shuffles ignore clusters and so are too narrow, and the subset is the
  sensitivity one. But the statement that the two subsets "read the same way" is weaker
  than it was: one sits at the centre of its null and the other at its edge.
- The loop-fraction run is below every shuffle, and −0.105 inside folds, so its negative
  sign is partly real: that forest orders the complexes of a fold slightly worse than
  chance. No explanation is offered and none was tested.

What it does not change: the rule, the verdicts under the rule, the secondary R^2 (a
squared error, which pooling does not bias in this way), or section 6.2's verdict, which
is read from permutation importance. The same side effect is why section 3.6's
correlations moved when a constant per fold was subtracted (the entry on ranking above),
which was noticed there and not connected to Part C. The honest repair would be an endpoint
computed inside folds and fixed in advance; choosing one now, with both versions in view,
would be the kind of change the preregistration exists to prevent, so the two are reported
side by side instead.

### Three X-ray structures were left out of Part C's subsets until 2026-12-22

**measured; fixed, with the earlier figures kept here.** The subset of `DECISION 3` keeps
X-ray structures. The hold-out table has no structure method for three antibody-antigen
complexes (3L5Y, 3RVV, 3RVW), whose entries the source lacks, and the subset filter in
`scripts/part_c_error_model.py` and `scripts/part_c_power.py` read a blank as "not X-ray".
Their headers say X-RAY DIFFRACTION. So the preregistered subset was 219 complexes instead
of 221 (3L5Y, at 2.8 A, belongs only to the 3.0 A subset, which was 376 instead of 379).
It was found by an external check of the repository, not by this project.

The fix is in `scripts/build_holdout.py`, which now reads the method from the structure
file's EXPDTA record when the source leaves it blank; the filters of Part C are unchanged.
Three cells of `results/holdout.csv` and of `results/holdout_as_deposited.csv` changed, and
Part C was rerun (`scripts/part_c_error_model.py`, `scripts/part_c_ten_features.py`). The
cluster counts did not move (186 and 320), because the added complexes fall into clusters
that were already in the subsets. Endpoint, preregistered subset: −0.086 became −0.066
(5th percentile −0.196 became −0.176); loop-fraction check: −0.178 became −0.157; 3.0 A
subset: −0.007 became +0.007 (5th percentile −0.100 became −0.086). Section 6.2 is not
supported in any of them, as before. The one reading that changed is in the ten-feature
run, where contact density's importance now clears zero by a hair; the eight-feature
reading does not depend on it. The preregistration's power figures were computed on the
219 and quote it (section 5.7); they are left as written, and the detectable effects
printed by `scripts/part_c_power.py` for 221 are the same to two decimals (0.17, 0.19).

### The two resolution subsets of Part C no longer disagree, and the disagreement was never robust

**measured.** Both preregistered subsets now give the same reading. The primary subset
(X-ray, 2.5 A or better, 221 complexes in 186 clusters) gives an endpoint of −0.066 with a
5th percentile of −0.176. The sensitivity subset of `DECISION 3` (3.0 A, 379 complexes in
320 clusters) gives +0.007 with a 5th percentile of −0.086. Neither is positive, so there
is nothing left to reconcile, and the question of what to do when they disagree — which
the preregistration never answered — does not have to be answered.

**It is worth recording how the disagreement went away, because it says something about
how little it weighed.** Until 2026-12-10 this entry described a real disagreement: the
primary subset gave +0.052 with a 5th percentile of −0.061, and the sensitivity subset
gave +0.100 with a 5th percentile of **+0.0007** — positive by the preregistered rule, by
seven ten-thousandths. That margin did not survive `DECISION 20`. Rescoring the hold-out
on structures PRODIGY no longer truncates changed the predictions, and so the errors the
model is fitted to; the sensitivity subset's 5th percentile fell from +0.0007 to −0.100
and the verdict with it. Nothing was tuned and nothing was chosen: the only change was
the fix to a defect in the tool being audited, made for reasons that had nothing to do
with this entry.

The previous version of this entry predicted this in as many words. It observed that the
margin had already fallen from +0.018 to +0.0007 when `DECISION 14a` repaired the
grouping, and that "had the margin gone the other way by as little as it moved, this entry
would have described no disagreement at all, which is itself a measure of how much weight
the verdict on that subset can carry." It then moved by more than that, in the other
direction, for a third independent reason.

Three of the four reasons the old entry gave for discounting the disagreement still stand
on their own terms, and are the reason this is not a loss. The larger subset has 1.7 times
the complexes, so sample size was always a candidate explanation. Its R^2 is still about
zero (−0.030, interval [−0.110, +0.041]), so even where the rank correlation had looked
positive the model predicted no better than per-type means. And the extra complexes are
exactly the lower-resolution ones whose B-factors section 5.4 argued carry the least
information, so the subset where the mobility feature should work worst was the one where
the endpoint had looked better — which is now simply no longer the case.

The practical consequence is that `DECISION 3`'s sensitivity analysis now agrees with the
primary subset instead of cutting against it. That makes Part C's negative result cleaner
than it was, and the cleanliness is not something this project went looking for.

### Excluding by PDB code leaves the same complexes in the hold-out

**measured; removed.** The benchmark is excluded by PDB code, but the pool
holds other structures of the same protein pairs, mostly point mutants. Matching sequences
on both sides, 44 of the 429 hold-out complexes match one of the 81 training complexes at
90% identity or more, and 50 match some entry of the full 144-entry benchmark; among the 78
primary complexes the figures are 24 and 30. 3SGB alone, a protease with turkey
ovomucoid, has 16 variants in the hold-out. `DECISION 14` removes all 50, which after
`DECISION 1c` leaves 277 antibody-antigen, 54 TCR-pMHC and 48 primary, 379 in all. `scripts/check_sequence_overlap.py` applies
it and lists the 50 in `results/benchmark_near_copies.csv`.

What remains after that filter:

- For antibodies the rule probably removes too much: identity is taken over the whole Fab
  chain, constant domain and framework included, so the five anti-VEGF antibodies matched
  to 1BJ1 at 92-93% may be different antibodies rather than variants of it.
- Homologues below 90% stay in, by design. The closest are three primary complexes with the
  same BPTI as 2TGP and another trypsin (72-74%), and antibodies against an antigen of the
  benchmark (1YQV, 2I26, 3P9W, 5W06). The check says nothing below 50% identity.
- Near-copies inside the hold-out are not removed but resampled together as clusters. The
  clusters came from the same sequence rule, which could not see a pMHC peptide (under 10
  residues) and treated shared TCR constant domains as identity, so the 23-member TCR-pMHC
  cluster around 1AO7 probably merged different TCRs or peptides. That made intervals
  wider than necessary, not narrower. **Fixed 2026-12-09 by `DECISION 14a`**, which was
  settled on the strength of this entry: the group did merge 19 distinct antigens, and
  under the repaired rule the 54 TCR-pMHC complexes fall into 38 clusters rather than 20,
  the largest holding 4. The removal threshold was left alone, so the hold-out is the same
  379 complexes; `scripts/check_sequence_overlap.py` reproduced `sequence_overlap.csv` and
  `benchmark_near_copies.csv` byte for byte, which is the check that it was.
- The grouping was wrong in one direction until 2026-12-05, after Part A had been reported.
  Identity is divided by the length of the query chain, so a short chain can sit wholly
  inside a longer one and score 95% one way and 75% the other; the script tested each pair
  one way only. Four antibody pairs (3L5X with 3L5Y, 3L5X with 4PS4, 3L5Y with 4PS4, 5JHL
  with 5KVG) were left in separate clusters. Tested both ways, the antibody group has 235
  clusters instead of 238. Part A was rerun: no point estimate moved, and the antibody
  intervals widened by 0.01 to 0.02. The primary and TCR-pMHC groups did not change, so
  neither did the verdict. The README gives the rerun figures.

### What the repaired grouping rule can still get wrong

**measured.** `DECISION 14a` makes a side count as matched only when every one of its
chains is matched, and compares chains down to 5 residues. Both changes cut one way: a
stricter test can only split groups, never merge them, so the risk it carries is the
opposite of the one it fixes — treating genuine near-copies as independent, which makes
intervals too narrow rather than too wide.

What actually moved outside TCR-pMHC was small and checkable. The primary group did not
change at all. Five antibody groups split, each into two, and nothing merged. Reading what
they are, every split is right: in each pair the antigen is the same or closely related
while the antibody is a different one — VRC01 against 45-46M2 on gp120, 2A10G6 against
ZV-67 on Zika envelope, 85RF45.1 against TB31F on Pfs48/45, VRC01 against VRC01c-HuGL2 on
two engineered outer domains, and an unnamed anti-integrin Fab against AL-57. The old rule
joined them because the antigen matched and antibody frameworks are more than 90%
identical, which is the same blindness that produced the TCR-pMHC group, in milder form.

One of the five, 5JHL with 5KVG, had been *joined* on 2026-12-05 by the correction that
made the identity test symmetric. That correction was right about asymmetry and wrong
about this pair; `DECISION 14a` separates them again, for a reason that does not depend on
direction.

Two risks are recorded rather than ruled out. The 5-residue floor could in principle let a
short peptide find a spurious local match inside a long chain and so link two complexes
that differ; that would have shown up as *fewer* groups, and the count rose in every type,
so it did not happen here, but the rule is not proof against it. And the "every chain"
test says nothing about how much of a chain must be shared, so two structures of one
complex that differ by a truncated or tagged chain could now be counted apart. None was
found, and the project's duplicates of that kind were removed by `DECISION 12a` before
grouping ever ran.

### A direction stated in advance for the merged-grouping check was wrong for one figure

`DECISION 14b` reports the TCR-pMHC endpoints a second time with peptide variants merged
into one group, taking the group count from 38 to 28. The decision states a direction in
advance: "merging can only reduce the number of groups, so the intervals can only widen",
and uses it to argue that any conclusion surviving the merge is safe against the objection.

Six of the seven reported intervals did widen, by between 0.1% and 8.8%. One did not: the
interval on Spearman's rho **narrowed**, from [-0.2414, +0.3891] to [-0.2533, +0.3361],
a width of 0.935 of the original.

The stated direction was a heuristic presented as if it were a theorem, and that was a
mistake in the writing, not in the result. Fewer groups does mean fewer independent units
and so, on average, a wider interval; but a cluster bootstrap resamples whole groups, and
merging two groups also changes which combinations of complexes can be drawn at all. For a
rank statistic on 54 complexes with a long tail, that can tighten a percentile as easily
as loosen it. The conclusion `DECISION 14b` was written to protect is unaffected: rho was
not positive under either grouping, and all seven figures kept their reading. But the
argument "it can only widen, therefore survival proves robustness" does not hold in
general, and should not be quoted from this project as though it did.

The error was in the advance statement rather than in any number, so nothing was rerun and
no decision was revised. It is recorded here because the statement is still in
`PREREGISTRATION.md` where it was written, and a reader comparing the two will find the
discrepancy.

### The offset correction needs measured affinities for the class it corrects

**measured.** The check of `DECISION 18` removes 2.92 kcal/mol [+2.07, +3.72] of
TCR-pMHC error, leaving MAE 1.73. The constant that does it is the mean signed error of
complexes **inside the hold-out**, estimated out of fold. So the result is not a
correction a reader can apply to a new class blind; it says that a class whose bias can be
measured on a handful of known complexes can then be de-biased for the rest.

How many is a handful is not established here. Each training fold held between 42 and 48
of the 54 TCR-pMHC complexes, so the figures speak to estimating a constant from roughly
that many, not from five or ten. The spread of the fold constants, −5.29 to −4.25, is the
only evidence on stability, and it comes from folds that overlap heavily and so understates
how much the constant would move between independent samples.

The correction also assumes the bias is one number for the whole class. Nothing here tests
whether it varies within TCR-pMHC — by MHC class, by peptide length, by affinity range —
and with 38 clusters there is not enough to look without inviting the subgroup fishing the
preregistration exists to prevent.

### The corrected PRODIGY does not beat the class average

**measured; post hoc, 2026-12-26.** `DECISION 18` compared the corrected PRODIGY with the
uncorrected one and with nothing else. That left out the comparison that matters. The
correction is handed measured affinities of the class, and anything handed the same
affinities can simply predict their average. The check of 2026-12-26 computed that
control; `scripts/part_a_class_baseline.py` reproduces it on the folds, seeds and
bootstrap of `DECISION 18`.

On TCR-pMHC the corrected PRODIGY has an MAE of 1.73 kcal/mol, the class mean 1.25 and the
class median 1.18; the class mean is closer by 0.48 [0.13, 0.80]. On antibody-antigen it is
1.95 against 1.50, closer by 0.45 [0.23, 0.65]. On the primary group 2.32 against 2.18, and
the interval includes zero. With one cluster left out at a time the TCR-pMHC figures are
1.73, 1.23 and 1.17.

So the result of section 3.6 is a calibration result and no more. It does not show that
PRODIGY's reading of the structure adds anything for these two classes once the level of
the class is known, and on this evidence it subtracts. This follows from Part A: where the
correlation is near zero, the spread of the predictions is noise, and a constant has none.

What this control does not show. It was chosen and run after every result was known, with
the numbers in view, and it is not a preregistered test. Its interval
holds every prediction fixed. The class average needs measured complexes of the class just
as the correction does, so it is no more usable on a class with none. And it says nothing
about structure-based methods in general, only about this one. The merged grouping of
`DECISION 14b` was not rerun for it by a script in this repository.

### What the offset check cannot claim about ranking

**measured.** `DECISION 18` recorded in advance that a constant leaves Pearson R and
Spearman rho unchanged, so no version of this correction can make PRODIGY order complexes
better. The run bears that out in the only direction that matters: on TCR-pMHC R went from
+0.081 to +0.036 and rho from +0.057 to +0.017, both down.

Those two numbers moved at all only because cross-validation gives each fold its own
constant, which makes the pooled corrected predictions a piecewise shift rather than a
single one. That was not foreseen when `DECISION 18` was written — the decision says "a
constant, and any affine map", which is true of one constant and not of five times five of
them. The script's docstring records the gap, the printed output shows both figures so the
size of the movement is visible, and the decision itself was left as written rather than
edited after the fact.

The practical consequence is that a corrected prediction is useful as an estimate of how
strongly a complex binds, and no more useful than before for choosing which of two
complexes binds more strongly. The README says so where it reports the result.

### The mechanism check is only partly free of the model it explains

**measured.** `DECISION 19` was designed around one hazard: PRODIGY's prediction is a
linear function of its contact counts, so regressing its error on contacts would
rediscover the model's own equation. The design avoids that by putting measured quantities
on both axes, and `dg_pred` enters the script in one place only, as the denominator of the
fraction.

A second hazard survives, and the figure of 89% should be read with it in view. The line is
fitted on the same 81 complexes PRODIGY was fitted on, against the same contact counts, so
it is a one-term version of the model. Were PRODIGY exactly that line, the fraction would
come out at 100% by construction rather than by discovery. It is not exactly that line — it
carries four contact classes by polarity and two NIS fractions — but the two are not
independent either.

What survives the objection is the measurement underneath, which needs no model at all:
**TCR-pMHC complexes bind about 4.1 kcal/mol [3.38, 4.93] more weakly than training-set
complexes with the same number of interface contacts.** That is a statement about
experiments and structures. The inference to PRODIGY's error needs only the further fact
that the model is driven by interface size, which is true of it by construction.

What the 89% adds beyond that measurement is narrower than it looks: that the rest of the
model, four contact classes by polarity and two NIS fractions, does not rescue it. The README states the result in those terms, and not as a
decomposition of PRODIGY's equation.

**Added 2026-12-26, post hoc.** A third hazard was missed, and the README's wording fell
into it: until this date it said that interface size "accounts for 89%" of the offset. The
line has an intercept. Of the 4.11 kcal/mol it predicts, 2.88 [2.13, 3.68] is the plain
difference in mean measured dG between the TCR-pMHC group and the training set, which a
line with no slope at all would give, and which is 63% [48%, 79%] of PRODIGY's offset. Only
the other 1.23 [0.71, 1.87] comes from the contact counts, through TCR-pMHC interfaces
being larger than the training set's average (84 contacts against 68). The check of 2026-12-26
found this; the split is now the last block of `scripts/part_a_mechanism.py`. The
measurement in bold above is unaffected, because it is about complexes of the same size.
The phrase "interface size accounts for" has been taken out of the README, and the one
occurrence in the next entry of this file is corrected.

Three smaller things are not established. That the relationship *causes* the error: a
matching figure is consistent with the mechanism and does not prove it. That a line is the
right shape: no curvature was tested, and with contacts spanning 57 to 115 in this group a
mild curve would be hard to see. And that the two sets are measured alike: the training
affinities and the hold-out's come from different methods, temperatures and eras, which
Part A step 2 limits for the contacts, having reproduced all 81 exactly, but not for the
affinities.

### Shape complementarity is a rival mechanism this project cannot separate

**anticipated.** Section 3.7 shows that TCR-pMHC complexes bind weakly for their interface
size, and section 6.2's prediction blamed entropy. The structural immunology literature
offers a third candidate that neither Part C nor section 3.7 can rule out: poor shape
complementarity. Armstrong, Piepenbrink and Baker (2008, *Biochem J* 415:183,
doi 10.1042/BJ20080850) write that TCR-pMHC interfaces "do not have hallmarks of
high-affinity complexes: the interfaces tend to be relatively flat, with poor packing,
suboptimal surface complementarity and buried water molecules".

Shape complementarity is a structural property PRODIGY does not use, and neither FS1 nor
FS2 contains it, so a model built on either cannot tell it apart from the mobility proxies
section 5.3 does test. Adding an Sc term would be a different project and a fourth feature
set, which `CLAUDE.md` forbids. What can be said is that these complexes bind about 4.1
kcal/mol more weakly than training-set complexes of the same interface size (corrected
2026-12-26; this sentence said that interface size accounts for most of the offset), and
that whatever makes these interfaces weak for their size — entropy, poor
packing, buried water, or several at once — is not resolved here.

### The entropy hypothesis was already contested in the primary literature

**measured.** Part C's null on both structural proxies, and the measured-entropy check of
`DECISION 17`, came out against section 6.2's prediction. That is consistent with the
calorimetry literature on this class, which the preregistration did not cite because it was
not found until 2026-12-09.

Armstrong KM, Insaidoo FK, Baker BM (2008), *J Mol Recognit* 21:275-287,
doi 10.1002/jmr.896, state that "numerous other TCR binding reactions have been shown to be
entropically favorable, conclusively demonstrating that unfavorable binding entropies are
not a signature of TCR recognition of pMHC", and that "the notion that TCR-pMHC
interactions should have an enthalpic/entropic 'signature' is too much of a
generalization". They also report that binding enthalpies are not well predicted from
buried polar and apolar surface area, and that across the available data the enthalpy
spans 40 kcal/mol while the free energy spans only 3.

Two consequences. The project's null is better supported than it looked: it agrees with
direct calorimetry rather than contradicting it. And the narrow free-energy span is a
warning for Part A — a class whose measured affinities vary little gives any correlation
little room, which is why the README reports the correlation expected from spread alone
beside the measured one.

The older sources behind the entropy story, Willcox et al. (1999, *Immunity* 10:357) and
Boniface et al. (1999, *PNAS* 96:11446), rest on one or two systems each and are
superseded on the general point by Armstrong 2008. Neither was read beyond its abstract.

### Curation errors in an upstream source

**measured.** *Verified 2026-12-09; this entry was marked unverified until then.* Gans JD,
Miller JE, Sokullu E, Velappan N, Jha RK (2025), *Database* 2025:baaf061,
doi 10.1093/database/baaf061, examined the PDBbind protein-protein records whose primary
publications are in PubMed Central Open Access and report that **about 19%** carry KD
values their primary publications do not support. Correcting them raised the Pearson
correlation of a random forest on that data by roughly 8 percentage points, so the errors
are not cosmetic.

PPB-Affinity draws on PDBbind v2020, so if the figure holds it propagates. In this
project's candidate pool no PDBbind-sourced row survives the requirement of a recorded
measurement method, which happens to exclude them, but that is a coincidence of filtering
rather than a correction.

### Two curation errors in the affinity source, found while reading its papers

**measured.** Reading the affinity papers of the 50 ITC complexes for `DECISION 17` turned
up two errors in PPB-Affinity that this project inherited.

6DDM, 6DDR and 6DDV are recorded as measured by isothermal titration calorimetry. Their
cited paper measured binding kinetics by surface plasmon resonance on a Biacore T200 and
reports no calorimetry at all. The three were kept in the analysis set, because the
measurement method enters this project only through `DECISION 1`'s reliability filter,
which admits both methods; but any count of ITC complexes here is three too high, and the
same mislabel will affect anyone who filters that dataset by method.

3WIH's affinity looks like a misprint in the *paper*, not in the database. Its Table V
gives K_d = 19 nM beside a K_a and a dG that correspond to about 1.9 nM, a difference of
roughly 1.35 kcal/mol in dG. The recorded dG_exp used throughout this project comes from
the 19 nM, so if the misprint is in K_d then 3WIH's contribution to Part A, Part B and the
stratification is wrong by that amount. One complex out of 379 cannot move any reported
figure appreciably, and the value was left as recorded rather than corrected on a reading
of a table, which would be a change to the data made after the results were known.
`DECISION 17a` excludes 3WIH from the measured-entropy endpoint for the same reason and
keeps it in that check's sensitivity run.

---

### The renumbered structures disagree with their own header records

`DECISION 20` renumbers the hold-out structures so that PRODIGY stops deleting residues
that carry an insertion code. The coordinate records are renumbered, and so are the MODRES
and SEQADV records that name a residue which has coordinates. Every other header record
that names a residue by number is left exactly as deposited: HELIX, SHEET, SITE, SSBOND,
LINK, CISPEP and DBREF. In a rewritten file those records therefore point at residue
numbers that no longer exist, or worse, at numbers that now belong to a different residue.

PRODIGY reads none of them. Three scripts in this project do, and each is handled
differently:

- `measure_modified_residue_bias.py` reads MODRES, which is rewritten and which across the
  hold-out never names an unresolved residue, so it reads the renumbered files;
- `crystal_substitutions.py` reads SEQADV, of which 2586 records name a residue the crystal
  never resolved and 897 carry a number that after renumbering belongs to some other
  residue, so it reads the deposited files and says so in its own docstring;
- `fs2_features.py` reads HELIX and SHEET, for `loop_fraction`. The records are left as
  deposited, so each interface residue is translated back to the label it was deposited
  under, through the map `renumber_structures.py` writes beside the renumbered structures.

**This entry claimed the wrong thing for one day.** Written on 2026-12-09, it said the
inconsistency was "harmless for everything in this project today" and that the "two
scripts that do read header records were checked one at a time". There were three.
`fs2_features.py` was missed, and from `DECISION 20` until 2026-12-10 it compared
renumbered residue numbers against deposited HELIX and SHEET ranges. `loop_fraction` was
wrong for 114 of the 379 hold-out complexes, by up to 0.44 with a mean change near zero,
which is to say it was replaced by noise rather than shifted. Nothing else moved:
`b_ratio`, `hbonds`, `salt_bridges`, `resolution` and `interface_residues` were identical
for all 379, and the training set was untouched, because the interface itself never
changed and `loop_fraction` was the only feature that looked a residue up by number.

Everything computed from that feature was affected: the FS2 rows of Part B, which include
`loop_fraction`, and the Part C run that measures mobility as `loop_fraction`
(section 5.3). The Part C primary run and the 3.0 A sensitivity subset measure mobility as
`b_ratio` and were not. Both affected parts were rerun once the translation was in place.
The fix was verified by rerunning `fs2_features.py` alone: it reproduces the table
committed before `DECISION 20` byte for byte, which is the right answer, since that table
was computed when the two numberings still agreed.

Any script added later that reads a header record must either read `data/structures/holdout`,
the deposited copy, or translate the residue through `renumbering_map.csv`. Nothing in the
code enforces this; it is a convention held up by comments and by this entry, and it has
already failed once. The fix that would enforce it is to remap every record type, which was
judged more surface area than the question justifies.

Neither problem was found by reading the code. The first was caught by a check already in
place: on the deposited files `measure_modified_residue_bias.py` recomputed dG = 10.509 for
2J4W while the build had recorded 11.6, and refused to continue. The second was caught by
comparing every column of the rerun against the committed table and asking why one of them
had moved.

## Findings that are weaker than they first appear

### Non-cognate complexes

**measured, in-sample only.** All 8 non-cognate complexes in the training set are
predicted to bind more strongly than measured, with a mean signed error +1.97 kcal/mol
above the rest, bootstrap 95% CI [+0.93, +3.17]. The exact two-sided sign test gives
p = 0.0078.

*Rewritten 2026-12-05 (`DECISION 8a`).* The class is defined in its source. Kastritis et
al. 2011, Table II, lists nine pairs of closely related complexes and labels the more
affine member of each pair cognate; NC is the less affine member. All eight NC complexes
in the training set are such members, and for six of them the stronger partner is in the
training set too. The members of a pair form complexes of similar geometry, so PRODIGY
predicts similar values for both, and the weaker member is overpredicted while the stronger
is underpredicted: 1EMV, for instance, is measured at 18.6 kcal/mol and predicted at 11.0,
its noncognate partner 2WPT at 10.7 and 11.9 (`scripts/resample_training_fit.py`).

So the finding is largely a consequence of how the class is chosen, and says little about
non-natural partners as such. It was first recorded as a hypothesis for the hold-out. That
test is withdrawn: no rule that ignores the measured affinity reproduces the class, and one
that uses it would guarantee the result. An earlier version of this section said the
class could not be read off a structure's title; that was true, and the reason is that it
is defined by affinity, which had not been checked in the source.

The table was read from the paper's text on PubMed Central (PMC3064828) and checked
against the typeset article, where Table II is on page 485.

### The antibody subgroup in the training set

**measured.** That subgroup is 12 complexes by functional class (A and AB), below the
15-complex floor this project applies to strata. By RCSB titles there are 14: 1MLC and 2VIS,
filed as NC, are antibody-antigen complexes as well. Its correlation is 0.360 with a bootstrap CI of [-0.33, 0.77], which
supports no claim at all and is used nowhere. Only the statement about spread is used,
because spread is estimated far more stably at that sample size than association is.

### The measured-entropy check is thinner than DECISION 17 expected

**measured.** `DECISION 17` was settled on counts, before any enthalpy was read, and it
recorded that both remaining complex types would stay above the 15-cluster floor of
`DECISION 9`: 49 complexes in 42 clusters, 29 antibody-antigen and 20 primary. Extraction
removed more than that arithmetic allowed for. What reaches the endpoint is 32 complexes in
30 clusters: 19 antibody-antigen in 17 clusters and **13 primary in 13 clusters**, which is
below the floor.

The floor is not formally breached, because the check reports one pooled partial
correlation and never analyses a type on its own; the types enter only through ranking
within type. But the statement in `DECISION 17` that both types would stay above 15 is no
longer true of the set that was actually analysed, and the pooled figure now leans on 19
antibody complexes in 17 clusters.

The stopping threshold of 25 complexes was cleared with 32, so the check was run rather
than abandoned. At that size only an effect above rho 0.46 to 0.48 is detectable with 80%
power, which is a weaker test than the 0.37 to 0.40 `DECISION 17` quoted from its 49-complex
count. The README gives the figures that apply to the set analysed, not the ones in the
decision.

### The antibody result is new as a number, not as a direction

**measured.** Guest et al. 2021 correlated 20 scoring functions and interface descriptors
against measured dG on 51 antibody-antigen complexes. The best reached r = 0.46 and
interface size only 0.17, so the general claim that structure-based predictors rank this
class poorly was published five years before this project. PRODIGY is named in their
Methods among the tools run but appears in neither Figure 8, nor Table S8, nor the text, so
the specific figure for PRODIGY seems not to have been published; the reason for its
absence is not stated by them and is not inferred here.

Two things follow. The hold-out figure of R = 0.03 [−0.13, +0.19] on 277 complexes should
be presented as filling in a number, on a set five times larger and with the training
overlap removed, not as a discovery that the class is hard. And the comparison with their
table is loose: 51 complexes against 277, a different spread of dG, Pearson against
Pearson but on different selections, and no cluster structure in their intervals. 19 of the
42 complexes with affinities in their published table are in this project's analysis set,
and none of the 42 is in PRODIGY's training set, so the two measurements are at least both
out of sample.

No published evaluation of **PRODIGY** on TCR-pMHC complexes was found, and the original
paper contains no TCR-pMHC complex and no statement restricting the model's use by class.
The TCR-pMHC result therefore has the fewest clusters supporting it, 38. That count was 20
when this entry was written; `DECISION 14a` repaired the grouping rule and the figures
above are the rerun ones.

*Corrected 2026-12-09.* This entry, and the README, previously said that no evaluation of
**any** contact-based dG predictor on TCR-pMHC had been found. That was wrong, and the
claim is now narrower. Two papers put structure-based functions to this class:

- Pierce BG, Weng Z (2013), *Protein Sci* 22:35-46, doi 10.1002/pro.2181. Rosetta, ZAFFI,
  ZRANK and the ACE potential on 22 TCR-pMHC complexes, correlations 0.73 to 0.79. Read in
  the primary source, the figure plots *scores* against measured affinity with a best-fit
  line per function, so what is measured is ordering after calibration on the same
  complexes; an offset cannot survive that fit, and no kcal/mol error is given. Five of
  the 22 are engineered high-affinity mutants.
- Borrman TM et al. (2017), *Proteins* 85:908-916, doi 10.1002/prot.25260. States that
  "no correlation was found between experimental and predicted dGs ... using the Rosetta
  modeling software's standard scoring function", then fits eight Rosetta terms on
  TCR-pMHC data, reaching r = 0.65 by leave-one-out and r = 0.45, RMSE 1.52 kcal/mol when
  whole complexes are held out.

So "an off-the-shelf function fails on this class" is published, qualitatively, in one
sentence of the ATLAS paper. What is not published is the size and sign of that failure in
kcal/mol for a general-purpose predictor used as intended — which neither a fitted line nor
a model trained on the class can show. That is the claim this project makes, and it is
smaller than the one it replaced.

Borrman et al.'s fall from 0.65 to 0.45 on holding out whole complexes is also a published
precedent for the leakage effect Part A measures, which the README now cites.

### The secondary comparison on the excluded methods could not be carried out

**measured; a consequence of the preregistered floor.** `DECISION 1` pre-specifies, besides
the primary hold-out, a secondary set of complexes measured by the methods the authors
excluded, "analysed separately, to test whether the exclusion was justified" and "reported
whatever it shows". It was not assembled with the rest of the project, because the decision
did not say what to compare or how to cut the set. That was settled on 15 December 2026
(dated addition to `DECISION 1`), after every other result and before any complex of the set
was scored, and `scripts/build_secondary_set.py` then built it. No excluded group reaches
the floor of 15 clusters: inhibition assays 12 complexes in 9 clusters, fluorescence 8 in 8,
radioactivity 3, ELISA 2. By the rule fixed in advance none was scored, and no prediction
for any of them exists. The README therefore cannot say whether the authors' exclusion
was justified.

Two features of how the floor came out are worth stating. Most of the loss is the
benchmark sequence filter of `DECISION 14`: 24 of the 36 inhibition-assay complexes match a
benchmark complex on both sides at 90% and are removed, as they must be for the primary set.
Whether the group would have reached the floor without that filter was not computed, and
the filter is not relaxed to find out. And the comparator, the existing analysis set restricted to
SKEMPI codes with only reliable rows, is 97 complexes in 80 clusters, three fewer codes than
the 100 with a SKEMPI row, because their rows mix methods.

### Power of the secondary method comparison

**measured.** Within SKEMPI, before any resolution threshold, the method groups at or
above the floor are SPR 127, ITC 51, IASP 36, SP 24 and FL 15. At the hold-out's own
threshold of 3.0 A they are SPR 103, ITC 41, IASP 36, SP 21 and FL 11, still before the
structural filters, which can only lower them. So fluorescence, the group the comparison
most wants to reach, is already below the floor on SKEMPI's own code. `DECISION 1b` adds
one fluorescence complex (3F1S), and 7 complexes whose papers are still unread could add
more, so whether it reaches 15 was not settled when this was measured; the build above settled
it (8 complexes in 8 clusters, below the floor), and the floor was not relaxed to let it
through. At n = 15 the 95% confidence interval on a correlation runs about +/- 0.5
around zero. The comparison can detect a large difference between methods and nothing
finer.

### The constant being no worse than PRODIGY rests on two complexes

**measured; made after the results were known.** On the 48 primary complexes the constant
(the training mean, −10.10) has an MAE of 2.21 against PRODIGY's 2.26, which is the basis of
the README's statement that the constant is no worse. Two complexes carry it. 3VR6 and
3SF4 have 217 and 178 interface contacts; the training set stops at 136, so PRODIGY
extrapolates on both. They are also its two largest errors in this group, 8.00 and 5.45
kcal/mol. On the other 46 PRODIGY's MAE is 2.07 and the constant's 2.23, so the order
reverses.

This is a check made after the results, not a reason to remove either complex: the
preregistration fixes the 48, and dropping the two that hurt PRODIGY most would be
exactly the choice it excludes. It means only that "no worse than the constant" is a
statement about these 48 and not about PRODIGY in general.

Until 2026-12-26 no script regenerated the figures of this entry; they had been computed by
hand from the tables. `scripts/part_b_influence.py` now does, and selects the two complexes
by a rule about features (contact count outside the training range) and not by their error.

### The forest's lead over PRODIGY rests on the same two complexes

**measured; post hoc, 2026-12-26.** The previous entry looked at the constant only. The
check of 2026-12-26 asked the same of the random forest, and the answer is the same. On FS1 the
forest's MAE is 0.357 kcal/mol below PRODIGY's on all 48 (difference −0.357, 95% interval
[−0.793, +0.039]); on the 46 inside the training range of contacts it is 0.125 below
(−0.125 [−0.391, +0.174]), so 66% of the lead comes from 3VR6 and 3SF4. Gradient
boosting's difference goes from −0.201 [−0.637, +0.168] to +0.031 [−0.198, +0.292]. On FS2
the forest goes from −0.398 [−0.860, +0.017] to −0.150 [−0.433, +0.159] and boosting from
−0.346 [−0.831, +0.063] to −0.089 [−0.378, +0.199]. Leaving out any one cluster, the
forest's lead on FS1 stays between 0.210 and 0.403. The forest is closer than PRODIGY on 26
of the 48 complexes, a share of 0.54 [0.39, 0.68].

The intervals are 95%, from the head-to-head's cluster bootstrap with every prediction
held fixed; on the 46, the clusters of those 46 are resampled. The first version of the
script, written the same day, gave none. All of them include zero, on the 48 and on the 46
alike, so neither the lead nor its shrinking is established: both describe these 48
complexes. The 66% is a ratio whose denominator has an interval that includes zero and so
has no usable interval of its own. The part of the forest's difference that the two
complexes contribute, −0.237, has the interval [−0.639, 0.000]; its upper end is exactly
zero because about one resample in eight contains neither complex.

The README's reading of Part B does not change in its verdict, which was "unclear" and
stays so. It changes in what the point estimate should be taken to suggest. The forest's
lower MAE is mostly a statement about two complexes with interfaces larger than any in the
training set, where a tree predicts a value from inside its training range and a linear
model extrapolates. On complexes inside the range the difference is half the threshold of
`DECISION 5`. As with the constant, this is not a reason to remove either complex, and it
was looked for only after the results were known.

### Power of the head-to-head

**anticipated.** On the 48 primary complexes `DECISION 1c` leaves, worth 35 to 48
independent ones, the 98.3% interval that `DECISION 5a` reads test 2 from is expected to be
+/- 0.17 to 0.23 kcal/mol on the difference in MAE against PRODIGY for ridge, 0.36 to 0.43
for the random forest and 0.43 to 0.51 for gradient boosting
(`scripts/head_to_head_power.py`). Against the 0.25 threshold of `DECISION 5`, the forest
and boosting can be told from PRODIGY only if the difference is large, roughly 0.5 to 0.7,
and cannot be shown to be practically the same; ridge needs about 0.23 to 0.31. *Updated
2026-12-05:* this paragraph had kept the 95% figures after `DECISION 5a` widened the
intervals. The estimate takes the spread from the
training set and from simple stand-in models, and new complexes may be noisier.

*Measured 2026-12-06 (`scripts/part_b_head_to_head.py`):* the run's 98.3% intervals came
out at +/- 0.12 kcal/mol for ridge, 0.51 for the random forest and 0.49 for gradient
boosting. Ridge's is narrower than anticipated, boosting's is as anticipated, and the
forest's is wider. Scaled from these widths, a difference would be detected with 80% power
at about 0.16 kcal/mol for ridge and 0.66 to 0.69 for the forest and boosting. The forest's
difference of −0.36 kcal/mol is below that, so its verdict of "unclear" reflects too little
data rather than evidence that the forest and PRODIGY are equal.

*Measured 2026-12-06, FS2 (exploratory):* the 98.3% intervals came out at +/- 0.16 kcal/mol
for ridge, 0.54 for the random forest and 0.55 for gradient boosting, about as wide as on
FS1. The forest's −0.40 and boosting's −0.35 kcal/mol are again below what these widths
could detect, so their "unclear" verdicts say the same thing.

### Part B rests on simplifications fixed in advance

**anticipated.** `DECISION 16` fixed how Part B is run before any model was trained, and
accepted these simplifications to keep it simple and explainable:

- **The hold-out intervals hold each fitted model fixed.** The bootstrap resamples hold-out
  clusters, not the training set, so a model that would have come out differently on
  another draw of 81 complexes, or with another seed, is not reflected in the interval.
  The nested cross-validation on the 81 shows how much the procedure varies there, but
  only as context.
- **Interface mobility is used at resolutions where B-factors say little.** FS2 uses the
  B-factor ratio on every structure, up to 3.3 A in the training set and 3.0 A in the
  hold-out, where `DECISION 3` trusts B only to 2.5 A. At poor resolution the ratio drifts
  toward 1, which hides mobility rather than inventing it, and resolution sits beside it
  in FS2; a null result for mobility in Part B is weaker evidence than one in Part C.
  Atoms with occupancy 0, placed in the model but not observed, are left out of the ratio
  (`DECISION 16`, amended 2026-12-06). *Measured:* they occur in 15 of the 81 training
  complexes and 24 of the 379 in the hold-out, and where a file gives them B = 0 they
  matter: in 1FC2 counting them would move the ratio from 0.92 to 1.06. Atoms that were
  observed but poorly are kept, and nothing corrects for them.
- **Hydrogen bonds are counted by distance alone.** Any nitrogen or oxygen within 3.5 A of
  one on the other side counts, with no angle, because crystal structures rarely carry
  hydrogens. Some counted pairs, two backbone oxygens for instance, are not hydrogen bonds.
- **Secondary structure comes from the PDB files' own HELIX and SHEET records.** They are
  written by depositors and wwPDB annotation rather than by one program with one setting,
  and whether they are assigned uniformly across entries of different ages has not been
  checked (**unverified**).
- **Gradient boosting was tuned to the edge of its grid.** *Measured 2026-12-06.* On FS1
  it chose 100 trees, the smallest number in the grid of `DECISION 16`, and on FS2 it chose
  100 trees at depth 1, the lowest value of both settings. Fewer trees, or a smaller
  learning rate, might have scored better in cross-validation; on FS2 a model simpler than
  any in the grid might have. The grid was not widened after the fact,
  because `DECISION 16` fixed it in advance and the hold-out has since been scored. The
  boosting result is the result for this grid; a boosting model tuned beyond it might do
  better or worse on the hold-out.

### The learning curve shows less spread than it should, and stops at 81

*Measured 2026-12-07, rescored for `DECISION 20` on 2026-12-11
(`scripts/part_b_learning_curve.py`).* The curve is exploratory, and three things limit
what it can show:

- **Its subsets are not independent.** All of them are drawn from the same 81 complexes.
  Two random subsets of 60 share about 44 complexes on average (60 x 60 / 81), and two of
  40 share about 20, so the spread over subsets at 60, and to a lesser degree at 40,
  understates how much models trained on truly new sets of that size would vary. The
  flatness of the curve from 40 to 81 is partly built in: the larger the subsets, the more
  alike they are.
- **It has no interval over the hold-out.** As `DECISION 16`, point 4, fixed in advance,
  the spread shown is over training subsets only; every point is scored on the same 48
  complexes, whose own sampling error, about +/- 0.5 kcal/mol in MAE in the head-to-head,
  is not drawn.
- **It cannot extrapolate.** A flat curve up to 81 says that more of the same kind of data
  does not help within this range. It does not say what several hundred complexes, or
  complexes of other kinds, would do.

In three of the 427 fits, all of them the random forest on 20 complexes (subset 2 on FS1
and FS2, subset 7 on FS2), cross-validation chose `min_samples_leaf` 10. With 20 complexes
no tree can then split, every tree has depth 0, and the forest predicts about the
subset's mean for all 48 complexes, so R is undefined. Re-tuning the two subsets confirmed
it, on the run of 2026-12-07. Their MAE is kept; their R is missing from
`results/learning_curve.csv`, so the forest's median R at 20 is over 19 subsets on FS1 and
18 on FS2, and the figure omits these points.

Four fits are degenerate in this way, not three: subsets 2 and 7, each on both feature
sets. The fourth reports an R of about 0 rather than a missing one, and which of the four
that is depends on floating-point crumbs in the standard deviation of a constant vector.
It moved when the curve was rescored: before, subset 2 on FS1 reported -1.5e-16 and subset
7 on FS1 was undefined; after, subset 7 on FS1 reports +1.5e-16 and subset 2 on FS1 is
undefined. The counts above are unaffected. The MAE of these fits is identical across both
runs to six decimals, 2.246020 for subset 2 and 2.208532 for subset 7, because a forest
that predicts its training subset's mean does not depend on the hold-out features that the
renumbering changed.

### Stopped-flow cannot be matched

**measured.** 8 of the 81 training complexes were measured by stopped-flow. SKEMPI codes
stopped-flow as SFFL or SFSP, after Geng et al. 2016, but neither code occurs anywhere in
PPB-Affinity, so no hold-out complex can be identified as stopped-flow. The primary set is
therefore SPR, ITC and spectroscopy only: its measurement composition matches the training
set's in kind but not in proportion. Where SKEMPI's stopped-flow rows went has not been
traced.

---

## About the published baseline this project audits

### The headline 0.73 is an in-sample fit

**measured.** R = 0.737 on the 81 training complexes is a fit, with feature selection
performed on the same data by AIC stepwise regression. Honest resampling on those same 81
gives 0.654 by leave-one-out and 0.636 by repeated 4-fold.

So roughly 0.08 to 0.10 of any drop measured on a hold-out is optimism rather than failure
to generalize, and the comparison in the README is made against the resampled figure, not
against 0.737.

**Corrected 2026-12-26: the authors had reported this themselves, and this project did not
say so.** Supplementary file 3 of Vangone and Bonvin 2015 (doi 10.7554/eLife.07454.014)
gives a fourfold cross-validation of the final model, repeated ten times: mean R 0.74 on
the training folds and 0.67 on the held-out folds, standard deviation 0.02 over the
repeats. The main text says that the cross-validation was done and points to the file; the
only figures it quotes for this model are R = −0.73 and RMSE 1.89. The check of 2026-12-26 found
the omission. The file was then downloaded from the publisher's server and read directly,
and the sentence in the article was read in the publisher's XML. The README's opening
paragraph, its section on the training set and its section on the published record now
cite it.

The published 0.67 and this project's 0.636 are not the same statistic. 0.636 is the R of
the four test folds' predictions pooled into one vector. The supplement lists one R per
repeat and says its weights are averaged over the four models of a repeat, which suggests
the R is the mean of the four folds' own values; computed that way on this project's
splits it is 0.650 (repeats 0.604 to 0.698). The authors' splits are not published, so
which reading is right cannot be settled, and the 0.02 left over is inside the spread of
the repeats either way. The supplement's caption in the article announces an RMSE, and the
file contains none, so no cross-validated error in kcal/mol was published.

Nothing in Part A depends on this. `DECISION 15` compares the hold-out with this project's
own resampling on the 69, not with a published figure. What it changes is a claim of
novelty: that the headline 0.73 overstates out-of-sample accuracy was already on the
record, in the paper's own supplement, and should not be presented as found here.

Reproduce with `scripts/resample_training_fit.py`, which also prints the spread across
repeats. Note that the published fit additionally selected its features on these same 81
complexes, which that script does not redo, so the optimism it reports is a lower bound.

### The reliability filter is partly selection on the outcome

**measured.** The 81 were obtained by discarding measurement methods whose correlation with
the prediction was near zero. For inhibition assays there is an independent argument: IC50
is not Kd, and converting one to the other requires assumptions about substrate
concentration, Km and inhibition mechanism. For fluorescence spectrophotometry the paper
offers no such mechanistic argument, and the exclusion rests on the correlation.

Selecting data by agreement with the model inflates the reported accuracy by construction.
The published figure is therefore a fit on a subsample chosen partly for how well it fits.
This project does not inherit that silently: `DECISION 1` turns it into a question to test.

---

## Process

### The measured-entropy script was committed only after it had run

**measured.** Every other script that touches the hold-out was committed, and usually
pushed, before it ran, and the git history shows the order. `scripts/part_c_entropy.py` was
not: it was written, explained, approved and run in one sitting, and committed afterwards
together with its results.

What the binding rule requires was still met. `DECISION 17` and `DECISION 17a` fixed the
quantity, the set, the endpoint, the temperature rule, the stopping threshold and the
treatment of doubtful values, and both were committed and pushed before any enthalpy
entered a calculation; `DECISION 17a` was settled after the values in text and tables had
been read but before the figure and supplement values were read and before anything was
computed, and says so. So the analysis was fixed in advance even though the file was not.

What is lost is the external check. With the script committed first, a reader can verify
from the history that the code could not have been adjusted once the answer was visible.
Here that has to be taken on the author's word. The result is exploratory in any case, but
the practice should not have slipped, and it is recorded rather than quietly repaired.

### The ten-feature sensitivity set of `DECISION 7` was run late

**measured; the lateness is recorded, not repairable.** `DECISION 7` adds a sensitivity set
of the eight features plus contact cluster count and contact density, to be "reported
whatever it shows, beside the primary set". The decision never said how to compute the two
extra features, so the set was not run with the rest of Part C. They were defined on
15 December 2026 (a dated addition to `DECISION 7`), after every Part C result was known
and before either had been computed for any complex, and the run followed the same day
(`scripts/sensitivity_features.py`, `scripts/part_c_ten_features.py`). The decision says
why the two sets are not to be chosen between after seeing the results, and the history
shows that the run came last. The definitions, though fixed before any value existed, were
chosen by someone who already knew the eight-feature outcome, which cannot be undone; the
8 A cutoff of the cluster count was not tuned and no other was run.

Result: the endpoint is −0.034 (5th percentile −0.136), not positive, against −0.066
(−0.176) for the eight features; section 6.2 is not supported; the cluster count has no
importance above zero, and contact density has one only by a hair (+0.045, 5th percentile
+0.004, where before the correction of 2026-12-22 it was −0.004). The null result of Part C does not depend on leaving those two
properties out. Two limits remain. The cluster count is 1 for 255 of the 379 complexes, so
it can say little whatever the truth is. And the run has the power of the primary one:
only a rho of about 0.17 to 0.19 would have been found with 80%, and on the 35 primary
complexes only about 0.42 to 0.46. The ten-feature run covers the preregistered primary
configuration only, not the loop-fraction check or the 3.0 A subset, which is what
`DECISION 7` asks for.

### Part C's error model prints the wrong detectable effect for two of its three runs

**measured; not yet fixed.** `scripts/part_c_error_model.py` holds the power figures in a
constant, `DETECTABLE`, computed for the preregistered 2.5 A subset: rho 0.17 at 221
complexes to 0.19 at 186 clusters, and 0.42 to 0.46 for the 35 primary complexes. It prints
that same constant for all three runs. The 3.0 A sensitivity subset has 379 complexes in
320 clusters, where the detectable effect is 0.13 to 0.14, and 48 primary complexes in 42
clusters, where it is 0.36 to 0.39. Its printed power line is therefore too pessimistic.
The hard-coded cluster figure was stale for the primary subset as well, since `DECISION 14a`
made it 186 clusters, not 178. The constant now says 186; the change moved the detectable
effect by less than 0.005 and so altered no reading.

The defect is confined to the console output. `results/part_c.csv` stores no power figure,
no reported result was derived from the printed line, and the README quotes the detectable
effect only for the 2.5 A subset, where the constant is correct. Fixing it means computing
the figures from each run's own counts, as `scripts/part_c_entropy.py` already does, which
would change no number in any output file.

### The reproduction tolerances were generous, not well calibrated

**measured.** All seven criteria fixed before the reproduction run passed with a wide
margin: 100% exact contact agreement against a 90% threshold, a worst NIS disagreement of
0.24 percentage points against a 1.0 allowance, a worst dG disagreement of 0.10 kcal/mol
against 0.5, and R = 0.738 against 0.737 +/- 0.01. None came near its threshold. (An
earlier version of this entry said criterion 5 did; at 0.10 against 0.5 it did not.)

The criteria did their job, which was to be fixed in advance rather than fitted
afterwards, but no claim is made that the tolerance levels were well predicted.

### Three recorded citations were wrong, and the recorded quotes are not all load-bearing

**measured.** `data/primary_paper_check.csv` holds the paper check behind `DECISION 1c`:
60 primary complexes, each with a verdict, a reason, a quote and a citation. One row was
rechecked in December 2026 because its quote did not support its verdict. The citation was
wrong. It named PLoS One 2013;8:e73851, which is a study of *Streptococcus pyogenes*
diversity; the affinity for 4HRN comes from PLoS One 2013;8(3):e59163. The quote itself was
verbatim from the correct paper, so this was a mis-recorded article number and not an
invented source, but it pointed at a real and unrelated paper, which is the kind of error
that reads as correct until someone opens it.

The other eleven rows that removed a complex were then checked the same way: the paper
each row cites was compared with the paper PPB-Affinity gives as the source of the affinity
(by PubMed ID), and where the two differed, the correct paper was read. Nine rows matched.
Two had the same fault as 4HRN. 1F5R cited Protein Sci 2001;10:1669, which is a study of
angiogenin; its affinity comes from Protein Sci 2001;10:1331-1342 (PMC2374105). 2DVW cited
Biochemistry 2014;53:6893, a study of a sulfotransferase; its affinity comes from
Biochemistry 2014;53:6857-6859 (PMC4230329). In both, the recorded quote is verbatim from
the correct paper and the recorded reason holds there: 1F5R's 65 uM is marked in that
paper's Table 1 as measured by monitoring enzyme inhibition, not by calorimetry, and
2DVW's 67.3 nM was measured against the grafted FtsH-S6 ATPase. So three of twelve
citations were wrong, each by a page or article number that happened to point at a real
paper, and none of the three verdicts changed.

The 48 rows that kept a complex were not rechecked. 39 of them record no citation at all
(the first pass found nothing to flag and kept no quote); 9 record one. A wrong citation
there would not have removed anything, but it would mean the stated source of a kept value
is not where the value came from.

And a quote that is verbatim can still fail to support the verdict it is filed under:
4HRN's did not, and the verdict survived only because other evidence, in the structure
file and elsewhere in the same paper, did support it. 1F5R's original quote, about the
correlation between Ki and kcat/Km, likewise says a Ki exists without saying how this
complex's value was measured; the table note that does is now quoted beside it. The quotes
were chosen to show which measurement a value came from, not to carry the whole reason,
and they should not be read as doing so.

Nothing in the hold-out changed: all three complexes had already been removed, and the
rechecks confirmed or strengthened those removals rather than reversing them.

### The check of 2026-12-26: what was adopted, what was not, what was not verified

**measured where a number is given.** The repository was checked at commit `33f0388`.
The check produced a report and a script, `audit_checks.py`, that reads only
`results/*.csv`. The script was read in full before it was run, and run on this
repository's own tables; every figure the report gives for its additional checks was
reproduced that way before any change was made. Neither the report nor the script is in
this repository.

Adopted, each as a post hoc analysis with its own entry above or in the README: the class
mean and median as a control for section 3.6; the split of the mechanism line's offset
into an intercept part and a size part; the influence of single complexes on Part B; the
pooling effect on Part C's endpoint; the citation of the authors' own cross-validation;
and one defect, below. The analyses were rewritten as scripts here, in this project's
conventions, and each was compared with the figure from the check.

One defect found by it: `scripts/download_data.py` could not fetch the PRODIGY structure
archive on a clean machine. The server sends the file gzip-encoded in transit, the script
saved the compressed bytes, and the recorded checksum is of the tar file. The author's own
copy had come through a browser, which undoes the encoding, so the fault never showed
here. It is fixed and tested against a local server, not by a fresh download. A complete
run of `run_all.py` from an empty disk on a second machine has still not been done, so
"reproducible from scratch" remains a claim about the scripts and not a demonstrated fact.

Not adopted, and why. A new hold-out split by deposition date would be a new study with
its own preregistration, not a repair, and `CLAUDE.md` fixes the scope. Changing the rule
by which Part B reads a verdict (`DECISION 5`) after the results are known is exactly what
the preregistration forbids. Refitting both sides inside the bootstrap, to carry the
uncertainty of the training set, was already recorded as a known simplification and is
left as one. Automated tests and continuous integration are worth having and have not been
written.

Recorded from the check but not regenerated by a script here, so **unverified** in this
file's sense: that for 183 of the 277 antibody complexes the PPB-Affinity rows this project
selected give "TBD" where the publication of the affinity should be (a direct look at the
source table finds a "TBD" row for 186 of them, which is consistent); that the check
rebuilt the 429 scored structures and found identical contact counts; and that 0.661 is
the mean fold-averaged R of the training set over 200 seeds. What `results/holdout.csv`
does show directly is that the temperature of measurement is not reported for 224 of the
277 antibody complexes, 9 of the 48 primary and 7 of the 54 TCR-pMHC, where dG is computed
at 25 C by the convention of the entry on temperatures above.

The check also repeated, as its own findings, several things this file already recorded:
the two complexes behind the constant, the 3WIH misprint, the three SPR complexes labelled
ITC, and the 39 uncited rows of the paper check. They are not new and are not counted as
confirmation of anything but their arithmetic.

### The exclusion list was transcribed, not independently re-derived

**measured.** The 144-entry Kastritis 2011 benchmark was extracted from a Word supplementary
file by text extraction, because the publisher refuses scripted requests for it. Three
checks passed: all 81 training complexes are present; the bounded-Kd rows are exactly the
three the eLife paper names; and the method totals reconcile with the published
144 → 122 → 81 chain. It has not been transcribed a second time by independent means, and
per-method naming differs slightly between the benchmark table and the paper's prose, so
only the totals are treated as verified.

One PDB code, 1NVU, appears twice with two different chain pairings. It is treated as a
single code for exclusion purposes, which is the conservative reading.

In 4 of the 141 point-Kd rows the transcribed Kd and dG disagree by more than rounding
(1GXD, 1JMO, 1NW9, 2OOR; 1NW9 by 1.9 kcal/mol). Whether that is a transcription error here
or an inconsistency in the original table has not been checked. It does not affect this
project, which uses the table only for its PDB codes.
