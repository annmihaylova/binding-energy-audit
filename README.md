# binding-energy-audit

PRODIGY predicts the binding affinity of a protein-protein complex from the number of
contacts across the interface. This repository checks how much of that accuracy survives
outside the data the model was fitted on.

The headline figure of the original paper is R = 0.73 on 81 complexes. It is an in-sample
fit, and the model's features were selected on those same 81 complexes by stepwise
regression. The paper's own Supplementary file 3 gives the cross-validated figure, R = 0.67
by fourfold cross-validation repeated ten times; the main text refers to that file and
quotes only 0.73. Resampling the same model here gives R = 0.65 by leave-one-out and 0.64
to 0.65 by repeated 4-fold, depending on how the folds are combined. So 0.07 to 0.10 of the
headline figure is optimism rather than predictive accuracy, before any question of
generalization comes up, and the authors had measured as much themselves. *(Corrected
2026-12-26: until then this paragraph did not cite the supplement and read as if the gap
were this project's finding.)*

The work has three parts: build a hold-out with no overlap with the training set and
measure the drop; compare the published model against regularized machine learning
trained on identical data; and try to predict the model's error on a new complex from
properties of its interface.

## Status

In progress. As of 11 December 2026 Part A has been scored on the hold-out and stratified,
the head-to-head of Part B on both feature sets with its learning curve, and Part C's
error model together with the measured-entropy check that `DECISION 17` and
`DECISION 17a` added to it.

Two analyses that the preregistration promises to report "whatever it shows" were
done late, on 15 December 2026, after every other result: the ten-feature sensitivity set
of `DECISION 7`, reported in the Part C section below, and the secondary comparison on
the measurement methods the training set excluded (`DECISION 1`). The second one could
not be carried out: no excluded method reaches the preregistered floor of 15 clusters,
so none was scored (section "The methods the authors excluded").

Two repairs have since forced reruns, both of defects found after the parts had run.
`DECISION 14a` repaired a grouping rule that could not see the peptide of a pMHC complex;
point estimates did not move and the TCR-pMHC intervals narrowed. `DECISION 20` then found
that PRODIGY silently deletes residues carrying a PDB insertion code, though not all of
them: its loop removes items from the list it is walking, so it skips the neighbour of
each one it deletes. The training set has no insertion codes and the hold-out does.
Putting the residues back added 600 interface contacts in 80 of the 379 analysis-set
complexes, 76 antibody-antigen and 4 TCR-pMHC, and none in the 48 primary complexes, so
no contact in Part A's headline changed. The non-interacting surface of one primary
complex, 1FY8, did, and the headline moved at the third decimal (R 0.463 to 0.462, MAE
2.258 to 2.260). The hold-out structures were renumbered so
that nothing is deleted. Everything downstream of a PRODIGY score was rescored on the
renumbered structures. No verdict in Part A or Part B changed; in Part C the 3.0 A
sensitivity subset stopped disagreeing with the primary run. Part B's learning curve
was the last figure left on the old scoring; it was rerun on 11 December 2026, and its
full-set row now reproduces the rescored head-to-head to four decimals.

Part A in one line: on 48 primary complexes PRODIGY has never seen, its mean absolute
error rises from 1.63 to 2.26 kcal/mol and its correlation falls from 0.64 to 0.46, and
under the rule fixed in the preregistration the verdict is **mixed**, not degradation,
because the fall in correlation is not certain against the stricter of the two training
figures. The details, and why the verdict turns on two complexes, are below.

Part B's FS1 head-to-head in one line: given PRODIGY's own eight features and the same 81
training complexes, none of ridge, random forest or gradient boosting is shown to beat
PRODIGY on the 48 primary complexes. Ridge is shown to be practically the same; for the
forest and boosting the data cannot tell. Adding five interface features (FS2, exploratory)
leaves the same picture.

Part C in one line: on the preregistered subset PRODIGY's absolute error is **not** shown
to be predictable from the eight interface properties fixed in advance. The endpoint is
−0.07 and does not clear zero, the error model does no better than predicting each complex
type's mean error, and the feature that carries by far the most weight is the complex type
itself, which Part A had already established. The entropy hypothesis behind section 6.2's
directional prediction comes out unsupported on both structural proxies, and also on a
measured entropic term for the 32 complexes whose enthalpy could be read from the paper
their affinity came from.

`DECISION 18` adds a check of the TCR-pMHC error: it is an offset, not scatter. Removing
it with a single constant per complex type, estimated out of fold, drops the mean absolute
error there from 4.65 to 1.73 kcal/mol, while leaving the ranking of complexes exactly as
poor as it was. A control added post hoc on 2026-12-26 shows what that is worth: predicting
the mean measured dG of the class from the same training folds, with no structure at all,
gives 1.25. The correction calibrates PRODIGY; it does not show that the structure adds
anything once the level of the class is known. `DECISION 19` then asks where the offset
comes from, using no model output at all: TCR-pMHC complexes bind about 4.1 kcal/mol more
weakly than training-set complexes with the same number of interface contacts, which is 89%
[75%, 106%] of PRODIGY's offset on them. Of those 4.1, 2.9 is simply that the class binds
more weakly on average than the training set, which needs no interface size, and 1.2 is
added by its interfaces being larger.

**Post hoc checks of 2026-12-26.** A check of the repository at commit `33f0388` turned
up four missing controls and one defect in the download script. All of it was verified
against this repository's own tables before anything was changed, and the controls are
now scripts here:
`part_a_class_baseline.py`, the last block of `part_a_mechanism.py`, `part_b_influence.py`
and `part_c_pooling_check.py`. None was preregistered and each result was known from the
check before the script existed, so they are reported as post hoc, without verdicts, and
no preregistered figure or verdict was changed by them. What they change is how three
results may be read; each is described in its section below and in `LIMITATIONS.md`.

What is done: the pipeline reproduces the published model, the analysis is preregistered,
the hold-out has been assembled and split by complex type, and Part A has been scored.
Rechecking after Part A found problems in the preregistered rules for Parts B and C and for
the stratified analysis. They have been fixed in `PREREGISTRATION.md`, each in its own
commit with a reason (`DECISION 5a`, `6a`, `8a` and `9a`), before those parts run. What
Part B had left unsaid, from the search grids to the definitions of the FS2 features, is
fixed in `DECISION 16`, and what Part C had left unsaid in `DECISION 6b`.

Excluding the benchmark by PDB code turned out not to be enough: 50 hold-out complexes are
other structures of benchmark complexes, mostly point mutants, 30 of them among the 78
primary left after `DECISION 1c`. `DECISION 14` removes them by sequence, which leaves 277 antibody-antigen, 54
TCR-pMHC and 48 primary, 379 in all, and groups the near-copies that remain inside the
hold-out so that they are resampled together. That grouping was itself wrong for TCR-pMHC:
it compared only the best-matching chain of each side, which for a pMHC complex is the
shared MHC heavy chain, so 23 complexes of 19 different antigens became one group.
`DECISION 14a` makes a side count as matched only when every one of its chains is, and
lets chains as short as a peptide take part. The 379 complexes now fall into 320 groups
rather than 297, no complex having entered or left.

Every filter of the hold-out and what it removed (`results/holdout_filter_log.csv`; the
counts are complexes, that is PDB codes):

| Step | Complexes removed | Left |
|---|---|---|
| Start: codes in PPB-Affinity | — | 3032 |
| Wild type only | 5 | 3027 |
| Affinity method recorded | 2223 | 804 |
| Method on the reliable list (SPR, ITC, SP; `DECISION 1`, `1a`, `1b`) | 186 | 618 |
| Paper check of the primary complexes (`DECISION 1c`) | 12 | 606 |
| Not in the Kastritis benchmark | 31 | 575 |
| Resolution 3.0 A or better (`DECISION 3`) | 99 | 476 |
| A usable KD (`DECISION 12a`) | 0 | 476 |
| KD spread under 10x within a code (`DECISION 12a`) | 1 | 475 |
| Collapsed to one entry per code (`DECISION 12a`) | 0 | 475 |
| Structural: a side under 30 residues | 41 | 434 |
| Structural: modified residue at the interface (`DECISION 13`) | 5 | 429 |
| Near-copy of a benchmark complex by sequence, both sides 90% or more (`DECISION 14`) | 50 | 379 |

Five complexes were dropped because a modified residue sits at the interface
(`DECISION 13`; six table rows). Biolayer interferometry complexes are not admitted
(`DECISION 1a`): the training set has none, and admitting them would change how affinity
was measured; they are not on the reliable list, so they leave at that step. The rows column of the log counts table rows until the collapse step and complexes
after it, so it does not sum to 379 (it ends at 354); the complexes column above does.

## The three parts

| Part | Question | State |
|---|---|---|
| A | How far does the contact model fall on complexes it has never seen? | scored; verdict mixed |
| B | Is the limitation the functional form or the features? PRODIGY against ridge, gradient boosting and random forest on identical training data, with two feature sets. | FS1 and FS2 scored; no model shown better on either |
| C | Can the model's absolute error be predicted from interface properties? | scored; not shown to be predictable |

Part B uses two feature sets. FS1 is PRODIGY's own — six contact classes by polarity plus
non-interacting surface — and asks whether the limitation is the functional form. FS2 adds
interface mobility, loop fraction, resolution, hydrogen bonds and salt bridges, and asks
whether it is the feature set.

## Results so far

Each number is regenerated by a script here. Intervals are bootstrap 95% confidence
intervals.

### Part A: PRODIGY on the hold-out

All figures in this section come from `scripts/part_a_holdout.py`, which writes them to
`results/part_a.csv`. Every interval resamples whole clusters of near-copies
(`DECISION 14`), never single complexes.

The headline group is the 48 primary complexes, in 42 clusters, which contain no
antibody-antigen and no TCR-pMHC complex. Before anything was scored, `DECISION 15` fixed
what they are compared with: leave-one-out resampling on the 69 training complexes outside
functional classes A and AB, with the requirement that any verdict hold against 4-fold
resampling on the same 69 as well.

| | Hold-out, 48 primary | Training, leave-one-out | Training, 4-fold |
|---|---|---|---|
| Pearson R | 0.462 [0.302, 0.628] | 0.642 | 0.622 |
| MAE, kcal/mol | 2.26 [1.78, 2.81] | 1.63 | 1.67 |
| Spearman rho | 0.522 [0.286, 0.699] | | |
| RMSE, kcal/mol | 2.79 [2.20, 3.38] | 2.21 | |

**Verdict: mixed.** The rise in error is certain: the whole MAE interval lies above both
training figures. The fall in correlation is certain against leave-one-out but not
against 4-fold, where the upper end of the interval, 0.628, sits 0.006 above 0.622. Under
`DECISION 15a` that is reported neither as degradation nor as its absence. That rule was
written after these numbers were known, because `DECISION 15` did not say what happens
when R and MAE disagree in certainty. The preregistration records this, and a reader is
entitled to discount the rule for it.

**The verdict turns on two complexes.** The preregistration called the 69 comparator
complexes non-antibody. Two of them, 1MLC and 2VIS, are in fact antibody-antigen complexes
filed as non-cognate. Without them the training figures are R 0.656 and 0.637, the R
interval lies below both, and the same rule gives degradation. The preregistered
comparator was kept, and this check is reported beside it, not in its place.

**A narrower spread explains about a quarter of the fall.** The primary group's measured
affinities vary less than the training set's (SD 2.56 against 2.87 kcal/mol), and that
alone lowers a correlation. The standard correction for restricted range predicts R 0.598
from the narrower spread alone, against 0.462 observed. So about 0.04 of the 0.18 fall is
spread and the rest is not, which agrees with the rise in MAE. This calculation was not
preregistered and is exploratory. In the primary group the errors have no consistent
direction: mean signed error +0.09 kcal/mol [−0.80, +0.97], with 23 of 48 complexes
predicted to bind more strongly than measured.

**Antibody-antigen and TCR-pMHC.** These are reported separately, never pooled into one
correlation (`DECISION 11`), and are not part of the primary test. In the last column a
positive value means PRODIGY predicts stronger binding than was measured.

| Group | Complexes (clusters) | R | MAE, kcal/mol | Mean signed error |
|---|---|---|---|---|
| Antibody-antigen | 277 (240) | 0.03 [−0.13, 0.19] | 1.99 [1.76, 2.23] | −0.65 [−1.01, −0.31] |
| TCR-pMHC | 54 (38) | 0.08 [−0.19, 0.33] | 4.65 [4.00, 5.30] | +4.60 [+3.92, +5.28] |

In both groups PRODIGY's predictions carry essentially no information about which complex
binds more strongly. A narrower spread does not account for this: at the spread of these
groups the same correction predicts R near 0.48 and 0.47. The two groups fail in opposite
directions. Antibody-antigen complexes are predicted on average 0.65 kcal/mol weaker than
measured. TCR-pMHC complexes are predicted 4.6 kcal/mol stronger, 53 of the 54 of them,
and the training set contains no TCR-pMHC complex at all. The signed errors are
exploratory as well.

*Regrouped 2026-12-09.* These intervals were first reported with the TCR-pMHC group in 20
clusters, because the grouping rule of `DECISION 14` compared the best-matching chain of
each side and so read 23 complexes of 19 different antigens as near-copies of one another.
`DECISION 14a` repairs that: the group holds 38 clusters, the largest of them 4. No
complex entered or left the hold-out and no point estimate moved; the intervals narrowed,
most for the TCR-pMHC correlation, whose span was [−0.40, 0.29] under the old grouping
against [−0.19, 0.33] here. The antibody-antigen group gained five clusters and its
intervals are unchanged to within a percent. The primary group's grouping is identical
under both rules, so nothing in the headline table above moved at all, and the verdict
could not have changed for this reason.

**Biological interfaces only.** `DECISION 12` repeats the analysis on the interfaces
PRODIGY-CRYSTAL classifies as biological rather than crystal contacts. On the 26 primary
complexes that remain, R is 0.44 [0.20, 0.70] and MAE 2.58 [1.79, 3.45]: the same picture
with wider intervals. On the 106 antibody-antigen complexes R is 0.19 [−0.12, 0.42]. The
27 TCR-pMHC complexes that remain fell into 8 clusters under the old grouping, below the
floor of 15, and were not analysed. Under `DECISION 14a` they fall into 16 and clear the
floor, so this subset is reported here for the first time: R is −0.16 [−0.53, 0.22] and
MAE 4.52 [3.26, 5.70]. No new rule admits it; it passes the floor that `DECISION 9`
already set.

**The same figures on the structures as RCSB deposits them.** `DECISION 20` asks that
these be kept beside the primary ones. They are in `results/part_a_as_deposited.csv`,
written by `scripts/part_a_holdout.py --structures deposited`. Each cell gives the
renumbered scoring used everywhere above, with the as-deposited one in brackets.

| Group | R | MAE, kcal/mol | Mean signed error |
|---|---|---|---|
| Primary | 0.462 (0.463) | 2.260 (2.258) | +0.089 (+0.087) |
| Antibody-antigen | 0.030 (0.029) | 1.993 (2.027) | −0.654 (−0.826) |
| TCR-pMHC | 0.081 (0.085) | 4.646 (4.640) | +4.598 (+4.593) |

The verdict is mixed under both scorings, and the disclosed check on the 67 gives
degradation under both. Only the antibody-antigen group moved by more than rounding: its
mean signed error went from −0.83 [−1.19, −0.46] to −0.65 [−1.01, −0.31], because the
restored contacts add predicted binding. The two intervals overlap widely. The primary
group moved only through the non-interacting surface of 1FY8.

**Peptide variants merged (`DECISION 14b`).** The TCR-pMHC figures were recomputed with
the variants of one peptide put into a single group, which takes the groups from 38 to 28
(`results/tcr_cluster_robustness.csv`, from `scripts/tcr_cluster_robustness.py`). Point
estimates are the same, except for the correction of the section below, whose
cross-validation folds depend on the groups. Six of the seven intervals widened and the one
on rho narrowed; no figure changed its reading.

| TCR-pMHC figure | 38 groups | 28 groups |
|---|---|---|
| MAE | 4.65 [4.00, 5.30] | [3.90, 5.31] |
| Pearson R | 0.081 [−0.19, 0.33] | [−0.20, 0.32] |
| Spearman rho | 0.057 [−0.24, 0.39] | [−0.25, 0.34] |
| Mean signed error | +4.60 [+3.92, +5.28] | [+3.84, +5.30] |
| MAE reduction by one constant | +2.92 [+2.07, +3.72] | +2.88 [+2.00, +3.65] |
| Offset predicted by interface size | +4.11 [+3.38, +4.93] | [+3.38, +4.95] |
| Share of the offset the line reproduces | 0.89 [0.75, 1.06] | [0.75, 1.08] |

### Removing the systematic error with one constant per type (exploratory)

All figures in this section come from `scripts/part_a_offset.py`, which writes them to
`results/part_a_offset.csv`. The script was committed before it was run on the hold-out.
`DECISION 18` fixed everything about it in advance: one constant per complex type,
subtracted from the predicted dG; the constant is the mean signed error of the training
folds; it is estimated by repeated 5-fold cross-validation split by cluster, seeds 0 to 4,
so no complex contributes to its own correction; the endpoint is the reduction in MAE on
TCR-pMHC with a 95% cluster bootstrap, and the other two types are reported beside it
without a verdict.

A note on signs. The constant is the mean of *predicted minus measured*, so a negative one
means PRODIGY predicts stronger binding than was measured. The Part A tables above use the
reverse, measured minus predicted. The same bias is therefore +4.60 there and −4.61 here
for TCR-pMHC, −0.65 and +0.65 for antibody-antigen, and +0.09 and −0.09 for primary.

| Group | MAE before | MAE after | Reduction | 95% interval |
|---|---|---|---|---|
| **TCR-pMHC** (the endpoint) | **4.65** | **1.73** | **+2.92** | **[+2.07, +3.72]** |
| Antibody-antigen | 1.99 | 1.95 | +0.04 | [−0.05, +0.13] |
| Primary | 2.26 | 2.32 | −0.06 | [−0.10, −0.02] |

**The TCR-pMHC offset comes out, and the interval is far from zero.** What is left after
it is removed, MAE 1.73, is lower than either other group's uncorrected error. The
constant is stable across the 25 folds — mean −4.61, from −5.29 to −4.25 — so it is a
property of the class rather than of a few complexes. In the plainer direction: PRODIGY
predicts TCR-pMHC complexes to bind about 4.6 kcal/mol more strongly than they do, and
adding that back leaves an error smaller than it makes anywhere else.

**The two groups reported beside it behave as a working method should.** The
antibody-antigen group carries a smaller bias (+0.65 kcal/mol in this section's sign) and
the correction returns
+0.04 with an interval containing zero: no benefit shown. The primary group has almost no
bias to remove (−0.09) and there the correction makes things *worse* by 0.06, with an
interval that excludes zero on the wrong side. A procedure that improved every group would
be suspect; this one helps where there is a bias, does nothing where there is little, and
costs something where there is none.

**It does not improve ranking, and could not have.** `DECISION 18` recorded before the run
that subtracting a constant leaves Pearson R and Spearman rho unchanged. On TCR-pMHC they
move slightly anyway — R from +0.081 to +0.036, rho from +0.057 to +0.017 — because
cross-validation gives each fold its own constant, so the pooled predictions are a
piecewise shift rather than a single one. Both moved down, and neither movement is a gain
in ranking.

**What this licenses, and what it does not.** The constant is learned from measured
affinities inside the hold-out. The honest claim is that *given a modest number of measured
complexes of a class, PRODIGY's predictions for that class can be de-biased*, not that
there is a universal correction to apply without data. Section 3.6 of the preregistration
states it that way, and so does this file.

**The control this section lacked: the class average (post hoc, 2026-12-26).** The
correction is given measured affinities of the class it corrects. The fair comparison is
therefore with something given the same measurements and nothing else. The check of
2026-12-26 computed the simplest such thing: predict, for every complex of a type, the
mean measured dG of that type in the training folds, or the median. No structure and no
PRODIGY output is involved. `scripts/part_a_class_baseline.py` recomputes it on the folds,
seeds and bootstrap of `DECISION 18` and writes `results/part_a_class_baseline.csv`. It was
not preregistered, its result was known before the script was written, and no verdict is
attached.

| Group | PRODIGY | PRODIGY corrected | Class mean | Class median | Class mean minus corrected, 95% interval |
|---|---|---|---|---|---|
| TCR-pMHC | 4.65 | 1.73 | 1.25 | 1.18 | −0.48 [−0.80, −0.13] |
| Antibody-antigen | 1.99 | 1.95 | 1.50 | 1.50 | −0.45 [−0.65, −0.23] |
| Primary | 2.26 | 2.32 | 2.18 | 2.22 | −0.14 [−0.73, +0.44] |

MAE in kcal/mol; a negative difference means the class mean is closer to the measured dG
than the corrected PRODIGY is. On TCR-pMHC and on antibody-antigen the class mean is closer
by about half a kcal/mol and the interval excludes zero; on the primary group the two
cannot be told apart. Leaving one cluster out at a time instead of drawing folds gives the
same picture: on TCR-pMHC 1.73 for the corrected PRODIGY, 1.23 for the class mean and 1.17
for the median.

This changes how the result above should be read. The correction does what `DECISION 18`
asked of it, and the claim it licenses stands. But with the same measured complexes in hand
one can also predict the class average and ignore the structure, and on the two immune
classes that is the better predictor. This is what a correlation near zero means in
kcal/mol: when predictions carry no information about which complex binds more strongly,
their spread is added error, and a constant has none. It does not show that structure is
useless for these classes, only that PRODIGY's use of it is not shown to add anything once
the level of the class is known. The interval holds every prediction fixed, as section
3.6's does, and the merged TCR-pMHC grouping of `DECISION 14b` was not rerun for it.

### Where the systematic error comes from (exploratory)

All figures in this section come from `scripts/part_a_mechanism.py`, which writes them to
`results/part_a_mechanism.csv`. The script was committed before it was run on the hold-out.
`DECISION 19` fixed its terms in advance, including the one that keeps it honest: the
quantity being explained uses no model output. PRODIGY's prediction is a linear function of
its contact counts, so regressing its error on contacts would rediscover the model's own
equation. Both axes carry measured quantities instead — interface contacts counted from the
structure, and dG measured in the laboratory. `dg_pred` enters only as the denominator of
the fraction below.

A line of measured dG on total interface contacts, fitted on PRODIGY's 81 training
complexes, comes out at dG = −0.0782 × contacts − 4.797: each contact buys about 0.078
kcal/mol of binding. That is the relationship the model was fitted on. Applying it to the
hold-out asks how much more weakly, or strongly, each group binds than its interface size
would suggest.

| Group | Offset from the line | 95% interval | PRODIGY's own offset (Part A) |
|---|---|---|---|
| **TCR-pMHC** | **+4.11** | [+3.38, +4.93] | +4.60 |
| Antibody-antigen | −1.34 | [−1.92, −0.72] | −0.65 |
| Primary | +0.39 | [−0.64, +1.48] | +0.09 |

Positive means a group binds *more weakly* than complexes of the same interface size in the
training set.

**The line reproduces 89% of the TCR-pMHC offset, with a 95% interval of [75%, 106%].**
The interval includes everything and sits far from nothing. TCR-pMHC complexes
bind about 4.1 kcal/mol more weakly than training-set complexes with the same number of
interface contacts; a model that maps interface size to affinity must therefore overpredict
them, and PRODIGY does, by 4.60.

**Most of that needs no interface size (post hoc, 2026-12-26).** Until this date the
sentence above began "Interface size accounts for 89%", which credits the size with too
much. A line has an intercept as well as a slope. The check of 2026-12-26 found that the
plain difference in mean measured dG between the TCR-pMHC group (−7.22 kcal/mol) and the
training set (−10.10) is already 2.88 kcal/mol [2.13, 3.68], which is 63% [48%, 79%] of
PRODIGY's offset and uses no contact count at all. The contact counts add the other 1.23
[0.71, 1.87], because TCR-pMHC interfaces are also larger than the training set's, 84
contacts on average against 68. So the statement that stands is the one about complexes
*of the same interface size*. "Explained by interface size" is true of about a quarter of
PRODIGY's offset, 1.23 of 4.60; the larger part is that this class binds weakly, for
whatever reason. The split is the last block of `scripts/part_a_mechanism.py` and the last
three rows of its table. It was not in `DECISION 19`, and the rows `DECISION 19` produced
are unchanged.

**The range check passes outright.** A line says nothing reliable outside the range it was
fitted on. The training complexes span 33 to 136 contacts and the TCR-pMHC complexes 57 to
115, so **all 54 lie inside** and nothing is extrapolated. The sensitivity run `DECISION 19`
required for complexes outside the range was not needed.

**The two groups beside it agree in sign, including the one that goes the other way.**
Antibody-antigen complexes bind 1.3 kcal/mol *more strongly* than their interface size
suggests, and PRODIGY correspondingly *under*-predicts them, by 0.65. The primary group's
offset includes zero, matching the near-zero bias Part A found there. A mechanism that only
fitted the group it was invented for would be worth little; this one gets the sign right in
three groups out of three, in two directions.

**What this is, and what it is not.** It is a fact about measurements: a whole class of
complexes breaks the size-to-affinity relationship the model rests on. It is not a
decomposition of PRODIGY's equation, and the agreement is partly built in, since the line
is fitted on the same 81 complexes with the same contacts and is in that sense a crude
version of PRODIGY itself (`LIMITATIONS.md`). What the 89% adds beyond the data fact is
that the rest of the model — its four contact classes by polarity and its two NIS
fractions — does not rescue it.

**What was already known, and what was not.** That TCR-pMHC interfaces are large while
their affinities are weak is documented. Raybould et al. (2022) give mean buried surface
area 1852.6 +/- 243.8 A^2 for TCRs against 1496.7 +/- 468.7 for general antibodies, with
TCR affinities of 1 to 100 uM against nanomolar to picomolar for antibodies; Szeto et al.
(2020) tabulate 82 TCR-pMHC-I structures at a mean 1885 A^2 and a mean Kd of 40 uM. Those
are two numbers placed side by side. What no one appears to have done is fit the
relationship and ask how far this class sits from it, which is the quantity reported above.

Two published findings cut against a tidy story and are cited rather than omitted. Szeto et
al. report a *positive* correlation between affinity and buried surface area **within**
TCR-pMHC, so the class is not internally flat even though it sits low as a whole. And
PRODIGY's own authors document an error running the other way: Xue et al. (2016) write that
some ultra-high-affinity complexes have average or below-average buried surface area and
that PRODIGY may underestimate their affinity. The overprediction reported here is a
different failure mode from the one its authors anticipated.

**The offset has to clear the scatter of this relationship, and it does.** Published fits
of interface size against affinity are loose: Chen et al. (2013) report R^2 = 0.25 across
113 heterodimers, with dissociation constants spanning four orders of magnitude at a given
buried area; Kastritis et al. (2011) report R = 0.54 and an RMS of 2.4 kcal/mol on rigid
complexes; Vreven et al. (2015) report r = −0.16 on the complexes they added. PRODIGY's own RMSE is 1.89 kcal/mol. An
offset of 1 to 2 kcal/mol would sit inside the noise of every one of those. The 4.11
measured here, with a lower bound of 3.38, is about twice it.

### Stratification: where PRODIGY's error is larger (exploratory)

All figures in this section come from `scripts/stratification.py`, which writes them to
`results/stratification.csv` and the tertile of every complex to `results/strata.csv`. The
script was committed and pushed before it was run. It fits nothing: it splits the 379
complexes of the analysis set by the rules of `DECISION 9` and `9a` and compares PRODIGY's
MAE between the parts, with cluster-bootstrap intervals as in Part A. Every stratum is
exploratory (`DECISION 10`). The mean signed error is shown beside the MAE; R is printed
in the CSV and compared with nothing, because a stratum narrows a spread and R falls
whenever a spread narrows.

**Complex type.** The levels repeat Part A; the three pairwise differences in MAE are new,
read off 98.3% intervals.

| Difference in MAE, kcal/mol | | 98.3% interval |
|---|---|---|
| Antibody-antigen minus primary | −0.27 | [−0.99, +0.39] |
| TCR-pMHC minus primary | +2.39 | [+1.33, +3.39] |
| TCR-pMHC minus antibody-antigen | +2.65 | [+1.79, +3.49] |

PRODIGY's error on TCR-pMHC complexes is larger than on either other type, by 2.4 to 2.7
kcal/mol, and both intervals lie far from zero. This is the one firm difference the strata
find. Antibody-antigen complexes are not shown to differ from the primary group in MAE,
although, as Part A found, PRODIGY does not rank them at all.

**Interface size and predicted affinity.** Each type is split into thirds by the number
of interface contacts, or by PRODIGY's predicted dG, and the thirds are pooled, so every
third holds about a third of each type. The test is one contrast, top third minus bottom
third, with a 95% interval.

| Third | MAE, kcal/mol | Mean signed error, kcal/mol |
|---|---|---|
| Fewest contacts | 2.44 [2.00, 2.90] | −0.77 [−1.45, −0.11] |
| Middle | 2.41 [2.04, 2.82] | −0.18 [−0.80, +0.52] |
| Most contacts | 2.37 [2.00, 2.77] | +1.52 [+1.02, +2.03] |
| *Most minus fewest contacts* | *−0.07 [−0.66, +0.53]* | |
| Strongest predicted binding | 2.36 [1.91, 2.85] | +1.86 [+1.31, +2.42] |
| Middle | 2.23 [1.93, 2.53] | −0.04 [−0.55, +0.48] |
| Weakest predicted binding | 2.62 [2.19, 3.06] | −1.27 [−1.91, −0.63] |
| *Strongest minus weakest predicted* | *−0.26 [−0.89, +0.38]* | |

Neither contrast shows a difference in MAE. The intervals came out wider than anticipated,
about +/- 0.6 kcal/mol, so a difference would have been detected with 80% power only at
about 0.9 kcal/mol, not at the 0.44 to 0.76 expected in advance (`LIMITATIONS.md`). PRODIGY
is not shown to have a working range of interface sizes, or to be more or less accurate
when it predicts tight binding, but differences of up to about 1 kcal/mol are not ruled
out.

**The direction of the error is not the same across the thirds.** Where the MAE barely
moves, the signed error changes sign. Complexes with few contacts are predicted to bind
about 0.8 kcal/mol more weakly than measured, and those with many contacts about 1.5 more
strongly; when PRODIGY predicts the strongest binding it overshoots by 1.9, and when it
predicts the weakest it undershoots by 1.3. PRODIGY's predictions are spread more widely
than the information in them supports: they separate the complexes more than the
measurements do. This fits the finding that a constant does as well as PRODIGY in MAE.
Part of it is expected whenever predictions correlate weakly with the truth, as in the
antibody-antigen group (R 0.03), because the most extreme predictions are then extreme
mostly through error. The signed errors were preregistered as shown, not as tested, so
this is a description.

### Part B: the head-to-head on PRODIGY's own features (FS1)

All figures in this section come from `scripts/part_b_head_to_head.py`, which writes them to
`results/part_b.csv`. The script was committed before it was run on the hold-out. It scores
the same 48 primary complexes with the same cluster resamples as Part A, so PRODIGY's row
below repeats Part A's figures exactly.

**What it asks.** PRODIGY is two things: a set of features (six contact classes and the two
NIS fractions) and a linear equation that weighs them. If more flexible models given the
same features did clearly better on new complexes, the equation would be what holds
PRODIGY back. Random forest and gradient boosting can use non-linear effects and
interactions between features; ridge has the same linear form as PRODIGY and acts as a
control. FS2, in the next section, then asks whether adding features helps.

**How it was run (`DECISION 16`).** Each model was tuned on all 81 training complexes by
repeated 5-fold cross-validation over a small grid fixed in advance, chosen by MAE, refitted
on all 81, and used once to predict the hold-out. The chosen settings: ridge alpha 2.34;
forest `max_features` 0.67 and `min_samples_leaf` 5; boosting depth 2 with 100 trees, the
lowest number in its grid (see `LIMITATIONS.md`). Nested 5x5 cross-validation on the
training set, which is context only, gives MAE 1.60 for ridge, 1.82 for the forest and 1.89
for boosting.

**Test 2: does any model beat PRODIGY in MAE?** The table gives each model's MAE minus
PRODIGY's, so a negative value means the model is closer to the measured dG. Under
`DECISION 5` and `5a` a difference counts as meaningful if it is at least 0.25 kcal/mol and
its 98.3% interval excludes zero, and as practically the same if the whole interval lies
within +/- 0.25; anything else is unclear.

| Model | MAE minus PRODIGY's, kcal/mol | 98.3% interval | Verdict |
|---|---|---|---|
| Ridge | +0.004 | [−0.121, +0.117] | practically the same |
| Random forest | −0.357 | [−0.899, +0.124] | unclear |
| Gradient boosting | −0.201 | [−0.742, +0.237] | unclear |

No model is shown to beat PRODIGY. Ridge is shown to be practically the same, as expected
of a linear model fitted to the same features. The forest and boosting lean in their own
favour, but their intervals include zero, so they can be called neither better nor the
same.

**Power.** Before the run the 98.3% intervals were expected to be +/- 0.17 to 0.23 kcal/mol
for ridge, 0.36 to 0.43 for the forest and 0.43 to 0.51 for boosting. They came out at
+/- 0.12, 0.51 and 0.49: narrower than expected for ridge, as expected for boosting, and
wider than expected for the forest. Scaled from these widths, the differences the test
would detect with 80% power are about 0.16 kcal/mol for ridge and 0.66 to 0.69 for the
forest and boosting. So the forest's "unclear" means the data could not settle it, not that
there is no difference. In short: on 48 complexes a more flexible model on the same
features is not shown to help, and a gain of up to about 0.9 kcal/mol is not ruled out.

**All metrics.** 95% intervals. The constant predicts the mean measured dG of the 81
training complexes, −10.10 kcal/mol, for every complex (`DECISION 4`); it has no
correlation.

| | Pearson R | Spearman rho | MAE, kcal/mol | RMSE, kcal/mol |
|---|---|---|---|---|
| PRODIGY | 0.462 [0.302, 0.628] | 0.522 [0.286, 0.699] | 2.26 [1.78, 2.81] | 2.79 [2.20, 3.38] |
| Ridge | 0.462 [0.306, 0.628] | 0.541 [0.302, 0.708] | 2.26 [1.79, 2.80] | 2.79 [2.18, 3.40] |
| Random forest | 0.497 [0.283, 0.681] | 0.487 [0.240, 0.684] | 1.90 [1.49, 2.36] | 2.30 [1.83, 2.74] |
| Gradient boosting | 0.459 [0.252, 0.640] | 0.444 [0.190, 0.657] | 2.06 [1.64, 2.52] | 2.44 [1.99, 2.87] |
| Constant | | | 2.21 [1.81, 2.64] | 2.58 [2.13, 3.01] |

**The constant is no worse than PRODIGY.** Predicting −10.10 kcal/mol for every complex
gives an MAE of 2.21 and an RMSE of 2.58, both a little lower than PRODIGY's 2.26 and 2.79.
PRODIGY partly gets the order of the complexes right (R 0.46), but its numbers are on
average no closer to the measured dG than the training mean is. Part A found no consistent
offset in this group (mean signed error +0.09 kcal/mol), so an offset is not the
explanation; whether the predictions are spread too widely has not been checked. The
constant is a reference under `DECISION 4`, not a test: no interval on its difference from
PRODIGY was preregistered, and the MAE intervals overlap widely. Only the forest and
boosting have a lower MAE than the constant.

**This rests on two complexes.** 3VR6 and 3SF4 have 217 and 178 interface contacts, and
the training set stops at 136. They are also PRODIGY's two largest errors in this group
(8.00 and 5.45 kcal/mol). On the other 46 PRODIGY's MAE is 2.07 and the constant's 2.23,
so the order reverses. This was checked after the results were known and is not a reason
to remove them (`LIMITATIONS.md`).

**So does most of the forest's lead (post hoc, 2026-12-26).** The check of 2026-12-26 asked the
same question of the models. `scripts/part_b_influence.py` now computes it for all of them
and writes `results/part_b_influence.csv`, together with the figures of the paragraph
above, which until then no script regenerated. It refits each model exactly as the
head-to-head does, checks its MAE against the committed one, and then leaves out each
cluster in turn, and separately the complexes whose number of contacts lies outside the
training range. That rule is about the features and not the errors, and it selects the
same two complexes.

| FS1 | MAE minus PRODIGY's, all 48 | With one cluster left out, lowest to highest | Inside the training range, 46 complexes | Closer than PRODIGY on |
|---|---|---|---|---|
| Ridge | +0.004 [−0.096, +0.098] | −0.014 to +0.017 | −0.010 [−0.111, +0.088] | 24 of 48 |
| Random forest | −0.357 [−0.793, +0.039] | −0.403 to −0.210 | −0.125 [−0.391, +0.174] | 26 of 48 |
| Gradient boosting | −0.201 [−0.637, +0.168] | −0.247 to −0.044 | +0.031 [−0.198, +0.292] | 23 of 48 |
| Constant | −0.047 [−0.633, +0.497] | −0.131 to +0.081 | +0.166 [−0.331, +0.652] | 22 of 48 |

The brackets are 95% intervals from the head-to-head's cluster bootstrap, with every
prediction held fixed; for the 46, the clusters of those 46 are resampled. They are
narrower than the 98.3% intervals of test 2 above, which remain the preregistered reading.
Every one of them includes zero.

For the forest, boosting and the constant the highest value is the one without 3VR6. Two
thirds of the forest's lead, 66%, comes from 3VR6 and 3SF4: on the other 46 complexes it is
0.125 kcal/mol, half of the 0.25 that `DECISION 5` counts as meaningful, and its interval
reaches from −0.391 to +0.174. Boosting's lead comes from the two entirely and reverses
without them. The forest is closer than PRODIGY on 26 of the 48 complexes, a share of 0.54
[0.39, 0.68], barely more than half. On FS2 the picture is the same: the forest goes from
−0.398 [−0.860, +0.017] to −0.150 [−0.433, +0.159] and boosting from −0.346
[−0.831, +0.063] to −0.089 [−0.378, +0.199]. The 66% has no interval of its own: it is a
ratio whose denominator, the lead on all 48, has an interval that includes zero. So the
shrinking of the lead is a description of these 48 complexes and is not itself shown
to be more than chance.

What the forest's lower MAE mostly reflects, then, is that a forest cannot extrapolate. On
two interfaces far larger than any in the training set it predicts something near the
training range, while a linear model goes on adding binding energy for every contact. That
is a real difference between the two kinds of model, and a reason to distrust PRODIGY
outside the range of interface sizes it was fitted on. It is not evidence that the forest
predicts ordinary complexes better. Test 2 and its verdicts are unchanged, and neither
complex is removed from anything.

**The metrics order the models differently**, which `DECISION 4` requires this file to
say. Best first:

- R: random forest, PRODIGY, ridge, gradient boosting
- rho: ridge, PRODIGY, random forest, gradient boosting
- MAE: random forest, gradient boosting, PRODIGY, ridge
- RMSE: random forest, gradient boosting, ridge, PRODIGY

The differences behind these orders are mostly far smaller than their intervals. MAE is the
primary metric and test 2 above is the result; the orders are reported, not tested.

### Part B: adding features (FS2, exploratory)

The same script and the same run produced these figures, also in `results/part_b.csv`; the
script was committed before the run, and the FS1 figures above came out unchanged in it.

**What it asks.** If the equation is not what holds PRODIGY back, the features might be.
FS2 gives the three models FS1 plus five properties of the interface: mobility (the
B-factor ratio), the fraction of interface residues in loops, resolution, hydrogen bonds
and salt bridges (`DECISION 16`, point 3). Mobility and loops stand in, roughly, for the
flexibility that a contact count ignores. Under `DECISION 5a` the three comparisons on FS2
are a separate family and **exploratory**, because FS2 is the second thing the project
would cut (`DECISION 10`); no primary claim rests on them.

**How it was run.** Exactly as for FS1. The chosen settings: ridge alpha 4.28; forest
`max_features` 0.67 and `min_samples_leaf` 5; boosting depth 1 with 100 trees, the lowest
value in its grid on both counts (see `LIMITATIONS.md`). Nested 5x5 cross-validation on
the training set gives MAE 1.67 for ridge, 1.84 for the forest and 1.93 for boosting, each a
little worse than on FS1 (1.60, 1.82, 1.89). Inside the 81 training complexes, then, the
five added features do not help; this is context, not a test.

**Does any model beat PRODIGY in MAE?** Same reading as test 2, on 98.3% intervals.

| Model | MAE minus PRODIGY's, kcal/mol | 98.3% interval | Verdict | On FS1 |
|---|---|---|---|---|
| Ridge | −0.010 | [−0.168, +0.142] | practically the same | +0.004 |
| Random forest | −0.399 | [−0.978, +0.103] | unclear | −0.357 |
| Gradient boosting | −0.346 | [−0.957, +0.143] | unclear | −0.201 |

The picture is the one FS1 gave. No model is shown to beat PRODIGY; ridge is practically
the same; the forest and boosting lean in their own favour, a little more than on FS1, but
their intervals include zero. The intervals are about as wide as on FS1, +/- 0.15 kcal/mol
for ridge and 0.54 to 0.55 for the forest and boosting, so a gain of up to about
1 kcal/mol is not ruled out. No test of FS2 against FS1 was preregistered, so the shift
from the last column to the second is described here, not tested.

**All metrics.** 95% intervals. PRODIGY and the constant do not use the feature sets, so
their rows repeat the FS1 table.

| | Pearson R | Spearman rho | MAE, kcal/mol | RMSE, kcal/mol |
|---|---|---|---|---|
| PRODIGY | 0.462 [0.302, 0.628] | 0.522 [0.286, 0.699] | 2.26 [1.78, 2.81] | 2.79 [2.20, 3.38] |
| Ridge | 0.434 [0.267, 0.611] | 0.490 [0.217, 0.694] | 2.25 [1.78, 2.78] | 2.76 [2.14, 3.37] |
| Random forest | 0.493 [0.271, 0.682] | 0.445 [0.179, 0.666] | 1.86 [1.43, 2.33] | 2.28 [1.81, 2.72] |
| Gradient boosting | 0.462 [0.249, 0.646] | 0.457 [0.190, 0.683] | 1.91 [1.51, 2.35] | 2.30 [1.83, 2.74] |
| Constant | | | 2.21 [1.81, 2.64] | 2.58 [2.13, 3.01] |

The metrics again order the models differently. Best first:

- R: random forest, gradient boosting, PRODIGY, ridge
- rho: PRODIGY, ridge, gradient boosting, random forest
- MAE: random forest, gradient boosting, ridge, PRODIGY
- RMSE: random forest, gradient boosting, ridge, PRODIGY

**What Part B says so far.** On 48 primary complexes, neither a more flexible model on
PRODIGY's own features nor the same models given five more interface features are shown
to do better than PRODIGY, and the data allow a gain of up to about 1 kcal/mol in either
case. The proxies for flexibility in FS2 produce no visible gain, but that is weak evidence
about entropy: they are rough, mobility is unreliable at poor resolution (`LIMITATIONS.md`),
and Part C is the direct test.

### Part B: the learning curve (exploratory)

All figures in this section come from `scripts/part_b_learning_curve.py`, which writes
`results/learning_curve.csv` and `figures/learning_curve.png`. The script was committed
before it was run.

**What it asks.** Would the models do better with more training data? The head-to-head
uses all 81 training complexes and cannot say. Here every model is trained on 20 random
subsets of 20, 40 and 60 of the 81, and on all 81, and each fit predicts the same 48
primary complexes (`DECISION 16`, point 4, as amended). At each size every model sees the
same subset. "PRODIGY refitted" is PRODIGY's six-term equation fitted afresh by least
squares on the subset; the published PRODIGY is the dashed line.

![Learning curve](figures/learning_curve.png)

**The curve was rescored for `DECISION 20` on 11 December 2026**, and these figures
are on the same scoring as the rest of this file. Its row at 81 complexes is the same
quantity the head-to-head computes, and the two agree to four decimals on all six model
and feature-set combinations: ridge 2.2635 and 2.2503, the forest 1.9028 and 1.8614,
boosting 2.0585 and 1.9143. Two scripts reaching the same number independently is the
check that the renumbering is applied consistently. Over all 427 fits the rescoring moved
MAE by at most 0.016 and R by at most 0.024, and no reading below changed.

One figure below was corrected at the same time but for an unrelated reason: the range of
R from 40 complexes on was given here as 0.43 to 0.50, and is 0.38 to 0.50. Ridge on FS2
has a median R of 0.384 at 40 complexes, in the run before the rescoring as well as the
one after it, so this was a mistake in the text rather than anything the rescoring moved.

Median MAE over the subsets, kcal/mol (published PRODIGY: 2.26). At 81 there is one fit, so
no spread:

| | 20 | 40 | 60 | 81 |
|---|---|---|---|---|
| PRODIGY refitted | 2.39 | 2.28 | 2.30 | 2.25 |
| Ridge, FS1 / FS2 | 2.15 / 2.15 | 2.16 / 2.12 | 2.24 / 2.23 | 2.26 / 2.25 |
| Random forest, FS1 / FS2 | 1.97 / 2.02 | 1.85 / 1.90 | 1.90 / 1.89 | 1.90 / 1.86 |
| Gradient boosting, FS1 / FS2 | 2.12 / 2.23 | 2.01 / 2.02 | 1.91 / 1.91 | 2.06 / 1.91 |

What the figure shows:

- **From 40 complexes on, the curves are close to flat.** Between 40 and 81 the medians
  move by hundredths or without a direction, and every model's R stays between about 0.38
  and 0.50, the lowest being ridge on FS2 at 40 complexes. Within this range, more data of
  the same kind does not visibly help. The curve says nothing about sizes beyond 81, and
  subsets of 60 drawn from 81 overlap
  heavily, so the spread at 60 understates how much a truly new 60 would vary
  (`LIMITATIONS.md`).
- **The refitted equation matches the published one at 81**, MAE 2.25 against 2.26. With
  less data it is a little worse and much more variable.
- **The random forest's MAE is below PRODIGY's at every size**, already at 20 complexes,
  and does not change much with more data, while its R is close to PRODIGY's. One
  possible reading is that its predictions sit closer to the mean, as the constant's do;
  this has not been checked.
- **Ridge gets slightly worse with more data**, from 2.15 to 2.26. A likely reason, not
  checked because the script does not keep the chosen alpha, is that on small subsets
  cross-validation picks stronger shrinkage, which pulls the predictions toward the mean,
  and the mean alone scores 2.21.
- **Boosting on FS1 rises from 1.91 at 60 to 2.06 at 81.** The 81 is a single fit and lies
  inside the spread of the 60s (1.83 to 2.30), so this is more likely one draw than a
  trend.
- **R is slightly lower on FS2 than on FS1** for all three classes, most for ridge and at
  small sizes, in line with FS2 not helping inside the training set.

In four of the 427 fits the forest predicts the same value for all 48 complexes, so R is
undefined in three of them and about 1e-16 in the fourth: on 20 complexes, cross-validation chose `min_samples_leaf` 10, with which no
tree can split, and the forest returns about the subset's mean. The three with an
undefined R are left out of the R medians and the figure, the fourth is kept
(`LIMITATIONS.md`).

### Part C: predicting PRODIGY's error from interface properties

All figures in this section, except the ten-feature run below, come from
`scripts/part_c_error_model.py`, which writes them to
`results/part_c.csv`, the per-fold figures to `results/part_c_folds.csv` and every
out-of-fold prediction to `results/part_c_predictions.csv`. The script was committed before
it was run on the hold-out. A random forest predicts the absolute error
|dG_pred - dG_exp| from the eight features of `DECISION 7`, in repeated nested
cross-validation split by cluster: 5 outer folds, 5 repeats, 5 inner folds for tuning.

The preregistered subset is the X-ray structures of the analysis set at 2.5 A or better,
221 complexes in 186 clusters, of which 162 are antibody-antigen and 35 primary. Until
2026-12-22 this read 219 complexes, because three X-ray structures were left out of the
subset by mistake; see the correction below.

| Run | Endpoint, within-type rank correlation | 5th percentile | 95% interval |
|---|---|---|---|
| Primary, mobility = B-factor ratio | −0.066 | −0.176 | [−0.197, +0.071] |
| Robustness check, mobility = loop fraction | −0.157 | −0.266 | [−0.290, −0.016] |
| 3.0 A sensitivity subset, 379 in 320 | +0.007 | −0.086 | [−0.105, +0.117] |

**Verdict on the preregistered subset: not shown to be predictable.** The endpoint does not
clear zero, and an effect of rho 0.17 (221 complexes) to 0.19 (186 clusters) would have
been found with 80% power, so this is a null with power behind it rather than an absence of
data. (That figure assumes an endpoint that sits at zero when there is nothing to find. It
sits at about −0.06, as the paragraph on pooling below shows, so the detectable effect is
larger than stated by roughly that much.) The secondary R^2 against a model that predicts each complex type's mean error is
−0.075 [−0.170, +0.013]: the forest is not better than that baseline. On the 35 primary
complexes alone the Spearman correlation is +0.104 [−0.214, +0.371], where only an effect
above rho 0.42 would have been visible, so that subset settles nothing either way.

**Only the complex type carries weight.** Permutation importance is the rise in squared
error when one feature is shuffled, averaged over the 25 outer folds, with cluster-bootstrap
intervals (`DECISION 6b`). Direction is the partial dependence from the 25th to the 75th
percentile, averaged over folds.

| Feature | Importance, (kcal/mol)^2 | 5th percentile | Direction |
|---|---|---|---|
| Complex type | +0.413 | +0.199 | — |
| Interface mobility (B-factor ratio) | +0.091 | −0.002 | −0.032 |
| NIS apolar | +0.056 | −0.006 | +0.053 |
| Charged-charged fraction | +0.032 | −0.024 | −0.385 |
| NIS charged | +0.025 | −0.022 | +0.121 |
| Interface contacts | +0.005 | −0.030 | −0.095 |
| Resolution | −0.008 | −0.045 | −0.005 |
| Apolar-apolar fraction | −0.076 | −0.210 | −0.064 |

Complex type is the one feature with a clear effect, and Part A had already shown what it
contains: TCR-pMHC complexes carry a far larger error than the other two types. So the
model's one usable statement is something this project knew before Part C ran. Reading the
other importances is of limited use anyway when the model as a whole is no better than its
baseline (`LIMITATIONS.md`).

**Section 6.2's prediction: not supported.** The preregistration predicted that a more
mobile interface carries a larger error, because the contact model ignores the entropic
cost of rigidifying it. The B-factor ratio's importance does not clear zero: +0.091 with a
5th percentile of −0.002, which under `DECISION 6b` fails the first of the two conditions,
so the direction never comes into it. The robustness check of section 5.3, with loop
fraction in place of the B-factor ratio, gives mobility an importance of −0.044 that does
not clear zero either, so the two proxies agree on the verdict. Both directions are
negative, −0.032 and −0.078, which is the opposite of what was predicted, but on a feature
of no established importance that is a description and not a finding.

**The 3.0 A subset no longer disagrees about the endpoint.** The preregistered sensitivity
subset of `DECISION 3` admits structures down to 3.0 A, which gives 379 complexes in 320
clusters. There the endpoint is +0.007 with a 5th percentile of −0.086, so it does not
clear zero either and the two subsets now read the same way. Until the hold-out was
rescored under `DECISION 20` this subset did disagree: it gave +0.100 with a 5th percentile
of **+0.0007**, positive by the preregistered rule by seven ten-thousandths. That margin
did not survive the rescoring, and nothing was tuned to make it fall — the only change was
the fix to the tool's handling of insertion codes, made for unrelated reasons
(`LIMITATIONS.md`). The R^2 on the larger subset is −0.030 [−0.110, +0.041], so the forest
predicts no better than each type's mean error there either, as it did not when the ranking
had looked positive. Section 6.2's verdict does not change on it: mobility's importance is
+0.027 with a 5th percentile of −0.016.

**The ten-feature sensitivity set of `DECISION 7` reads the same way.** `DECISION 7` adds
two features to the eight, contact cluster count and contact density, and promises to
report the run "whatever it shows, beside the primary set and never in its place". Both
features were defined only on 15 December 2026, after every result above was known and
before either had been computed for any complex (`DECISION 7`, dated addition). Contact
density is the number of contacts per 100 A^2 of buried surface (freesasa, probe 1.4 A);
the cluster count is the number of connected groups of interface C-alpha atoms joined at
8 A, a convention that was not tuned and is not varied. They are computed by
`scripts/sensitivity_features.py`, for all 379 complexes of the analysis set with no
failures, and the run is `scripts/part_c_ten_features.py`: the primary run with these two
columns added and nothing else changed. It writes `results/part_c_ten_features.csv`, the
per-fold figures to `results/part_c_ten_features_folds.csv` and the out-of-fold predictions
to `results/part_c_ten_features_predictions.csv`.

| Figure, preregistered subset, 221 in 186 | Eight features | Ten features |
|---|---|---|
| Endpoint, within-type rank correlation | −0.066 [−0.197, +0.071] | −0.034 [−0.155, +0.090] |
| 5th percentile of the endpoint | −0.176 | −0.136 |
| R^2 against each type's mean error | −0.075 [−0.170, +0.013] | −0.057 [−0.145, +0.019] |
| 35 primary complexes, Spearman | +0.104 [−0.214, +0.371] | +0.193 [−0.096, +0.428] |
| Importance of the B-factor ratio, 5th percentile | +0.091, −0.002 | +0.049, −0.025 |

The endpoint is still not positive (its 5th percentile is below zero), section 6.2 is still
not supported, and the two sets differ by less than their intervals. Neither new feature
clears zero: the cluster count has an importance of −0.002 with a 5th percentile of
−0.006, so it slightly hurts the forest. Contact density, which did not clear zero before
the correction of 2026-12-22 (+0.037, 5th percentile −0.004), now does by a hair: +0.045
with a 5th percentile of +0.004 and a positive direction. That is a property of the
fitted forest in a sensitivity run and not a verdict. Section 6.2 is about mobility, whose
importance here is +0.049 with a 5th percentile of −0.025, and a 5th percentile this close
to zero crossed it when two complexes were added. Complex type is also above zero
(+0.398, 5th percentile +0.189).
The cluster count has little to work with: it is 1 for 255 of the 379 complexes, and 2 to 4
for 123 more, and one primary complex has 10. That follows from the definition fixed in
advance and was not a reason to change it. Nothing was chosen between the two sets, and
the primary set remains the one the conclusions rest on; the ten-feature run only
confirms that the null result does not come from having left those two properties out.

**The endpoint reads low because the folds are pooled (post hoc, 2026-12-26).** The
endpoint pools the out-of-fold predictions of the five test folds before ranking them. If a
test fold happens to hold larger errors than average, the training folds hold smaller ones,
and a model that has learned the level of the error predicts a little lower for exactly
that fold. That alone produces a negative correlation, with no information about any one
complex. The check of 2026-12-26 found this. `scripts/part_c_pooling_check.py` measures it
on the saved predictions, fitting nothing, and writes `results/part_c_pooling_check.csv`.
The baseline of the secondary R^2, each type's mean error in the training folds, is a
constant inside every fold and type; its endpoint is −0.215 on the preregistered subset and
−0.151 on the 3.0 A subset. So zero is not where a model that knows nothing lands on this
scale.

| Run | Endpoint | The same forest with no information, 5th to 95th percentile | Forest inside type and test fold |
|---|---|---|---|
| Primary | −0.066 | −0.061 [−0.105, −0.018] | +0.001 |
| Loop fraction | −0.157 | −0.062 [−0.107, −0.018] | −0.105 |
| 3.0 A subset | +0.007 | −0.028 [−0.065, +0.008] | +0.038 |
| Ten features | −0.034 | −0.059 [−0.104, −0.013] | +0.017 |

The third column shuffles the forest's predictions among the complexes of one type in one
test fold, 2 000 times. That removes whatever the forest knows about single complexes and
keeps the level each fold predicts, so it shows where this forest would land with no
information. The fourth column is a different quantity: the rank correlation computed
inside each type and test fold and then averaged, which pooling cannot reach. Neither
replaces the endpoint, and the rule of `DECISION 6a` is unchanged.

Four things follow. On the preregistered run the endpoint, −0.066, is what a forest with no
information scores, −0.061. The null stands, and its minus sign means nothing. Second, the
test was stricter than the preregistration intended, by about 0.06 on the preregistered
subset and 0.03 on the larger one, so the upper ends of the intervals understate the room
left for a weak ordering by about that much. Third, on the 3.0 A subset the endpoint sits
at the upper edge of the shuffled range: 5.7% of the shuffles reach it, and 5.0% reach the
inside-fold figure of +0.038. That is not a positive result. The preregistered rule says
not positive; the shuffles ignore clusters of near-copies, which makes their range too
narrow; and this subset has crossed zero and come back before. But it is the one place
where "no ordering at all" is less secure than this section said before this check. Fourth,
the loop-fraction run goes the other way: its endpoint is below all 2 000 shuffles, and
inside folds it is −0.105, so with the loop fraction in the model the forest orders the
complexes of a fold slightly worse than chance. Its interval lying below zero is therefore
not only the pooling. No meaning is attached to it.

The honest reading is that no ordering of the errors is detectable, and that the intervals
leave room only for a weak one: on the preregistered subset the interval ends at about
+0.07 and on the 3.0 A subset at about +0.12, and because the endpoint reads low, the room
actually left is nearer +0.13 and +0.15. Before the
`DECISION 20` rescoring both point estimates were positive and this paragraph read that a
weak ordering may exist; the preregistered one is now slightly negative and the 3.0 A one
is +0.007, indistinguishable from zero, so the data no longer point to an ordering at
all. Either way the quantity is far too small to be useful.

*Regrouped 2026-12-09.* Unlike Part A, Part C's point estimates move under `DECISION 14a`,
because the outer and inner folds are split by cluster and there were then 320 clusters
rather than 297. No verdict changed at that point: the endpoint went from +0.026 to +0.052,
both short of zero; section 6.2 was not supported on either proxy before or after; and the
two resolution subsets, which disagreed before, still disagreed. The B-factor ratio's
importance had been +0.145 with a 5th percentile of +0.022, which made it "important but
pointing the wrong way"; after the regrouping it was +0.126 with a 5th percentile of
−0.0003, so it was simply not established as important, and that earlier phrasing was
withdrawn.

*Rescored 2026-12-10 under `DECISION 20`.* Every figure in this section moved again,
because the hold-out was rescored on structures PRODIGY no longer truncates, which changes
the very errors the forest is fitted to. The verdicts on the preregistered subset are
unchanged: the endpoint does not clear zero, and section 6.2 is not supported on either
proxy. Three things did change. The endpoint went from +0.052 to −0.086, so it is now
negative rather than merely short of zero. The 3.0 A subset stopped disagreeing, as
described above. And the importances thinned out: after `DECISION 14a` both the number of
interface contacts (+0.134, 5th percentile +0.033) and NIS apolar (+0.140, +0.048) cleared
zero, and neither does now — only complex type still does, with NIS charged on the 3.0 A
subset alone. Those were features of the fitted forest rather than statements about
PRODIGY's error, for the reason given above, and the same caution applies to their
disappearance.

*Corrected 2026-12-22.* Three antibody-antigen complexes, 3L5Y, 3RVV and 3RVW, were left
out of both resolution subsets by mistake. The source table has no structure method for
them, and the subset filter read a blank as "not X-ray"; their files all state
X-RAY DIFFRACTION. `scripts/build_holdout.py` now fills a blank from the structure file's
own header (three cells of `results/holdout.csv`), so the subsets are 221 complexes at 2.5 A
and 379 at 3.0 A, with the clusters unchanged at 186 and 320. The figures in this section
were rerun. No verdict changed: the endpoint went from −0.086 to −0.066 (5th percentile
−0.196 to −0.176), the loop-fraction check from −0.178 to −0.157, and the 3.0 A subset
from −0.007 to +0.007 (5th percentile −0.100 to −0.086); section 6.2 is not supported on
both proxies and on the 3.0 A subset, as before. Two details moved: the 3.0 A point
estimate is now slightly positive, with its 5th percentile still below zero, and in the
ten-feature run contact density's importance now clears zero (above). Nothing was tuned;
the subset rule is that of `DECISION 3`, and the old and new figures are both given here.

### Part C: a measured entropic term instead of a structural proxy (exploratory)

All figures in this section come from `scripts/part_c_entropy.py`, which writes them to
`results/part_c_entropy.csv` and the fate of every ITC complex to
`results/part_c_entropy_log.csv`. The enthalpies it reads are curated in
`data/itc_enthalpy.csv`: one row per complex with the value, the temperature it was
measured at, the paper and the place in that paper. `DECISION 17` and `DECISION 17a` were
both committed and pushed before any enthalpy entered a calculation, but the script itself
was committed only after it ran, which departs from this project's usual order
(`LIMITATIONS.md`).

Both structural proxies came back unsupported, so the preregistration added one test of the
same hypothesis against a measured quantity: on the complexes whose affinity was determined
by isothermal titration calorimetry, -T*dS* = dG_exp - dH, with dH read from the paper the
affinity record cites.

Of the 50 ITC complexes in the analysis set, 32 in 30 clusters reach the endpoint. The
other 18 are logged with a reason: one TCR-pMHC complex dropped for want of a within-type
rank, 5 papers that report no dH at all, 4 that print it only as a curve, 3 whose paper
measured by surface plasmon resonance although the database records ITC, and 5 whose value
the paper itself makes doubtful. No complex was lost to the 2 K temperature rule; the
largest gap found was 0.15 K.

| | Value | 5th percentile | 95% interval |
|---|---|---|---|
| **Endpoint: partial correlation of -T*dS* with the error, dG_exp held fixed** | **+0.163** | −0.207 | [−0.267, +0.526] |
| Beside it: the same correlation with no control | +0.142 | −0.217 | [−0.278, +0.517] |
| Beside it: correlation of dG_exp with the error | +0.037 | −0.302 | [−0.359, +0.432] |

**Not positive.** The sign agrees with the prediction, and so differs from the B-factor
ratio, but the interval is far too wide to read anything into that. At 32 complexes in 30
clusters only an effect above rho 0.46 to 0.48 would have been found with 80% power, so a
weak or moderate relationship is not ruled out. The pre-specified sensitivity run that adds
the 5 doubtful values back gives +0.133 [−0.246, +0.475] on 37 complexes: the same picture.

The control mattered little here, because dG_exp and the error are themselves nearly
uncorrelated (+0.037), so the partial correlation and the uncontrolled one nearly coincide. This is
exploratory under `DECISION 10`, and the published objections recorded in section 5.8
before it ran — chiefly that the errors in measured dH and T*dS* are large and correlated —
are not answered by it.

### The methods the authors excluded (DECISION 1, secondary comparison)

`DECISION 1` pre-specified a secondary comparison inside SKEMPI v2.0: PRODIGY on the
complexes measured by the methods its authors dropped, against the methods they kept, with
a floor of 15 clusters per group. What was compared and how the set is cut were fixed on
15 December 2026, before any complex of the set was scored (dated addition to
`DECISION 1`). `scripts/build_secondary_set.py` assembles it, with the primary build's own
filters, and writes `results/secondary_set.csv`, `results/secondary_groups.csv` and
`results/secondary_filter_log.csv`.

| Group | After the metadata filters | After the structural filters | After the benchmark sequence filter | Clusters |
|---|---|---|---|---|
| IASP (inhibition assay) | 36 | 36 | 12 | 9 |
| FL (fluorescence) | 11 | 9 | 8 | 8 |
| RA (radioactivity) | 7 | 7 | 3 | 3 |
| ELISA | 2 | 2 | 2 | 2 |
| Reliable comparator (SPR, ITC, SP) | — | — | 97 | 80 |

**No excluded group clears the floor, so none was scored and nothing was compared.** The
largest, the inhibition assays, ends at 12 complexes in 9 clusters; fluorescence at 8,
which `DECISION 1` had already said might not make it. By the rule fixed in advance, a
group below the floor is listed with its count and not analysed, and the floor is not
relaxed. Of the 56 excluded-method codes that passed the metadata filters, 29 were
removed because they match a benchmark complex on both sides at 90% (`DECISION 14`): 24
of the inhibition assays, 4 radioactivity and 1 fluorescence. Three complexes of the
existing analysis set that have a SKEMPI row were left out of the comparator because their
rows mix a reliable and another method (1AO7, 2BDN, 2OI9); 13 pool rows of 3 codes were
mixed in all. No prediction exists for any excluded group, so the README cannot say whether
the authors' exclusion of these methods was justified; this data cannot decide it.

### Where these numbers sit in the published record

Checked against the original papers rather than secondary descriptions.

**PRODIGY outside its own benchmark.** Romero-Molina et al. 2022 report R = 0.74 on the
79-complex benchmark of the original paper, quoted from it rather than re-measured, and
R = 0.31 with MAE 2.5 on 90 complexes from PDBbind v2020. A fall out of sample is therefore
already published, and the original paper's own cross-validation (R = 0.67, Supplementary
file 3) had shown a first part of it. What this project adds is a hold-out with the overlap
removed by sequence rather than by PDB code, split by complex type, with intervals and a
stated detectable effect.

Zhao and Saha 2026 ran PRODIGY v2.4.0 with default settings as the baseline for their own
graph model, on a 98-complex external test set drawn from PPB-Affinity, and report r = 0.15
and RMSE 3.68 kcal/mol for it. The sentence that gives the figure is about the test
complexes most similar to *their* training set, and the main text does not make clear
whether 0.15 is for that bin or for all 98. The paper does not say whether any of the 98
overlap PRODIGY's training set, and it does not split by complex type. Read in the PubMed
Central full text on 2026-12-26; the supporting information was not read.

**Antibody-antigen.** Guest et al. 2021 assembled 67 antibody-antigen complexes, 51 of them
with a measured dG, and correlated 20 scoring functions and interface descriptors against
those values. The best was Rosetta REF15 at r = 0.46; interface size reached only r = 0.17,
and 14 of the 23 terms in their Table S8 do not clear p = 0.05 at n = 51. That
structure-based predictors do poorly on this class is therefore published.

PRODIGY is named in their Methods among the tools run, but it appears in neither Figure 8
nor Table S8 nor the text, so no correlation for it on antibody-antigen complexes appears
to have been published. Why it is absent is not stated, and is not guessed at here. The
figure above, R = 0.03 [−0.13, +0.19] on 277 complexes in 240 clusters, appears to be the
first, and it falls below the simplest descriptors in their table — interface size 0.17
(as printed in their text; DCOMPLEX 0.16 and VDW 0.12 are from their Table S8, not re-read
when the text was checked on 2026-12-25) — which are the nearest things there to a contact count. The two
sets are not directly comparable: theirs is 51 complexes with its own spread of dG, and at
the spread of this project's antibody group a correlation near 0.48 would be expected from
spread alone. 19 of the 42 complexes with affinities in their published table are in this
project's analysis set, and none of those 42 is in PRODIGY's training set.

**TCR-pMHC.** No published evaluation of **PRODIGY** on TCR-pMHC complexes was found. The
model was never fitted on one: the 81 training complexes contain no TCR-pMHC complex, and
of the 122 the original paper starts from it describes 10 as antibody-antigen and names no
TCR category at all. That paper reports neither a breakdown of accuracy by class nor any
statement about where the model should not be used. One MHC-containing complex is in the
81 — 1AKJ, the CD8 coreceptor with HLA-A2, filed as miscellaneous — and it is discussed
below.

Other structure-based functions **have** been put to this class, and the claim here is
narrower than "nobody has looked". Pierce and Weng (2013) scored 22 TCR-pMHC complexes
with Rosetta, ZAFFI, ZRANK and the ACE potential and report correlations of 0.73 to 0.79.
Their figure plots *scores* against measured affinity with a best-fit line drawn for each
function, so the quantity measured is how well a score orders these complexes once it has
been calibrated on them; an offset cannot survive fitting a line, and no error in kcal/mol
is reported. Five of the 22 are engineered high-affinity mutants, which widen the range a
correlation is read over. Borrman et al. (2017), introducing ATLAS, state outright that
"no correlation was found between experimental and predicted dGs ... using the Rosetta
modeling software's standard scoring function", and then fit eight Rosetta energy terms
*on TCR-pMHC data itself*, reaching r = 0.65 by leave-one-out and r = 0.45, RMSE 1.52
kcal/mol, when every entry sharing a template structure is held out together.

So the published picture is: an off-the-shelf scoring function is already known to fail
here, and a function fitted on the class can reach r ≈ 0.45 out of sample. What has not
been reported is the **size and sign of the error in kcal/mol** for a general-purpose
predictor used as its authors intend — which neither a fitted line nor a model trained on
the class can show. The systematic overprediction reported above, 53 of 54 complexes
predicted to bind more strongly by 4.6 kcal/mol, is that missing quantity, and it rests on
the fewest clusters of anything here.

Borrman et al.'s drop from 0.65 to 0.45 on holding out whole complexes is also a published
precedent for the effect Part A measures, in a different setting.

### Inside the training set

None of this involves the hold-out.

The original paper reports its correlations as negative, since more contacts mean a more
negative dG. This project works with absolute dG, so the same relationship appears as
+0.737. Only the convention differs.

**Reproduction.** Running PRODIGY over its own 81 training complexes matches the published
values on all seven criteria fixed beforehand: all six contact classes agree exactly on 81
of 81 complexes, the worst NIS disagreement is 0.24 percentage points, the median dG
disagreement is 0.000 kcal/mol and the worst is 0.100, and the overall R is 0.738 against
a published 0.737.

**Optimism in the published figure.** In-sample 0.737, leave-one-out 0.654, repeated
4-fold 0.636. The published fit also selected its features on these complexes, which the
refit does not repeat, so this is a lower bound.

The authors measured this themselves, which this file did not say until 2026-12-26.
Supplementary file 3 of the paper reports fourfold cross-validation of the final model,
repeated ten times: mean R 0.74 on the training folds and 0.67 on the held-out folds, with
a standard deviation of 0.02 over the repeats. The main text says the cross-validation was
done, points to that file, and quotes only −0.73. The 0.636 above is the R of the four test
folds pooled into one vector. Averaging the R of each fold instead, which the layout of the
supplement suggests the authors did, gives 0.650 on the same splits, with repeats from 0.604
to 0.698. Their splits are not published, so the last 0.02 cannot be traced; it is inside
the spread of the repeats. The supplement's caption in the article promises an RMSE as well,
but the file holds only R.

**Correlation depends on composition.** Antibody-antigen complexes in the training set
span a narrower range of measured affinity than the rest: SD 1.07 against 2.87, a ratio of
2.68 with a bootstrap 95% CI of [1.99, 4.46]. Their mean absolute error is lower, not
higher. In the candidate pool for the hold-out, 63% of complexes come from SAbDab alone,
against 15% antibody in the training set, so one pooled correlation would mix a model
effect with a composition effect. The hold-out is split by complex type for that reason.

**The one MHC complex in the training set behaves like the TCR-pMHC group.** Two of the 81
carry a piece of an MHC: 1AKJ, the CD8 coreceptor bound to HLA-A2, and 1DE4,
beta-2-microglobulin with the transferrin receptor. Neither is a TCR-pMHC complex, so the
statement above stands. But against the line of section 3.7, 1AKJ sits 5.21 kcal/mol weaker
than its 73 interface contacts predict — **the most positive residual of all 81**, against a
spread of 2.24 — while 1DE4, which has no peptide-binding groove in play, is unremarkable
at +0.24. The TCR-pMHC offset that this line predicts on the hold-out is 4.11; the measured one is 4.60. One complex is an anecdote
and not evidence, but the pattern section 3.7 reports was already sitting inside PRODIGY's
own training data as its largest outlier in that direction, and this is recorded rather
than left for a reader to find.

**A finding that turned out to be built in.** All 8 complexes the training set files as
non-cognate (NC) are predicted to bind more strongly than measured: mean signed error +1.97
kcal/mol above the rest, bootstrap 95% CI [+0.93, +3.17]. It was first recorded as a
hypothesis for the hold-out. Checking the source showed what the class is: Kastritis et al.
2011 pair closely related complexes and label the weaker binder of each pair noncognate.
The two members of a pair look alike to a contact model, so the weaker one is overpredicted
and the stronger one underpredicted, whatever else is true. The finding follows largely from
that definition, and the hold-out test was withdrawn before it ran (`DECISION 8a`).

### Two things to get right about the published model

Both were checked against the original paper rather than secondary descriptions.

The model was fitted on 81 complexes, not 144. The benchmark holds 144; 122 remain after
removing ambiguous affinities and interface gaps; 81 remain after removing unreliable
measurement methods. Training a comparison model on 144 would give it more data than the
baseline had.

Use Equation 2, not Table 3. The two disagree in the third and fourth decimal place, and
Equation 2 reproduces the published predictions to within 0.05 kcal/mol, which is the
rounding of the published column. One secondary rendering prints the `%NIS_charged`
coefficient as 0.3810 instead of 0.13810, which costs several kcal/mol.

## Running it

```bash
python -m venv .venv
.venv/Scripts/python -m pip install -r requirements.txt   # Windows
# freesasa has no wheel for Python 3.14 and builds from source, so a C compiler is needed

.venv/Scripts/python run_all.py                  # every number and figure, from the raw data up
```

`run_all.py` holds the 33 scripts in the only order their inputs allow, runs them one
after another, times each, and stops at the first failure rather than carrying on with
stale inputs. It refuses to start if its list and `scripts/` disagree, so a script added
without a place in the pipeline is caught rather than silently skipped.

```bash
.venv/Scripts/python run_all.py --list           # the plan, and what each step costs
.venv/Scripts/python run_all.py --from part_a_holdout     # carry on after a failure
.venv/Scripts/python run_all.py --only part_a_holdout stratification
.venv/Scripts/python run_all.py --skip part_b_learning_curve
```

Thirty-five steps: two of the 33 scripts run twice, `build_holdout` and `part_a_holdout`,
each once on the structures as deposited and once on the renumbered ones (`DECISION 20`).

A full run takes the better part of a day, nearly all of it in three steps: the Part B
head-to-head (about 2 hours), its learning curve (about 5 hours) and the Part C error
model (several). Everything else together is under an hour. The four quickest scoring
steps were rerun through `run_all.py` after it was written and reproduced
`results/part_a.csv`, `results/stratification.csv`, `results/strata.csv`,
`results/part_a_offset.csv`, `results/part_c_entropy.csv` and
`results/part_c_entropy_log.csv` byte for byte.

Two raw files cannot be fetched automatically, and `download_data.py` says so rather than
pretending otherwise: the eLife supplement and the Kastritis benchmark table are both
behind publisher protections that refuse scripted requests. Checksums for both are
recorded.

Until 2026-12-26 a third file could not be fetched by the script either, although it was
listed as automatic: the PRODIGY structure archive. The server sends it gzip-encoded in
transit; a browser undoes that and saves the tar file the checksum was recorded from, but
the script saved the compressed bytes, which can never match. A clean run during the check
of 2026-12-26 found it. `download_data.py` now undoes the encoding. The fix was tested
against a local server sending the same file the same way, not by a fresh download, and a
complete run of `run_all.py` from an empty disk on a second machine has still not been done.

One automatic file cannot be fetched again in the same form: SAbDab2 serves only its
current summary, which changes weekly, so a later download fails the recorded checksum and
is set aside rather than used. Reproducing `DECISION 11a` exactly needs the 2026-11-28
snapshot.

`data/raw/` is not committed; everything else regenerates from the scripts above. No GPU
is used anywhere.

## Layout

```
PREREGISTRATION.md    the analysis, fixed before results existed
LIMITATIONS.md        what this project cannot conclude, and why
run_all.py            the 33 scripts in order; regenerates everything
data/
  kastritis2011_exclusion_set.txt   143 PDB codes excluded from the hold-out
  tcr_chain_mapping.csv             TCR-pMHC chains read from the structures
  complex_types.csv                 complex type per hold-out entry (DECISION 11a)
  other_method_lookup.csv           methods looked up for "Other" complexes (DECISION 1b)
  itc_enthalpy.csv                  dH read from the affinity papers of the ITC complexes (DECISION 17)
  raw/                              not committed; fetched by download_data.py
  structures/                       not committed; downloaded or unpacked by the scripts
results/              tables regenerated by the scripts
figures/              figures regenerated by the scripts
scripts/              one script per question; each prints the numbers it supports
docs/
  methods_results_draft.md          working draft of a methods and results text
```

## Method notes

The analysis was written down before any result existed. `PREREGISTRATION.md` was
committed and pushed before the model was run, and the git history shows the order. The
reproduction criteria were fixed before the reproduction ran, and the hold-out design
before the hold-out was built. Changes go in their own commits with a reason, logged at
the end of that file.

Every number in the documents is regenerated by a committed script. This caught a real
mistake: one script was still subtracting 81 complexes where it should have subtracted
144, which had left 19 benchmark members inside the candidate pool. It surfaced only
because the document and the script had to agree.

Results are reported with confidence intervals, including null ones. Where a comparison
has too little power to settle something, the detectable difference is given instead of a
verdict.

Known weaknesses are recorded in `LIMITATIONS.md` as they come up, each marked measured,
anticipated or unverified. Nothing marked unverified appears in this file.

## Sources

- Vangone A, Bonvin AMJJ. *Contacts-based prediction of binding affinity in
  protein-protein complexes.* eLife 2015;4:e07454. The model being audited. Its
  Supplementary file 3, doi:10.7554/eLife.07454.014, holds the authors' own fourfold
  cross-validation, R = 0.67 on the held-out folds.
- Kastritis PL, Moal IH, Hwang H, Weng Z, Bates PA, Bonvin AMJJ, Janin J. *A
  structure-based benchmark for protein-protein binding affinity.* Protein Science
  2011;20:482-491. The 144-complex benchmark, used here as the exclusion set.
- Liu H, Chen P, Zhai X, Huo KG, Zhou S, Han L, Fan G. *PPB-Affinity: Protein-Protein
  Binding Affinity dataset for AI-based protein drug discovery.* Sci Data
  2024;11(1):1316, doi:10.1038/s41597-024-03997-4. Zenodo record 14271435, CC-BY-4.0.
  The candidate pool for the hold-out.
- `prodigy-prot` 2.5.1, the maintained implementation of the model, and `prodigy-cryst`
  2.0.0 (PRODIGY-CRYSTAL), recorded for `DECISION 12`.
- SAbDab2 and STCRDab, the Oxford Protein Informatics Group's structural antibody and
  T-cell receptor databases, for complex type (`DECISION 11a`).
- Geng C et al. Protein Eng Des Sel 2016, doi:10.1093/protein/gzw020. Table I defines
  the measurement-method codes SKEMPI uses.
- Guest JD, Vreven T, Zhou J, Moal I, Jeliazkov JR, Gray JJ, Weng Z, Pierce BG. *An
  expanded benchmark for antibody-antigen docking and affinity prediction reveals insights
  into antibody recognition determinants.* Structure 2021;29:606-621.e5,
  doi:10.1016/j.str.2021.01.005. The only independent benchmark of affinity predictors on
  antibody-antigen complexes found; Figure 8 and Table S8 are the comparison used above.
- Romero-Molina S, Ruiz-Blanco YB, Mieres-Perez J, Harms M, Munch J, Ehrmann M,
  Sanchez-Garcia E. *PPI-Affinity: a web tool for the prediction and optimization of
  protein-peptide and protein-protein binding affinity.* J Proteome Res 2022;21:1829-1841,
  doi:10.1021/acs.jproteome.2c00020. Table 1 is the source of the 0.74 against 0.31 figures.
- Zhao Q, Saha A. *Learning protein-protein binding free energies from interface graphs
  and physicochemical descriptors.* ACS Phys Chem Au 2026;6(5):1012-1017,
  doi:10.1021/acsphyschemau.6c00060. PRODIGY v2.4.0 as a baseline on 98 external complexes
  from PPB-Affinity, r = 0.15.
- Chodera JD, Mobley DL. *Entropy-enthalpy compensation: role and ramifications in
  biomolecular ligand recognition and design.* Annu Rev Biophys 2013;42:121-142,
  doi:10.1146/annurev-biophys-083012-130318. Recorded in section 5.8 as an objection to
  decomposing dG, before the measured-entropy check ran.
- Marillet S, Boudinot P, Cazals F. *High-resolution crystal structures leverage protein
  binding affinity predictions.* Proteins 2016;84:9-20, doi:10.1002/prot.24946. Reports
  that interface flexibility and the difficulty of affinity prediction do not correlate.
- Sun Z, Liu Q, Qu G, Feng Y, Reetz MT. *Utility of B-factors in protein science.* Chem Rev
  2019;119:1626-1665, doi:10.1021/acs.chemrev.8b00290. Why raw B-factors need normalizing
  before they are read as flexibility, which is what section 5.4 does.
- Pierce BG, Weng Z. *A flexible docking approach for prediction of T cell
  receptor-peptide-MHC complexes.* Protein Sci 2013;22:35-46, doi:10.1002/pro.2181. The
  only evaluation found of structure-based scoring functions on a set of TCR-pMHC
  complexes with measured affinity; scores against affinity with a fitted line, n = 22.
- Borrman TM, Cimons JM, Cosiano M, Purcaro MJ, Pierce BG, Baker BM, Weng Z. *ATLAS: a
  database linking binding affinities with structures for wild-type and mutant TCR-pMHC
  complexes.* Proteins 2017;85:908-916, doi:10.1002/prot.25260. Source of 24 of the
  TCR-pMHC affinities used here, and of the only published statement that an off-the-shelf
  scoring function shows no correlation on this class.
- Kastritis PL, Bonvin AMJJ. *Are scoring functions in protein-protein docking ready to
  predict interactomes?* J Proteome Res 2010;9:2216-2225, doi:10.1021/pr9009854. Nine
  scoring functions on that paper's own benchmark of 81 complexes, not the 81 PRODIGY was
  fitted to, which are a cleaned subset of the 144 of Kastritis et al. 2011; published five
  years before PRODIGY, and stratified by measurement method and affinity range, not by
  functional class. A correction to the article appeared in J Proteome Res 2011;10:921.
- Vreven T, Hwang H, Pierce BG, Weng Z. *Prediction of protein-protein binding free
  energies.* Protein Sci 2012;21:396-404, doi:10.1002/pro.2027. A nine-term linear
  function reaching r = 0.63 on 144 complexes under leave-one-out cross-validation, which
  is the fairest published comparator for PRODIGY's resampled 0.65.
- Vreven T, Moal IH, Vangone A, Pierce BG, Kastritis PL, Torchala M, Chaleil R,
  Jimenez-Garcia B, Bates PA, Fernandez-Recio J, Bonvin AMJJ, Weng Z. *Updates to the
  integrated protein-protein interaction benchmarks: docking benchmark version 5 and
  affinity benchmark version 2.* J Mol Biol 2015;427(19):3031-41,
  doi:10.1016/j.jmb.2015.07.016. On the entries added to the affinity benchmark (the text gives no n for this figure, but
  the section evaluates the new cases; the benchmark as a whole has 179), buried surface
  area "does not correlate well with binding energy (r = -0.16), even for the rigid
  complexes (I-RMSD < 1.0 A, r = -0.28)", and a minimal linear model combining it with
  I-RMSD reaches only r = 0.31. The source of the r = -0.16 quoted in section 3.7.
- Dias R, Kolaczkowski B. *Improving the accuracy of high-throughput protein-protein
  affinity prediction may require better training data.* BMC Bioinformatics 2017;18:102,
  doi:10.1186/s12859-017-1533-z. Finds crystal resolution the strongest single factor, and
  flags errors in structure-affinity databases.
- Gans JD, Miller JE, Sokullu E, Velappan N, Jha RK. *The impact of curation errors in the
  PDBBind database on machine learning predictions of protein-protein binding affinity.*
  Database 2025;2025:baaf061, doi:10.1093/database/baaf061. About 19% of the
  protein-protein records checked carry KD values their primary publications do not
  support.
- Raybould MIJ, Nissley DA, Kumar S, Deane CM. *Computationally profiling peptide:MHC
  recognition by T-cell receptors and T-cell receptor-mimetic antibodies.* Front Immunol
  2022;13:1080596, doi:10.3389/fimmu.2022.1080596 (published online 9 January 2023).
  Mean buried surface area 1852.6 +/- 243.8 A^2 for TCRs against 1496.7 +/- 468.7 for
  general antibodies.
- Szeto C, Lobos CA, Nguyen AT, Gras S. *TCR recognition of peptide-MHC-I: rule makers and
  breakers.* Int J Mol Sci 2020;22:68, doi:10.3390/ijms22010068. Eighty-two TCR-pMHC-I
  structures with buried surface area and Kd side by side; reports a positive correlation
  between the two within the class.
- Chen J, Sawyer N, Regan L. *Protein-protein interactions: general trends in the
  relationship between binding affinity and interfacial buried surface area.* Protein Sci
  2013;22:510-515, doi:10.1002/pro.2230. R^2 = 0.25 over 113 heterodimers, with Kd ranging
  over four orders of magnitude at a given buried area.
- Armstrong KM, Insaidoo FK, Baker BM. *Thermodynamics of T-cell receptor-peptide/MHC
  interactions: progress and opportunities.* J Mol Recognit 2008;21:275-287,
  doi:10.1002/jmr.896. Calorimetry across TCR-pMHC systems; finds no entropic signature,
  which bears on section 6.2's prediction.
- Xue LC, Rodrigues JP, Kastritis PL, Bonvin AMJJ, Vangone A. *PRODIGY: a web server for
  predicting the binding affinity of protein-protein complexes.* Bioinformatics
  2016;32:3676-3678, doi:10.1093/bioinformatics/btw514. The implementation audited here,
  and the source of the authors' own note that PRODIGY may underestimate the affinity of
  ultra-high-affinity complexes with small interfaces.

## Tools

Written with the help of an AI assistant (Claude, via Claude Code), used for writing and
reviewing code and for checking published claims against their sources. I do not commit
anything I cannot explain without it. The thresholds and filters are where this project's
actual decisions sit, and they are documented with their reasoning.

Anna Mikhailova, University of Toronto.
