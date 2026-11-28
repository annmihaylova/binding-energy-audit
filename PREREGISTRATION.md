# Preregistration

**Project:** binding-energy-audit — auditing PRODIGY outside its training set.
**Author:** Anna Mikhailova.
**Drafted:** 2026-11-26.
**Status:** DRAFT. Seven decisions are settled — `DECISION 1`, `DECISION 1a`,
`DECISION 2`, `DECISION 3`, `DECISION 11`, `DECISION 12`, `DECISION 12a` — and seven
remain open, `DECISION 4` through `DECISION 10`. Nothing further is needed to assemble the
hold-out; everything still open governs Parts B and C.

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
| Pearson R, published predictions vs measured | 0.737 (RMSE 1.88) |
| Pearson R, same six terms refit, in-sample | 0.736 (RMSE 1.88) |
| Pearson R, leave-one-out | 0.654 (RMSE 2.12) |
| Pearson R, 4-fold repeated 10x | 0.636 (range over repeats 0.584–0.683) |
| Optimism, in-sample minus honest resampling | 0.08 (LOO) to 0.10 (4-fold) |
| Spearman(i_rmsd, abs error), 79-complex subset | 0.034, 95% CI [-0.187, +0.253] |
| Non-cognate complexes predicted stronger than measured | 8 of 8 |
| Mean signed error, non-cognate minus rest | +1.97 kcal/mol, 95% CI [+0.93, +3.17] |

Two consequences the design must respect:

- Roughly 0.08–0.10 of any observed drop from the published 0.737 is **optimism, not
  distribution shift**. The hold-out comparison is made against an honest resampling
  figure, not against 0.737, and the README says which.
- The non-cognate result was found by inspecting nine functional classes, not predicted
  in advance. Its exact two-sided sign-test p is 0.0078; with nine classes on the table a
  conservative Bonferroni bound is approximately 0.07. It is therefore treated below as a
  **hypothesis to be tested on the hold-out**, never as an established finding.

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

Reason: all 144 passed through the model development process — the distance cut-off scan,
the reliability filtering and the AIC feature selection were all performed on subsets of
it. Excluding only the 81 would leave complexes that informed design choices.

### 3.2 Inclusion filters

Applied in order. Each filter logs how many entries it removed; the counts go in the
README as a table.

1. Binary complexes, at least 30 amino acids on each side.
2. Remove every complex overlapping the 144-complex exclusion set.
3. Run PRODIGY-CRYSTAL and record its class and P(BIO) — **not** as a filter; see
   `DECISION 12` below.
4. Remove complexes containing non-standard residues, since PRODIGY handles only the 20
   standard amino acids. Count and report how many were dropped.
5. Resolution threshold — see `DECISION 3` below.
6. Measurement-method filter — see `DECISION 1` below.

> **DECISION 12 — how PRODIGY-CRYSTAL is used.** **Settled 2026-11-28, revising filter 3
> above, which until this date removed the interfaces it called crystallographic.**

**Chosen: it is recorded, not applied as a filter.** The primary hold-out is assembled
without reference to its verdict. A **pre-specified sensitivity analysis** repeats the
primary analysis on the subset it calls biological, and is reported whatever it shows.

**Why the original filter had to change.** A pilot over 60 sampled complexes
(`scripts/pilot_holdout.py`) found that PRODIGY-CRYSTAL calls **37 of 54** surviving
interfaces crystallographic, with a median P(BIO) of 0.25 and a minimum of 0.06. Applied
as written, filter 3 would have deleted roughly two thirds of the hold-out.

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
No code in the current pool meets this, and the rule is written now so that it is not
invented when one does.

**A caveat, not verified.** For TCR-pMHC entries such as 1AO7, the several ATLAS rows may
correspond to different peptides without that showing in the chain annotation. If so it
strengthens the decision rather than weakening it: one structure means one set of
interface features, so those rows could not be distinguished by any model here in any
case. This has not been checked against ATLAS itself.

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
source dataset, and source dataset stands in for complex type. Counting unique complexes
that are wild type, carry a recorded method, and are not among the PRODIGY 81:

| Method | ATLAS (TCR-pMHC) | SAbDab (antibody) | SKEMPI v2.0 |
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

Every method the authors excluded occurs only in SKEMPI, while the antibody complexes are
measured almost exclusively by SPR and ITC. A reliable-versus-unreliable comparison across
the whole pool would therefore be a comparison of complex types wearing a measurement
label. Restricting it to SKEMPI leaves groups in which complex type is far less entangled.

**Which groups can actually be analysed, and the risk that the interesting one cannot.**
Against the 15-complex floor, the SKEMPI groups stand at SPR 127, ITC 51, IASP 36, SP 24
and FL 15. Fluorescence sits exactly on the floor, not above it — and these counts are
taken before the structural filters of section 3.2, which will reduce every group further.

Fluorescence is the group this comparison most wants to reach, since it is the one the
authors excluded without an independent argument. It is therefore recorded in advance that
it may well fall below the floor once the hold-out is actually built. If it does, the
comparison is not run on it and the README says so with the count, rather than the floor
being relaxed to let it through.

**Power, stated in advance.** At n = 15 the confidence interval on a correlation is
roughly +/- 0.45 wide. This comparison can detect a large difference between methods and
nothing finer. It is diagnostic, and the README reports it as such, with the detectable
difference named.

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

It costs very little. Of 34 BLI complexes with a known resolution, 27 are antibody-antigen
and therefore fall to the secondary set under `DECISION 11` regardless. At the hold-out
resolution threshold fixed in `DECISION 3`, BLI would contribute **3 complexes** to the
primary set.

BLI also cannot be analysed as a group of its own: within SKEMPI, where the secondary
method comparison is cut, it has 8 complexes, below the 15-complex floor. So these
complexes are dropped rather than reassigned, and the README says so.

Recorded for honesty: this choice was made on the principle, and the count of 3 was
checked afterwards to confirm the principle was cheap. Had the count been large, the
decision would have deserved to be reconsidered on its merits rather than taken for
convenience.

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
  at the interface-gap step, leaving 81 and 41 — and 41 is the count the paper states.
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
6, so a parsing bug affecting those inputs — `ICs_apolar-apolar` is the second largest
contact class, mean 16.6 — would be invisible to a dG comparison while still corrupting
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
- **5.** This is what accumulates if criteria 2 and 3 are both saturated
  (2 x 0.227 + 1.0 x 0.187 + 1.0 x 0.138 = 0.45). It is also a quarter of the model's own
  RMSE of 1.88, so even a complex sitting at the tolerance edge cannot change any
  conclusion.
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

### 3.4 Metrics

Pearson R, Spearman rho, MAE and RMSE, each with a bootstrap 95% confidence interval.
Headline sentence form: "on an independent set of N complexes the contact model gives
R = X [CI], against Y under honest resampling on its own training set."

### 3.5 Hold-out composition

The candidate pool is dominated by antibody-antigen complexes: 369 of the 584 that pass
the method filter come from SAbDab. (One of the 584 carries no recorded resolution and is
left out of that split.) The training set is 15% antibody (classes A and AB,
12 of 81). Pooling a hold-out of that composition into one number would not be comparable
to the published figure, for a reason that is about the metric rather than the model.

**The measured affinities of antibody complexes span a much narrower range.** Within the
training set:

| Group | n | mean \|dG\| | SD | range |
|---|---|---|---|---|
| antibody (A, AB) | 12 | 12.04 | 1.07 | 10.3 – 13.6 |
| everything else | 69 | 9.77 | 2.87 | 4.3 – 18.6 |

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
determined from source and annotation, not from results.

- **Primary:** non-antibody complexes, whose composition is comparable to the training set.
- **Secondary:** antibody-antigen complexes, reported separately with their own interval.
- The two are never pooled into a single headline correlation.

This keeps all the data, unlike subsampling to match the training composition, and yields
two interpretable numbers instead of one that mixes a model effect with a composition
effect.

**A hypothesis this raises, recorded as unverified.** Range restriction of this kind is a
candidate explanation for part of the 0.74 to 0.31 drop reported by PPI-Affinity, which
draws on the same antibody-heavy sources. If their hold-out is antibody-dominated, some of
that drop measures composition rather than generalization. Neither their numbers nor their
composition have been checked against the original paper. This is a question to settle,
not a finding to cite.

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
row. Every random seed fixed.

### 4.5 Learning curve

R on the hold-out against training-set size at **20, 40, 60, 81**, for PRODIGY, FS1-ML
and FS2-ML on the same axes, with spread across repeats shown. Drawn regardless of how
anything else turns out.

> **DECISION 4 — primary metric for the head-to-head.** Not yet made.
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
> **Chosen:** _______________
>
> **Reason:** _______________

> **DECISION 5 — what difference counts as meaningful.** Not yet made.
>
> For example: dR >= 0.10 with a confidence interval on the difference that excludes
> zero. The number is fixed here, before any comparison is run.
>
> **Chosen:** _______________

---

## 5. Part C — the error model

### 5.1 Target

```
y = |dG_pred - dG_exp|
```

on each hold-out complex. Absolute error, not signed: the question is when the model can
be trusted. Signed error is a single secondary figure, not a second branch of analysis.

### 5.2 Primary endpoint

> **DECISION 6 — the primary endpoint of Part C.** Not yet made. This is the most
> consequential open decision in the project.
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
> advance, the test is directional, and the result is informative either way. The
> recommendation is recorded here; the choice is not made.
>
> **Chosen:** _______________
>
> **One-sided or two-sided, and the direction:** _______________
>
> **Reason:** _______________

### 5.3 Pre-specified robustness check

The same test run with **loop fraction** substituted for B-factor. Agreement means the
conclusion is robust; disagreement shows which proxy is producing an artefact.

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
| Hold-out assembly, used by Parts A and B | **3.0 A** | 485 total, 180 non-antibody |
| Part C subset, where B-factors are used | **2.5 A** | 305 total, 122 non-antibody |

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

Sample size is not what drove either number. Even at 2.0 A the primary set would hold 57
complexes, well above any floor used here. Both thresholds were chosen on data quality.

**What comparing the two thresholds may and may not be used for.** Part C's primary result
is computed at 2.5 A. The same analysis at 3.0 A is a **pre-specified sensitivity check**:
it is reported whatever it shows, alongside the primary, and it never replaces it. If the
two disagree, that disagreement is the finding and the README states it — the conclusion
depends on structure quality, by this much. Choosing between the thresholds after seeing
which produces a better number is excluded, and this paragraph exists so that doing so
later would be visible in the history.

**Still open, and belonging to `DECISION 6` and `DECISION 7` rather than here:** whether
Part C is fitted on the primary subset only, on each subset separately, or on both pooled
with complex type as a feature. `DECISION 11` forbids pooling the two into one headline
*correlation*, which is not the same object as an error model, so it does not settle this.

### 5.5 Features

At most 8–10 features, named here in advance, chosen by hypothesis rather than by search.
Candidate pool from which they are drawn: number of contacts; BSA; contact fractions by
polarity (6 classes); NIS apolar and NIS charged; normalized interface B-factor; loop
fraction at the interface; resolution; complex type; measured-affinity range; spatial
contact features (cluster count, contact density).

> **DECISION 7 — the final feature list.** Not yet made. Name each feature individually.
>
> 1. _______________
> 2. _______________
> 3. _______________
> 4. _______________
> 5. _______________
> 6. _______________
> 7. _______________
> 8. _______________
> 9. _______________
> 10. _______________

### 5.6 Importance

Permutation importance, never gradient boosting's built-in importance, which misreports
on correlated features — and contacts correlate strongly with BSA. Importances are
averaged over folds and reported **with the spread between folds shown**, not as a single
number.

### 5.7 Power

Power for the primary endpoint is recomputed on the final n and reported. The earlier
estimate (Fisher z, Spearman efficiency correction, n = 90, one-sided) gave roughly
85–90% at true rho = 0.30, 75% at 0.25, 55–60% at 0.20. A moderate effect is detectable;
a weak one is not.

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

> **DECISION 8 — how this is tested.** Not yet made.
>
> Needs: the test (sign test, or difference in mean signed error), one-sided or
> two-sided, and the minimum number of non-cognate complexes in the hold-out below which
> the test is not run at all.
>
> **Chosen:** _______________
>
> **Minimum n:** _______________

### 6.2 Interface mobility

In-sample, Spearman(i_rmsd, absolute error) = 0.034, CI [-0.187, +0.253].

**Prediction:** stated as part of `DECISION 6`, since the two are the same test.

---

## 7. Stratification

Stratification is diagnostic, not the foundation of the project. At n = 15–25 per group a
correlation has a confidence interval roughly +/-0.4 wide, and strata at R = 0.25 and
R = 0.55 are statistically indistinguishable.

**Settled by project rules:** no stratum with fewer than 15 complexes is analysed.

Candidate strata: interface size (contact count, BSA); complex type; contact composition
by polarity; measured-affinity range; measurement method and temperature; structure
resolution.

If no stratum shows a difference, the README states the detectable difference given the
sample size, not "no pattern was found".

> **DECISION 9 — stratum list and split thresholds.** Not yet made.
>
> An earlier review suggested 3–4 groups of roughly equal size rather than nine narrow
> bins, on the grounds that R values are then comparable across groups; it also computed
> that at n = 90 only dR >= 0.33 is distinguishable. Recorded, not chosen.
>
> **Strata chosen:** _______________
>
> **Thresholds:** _______________

---

## 8. Multiplicity

> **DECISION 10 — multiplicity policy.** Not yet made.
>
> The project will run more than one test on the hold-out: the Part C primary endpoint,
> its robustness check, the non-cognate prediction, the head-to-head comparison, and the
> strata. Without a policy fixed in advance, the temptation is to report whichever came
> out best.
>
> Needs: how many tests are designated primary, what correction (if any) is applied
> across them, and the explicit statement that everything else is exploratory and labelled
> as such in the README.
>
> **Number of primary tests:** _______________
>
> **Correction:** _______________

---

## 9. Stopping rules

- PRODIGY does not reproduce on the training set → stop, debug the pipeline, run nothing
  else. This is a bug, not a result.
- A stratum falls below 15 complexes → it is not analysed.
- The hold-out contains fewer non-cognate complexes than `DECISION 8`'s minimum → that
  test is not run, and the README says so.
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
