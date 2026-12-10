# binding-energy-audit

Solo student project: audit PRODIGY (contact-based protein-protein binding affinity
prediction) outside its training set. The author must be able to explain every line.

## Questions
- Part A: how much does PRODIGY degrade on a leakage-free hold-out?
- Part B: functional form or features? PRODIGY vs ridge, gradient boosting, random
  forest. Same train, same test. FS1 = PRODIGY's own features (contact classes, NIS
  apolar/charged). FS2 = FS1 + interface mobility, loop fraction, resolution,
  hydrogen bonds, salt bridges.
- Part C: can PRODIGY's absolute error |dG_pred - dG_exp| be predicted from interface
  properties? Tests the hypothesis that ignoring entropy causes the failures.

## Scope (do not expand)
- dG only. Never mix with ddG. SKEMPI is used only for measurement method and
  temperature metadata.
- No neural networks, no third feature set, no fourth model class.
- Cas9 is a separate repository, not this one.
- If behind schedule, cut in this order: Streamlit, FS2, stratification, error model.
  Never cut Part A or the FS1 head-to-head.

## Scientific rules
- PREREGISTRATION.md must be committed and pushed before any result exists. The author
  makes its decisions; do not fill them in for her. Any later change goes in its own
  commit that explains why.
- Do not run models on the hold-out or report metrics until PREREGISTRATION.md is pushed.
- Take the PRODIGY training set from the original paper, not from memory or secondary
  sources. Check every PDB code against the source paper.
- Remove all train/hold-out overlap. Log every filter and how many entries it removed.
- If PRODIGY does not reproduce on its home benchmark, stop and debug the pipeline.
- Record PRODIGY-CRYSTAL's call on every interface and use it for the pre-specified
  sensitivity analysis, not as a filter (DECISION 12 revised this on 2026-11-28: it
  calls two thirds of the hold-out crystallographic although every entry has a measured
  Kd). Count and report complexes dropped for non-standard residues.
- Repeated nested CV (5x5), split by complex. At most 8-10 preregistered features in
  the error model. Permutation importance, averaged over folds, with the spread shown.
- Every metric gets a bootstrap confidence interval. Compare models with a bootstrap
  on the difference. Do not analyse strata with fewer than 15 complexes.
- Report negative results with intervals and power. Never tune to get a better number.
- Never invent data, citations or numbers. Say when something is unverified. The
  "0.74 vs 0.31" accuracy drop is unverified until checked in the original papers.

## Code
- Python only. Code, comments and docs in English. Full runnable code, no placeholders
  presented as finished work.
- Pin versions in requirements.txt. Fix every random seed.
- run_all.py must reproduce all numbers and figures from scratch.
- Never commit data/raw/. Commit the download script and checksums.
- Keep LIMITATIONS.md up to date. The README must state that an AI assistant was used.
- Explain new code in plain language. Prefer simple code over clever code.

## Git
- Never commit or push unless the author asks for that specific action.
- Before each commit, show the file list and summarize the diff, then wait for approval.
- Make small commits, one logical change each, with a clear message.
- Never force-push, amend, rebase or otherwise rewrite history.
- Never commit secrets, .env files, PDFs or private notes (docs/private/).
