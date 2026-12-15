# Experiment protocol (English summary of docs/protocol_v1.1_uk.docx)

Version 1.0 fixed on 2026-12-15 before any estimator was run on new data; version 1.1 (same day) after stage A
(diagnostics only, no outcomes used). Any later change is logged in the change log below with date and reason;
results obtained before a change are not recomputed.

## Question and hypotheses

**H0.** A small set of diagnostics of overlap and balance, computed from (X, T) only, yields an interpretable
rule that selects the class of ATT estimator with accuracy better than every "always the same method" baseline
and close to the oracle on held-out datasets.

Candidate rules from the pilot on LaLonde-PSID, LaLonde-CPS and IHDP (tested as pre-registered checks):

- **H1 (control deficit).** If ESS of the controls after normalised logistic IPW / N1 < 1, matching without
  replacement discards treated units and is biased, 1:1 matching with replacement is unstable, and
  weighting / balancing beat every matching estimator. Pilot: PSID 0.23; CPS 2.26; IHDP 2.20.
- **H2 (mass of irrelevant controls).** If the share of controls with e(X) < 0.01 exceeds 0.5, kernel matching
  (Epanechnikov, h = 0.06) has |bias| at least 3x the best classical estimator. Pilot: PSID 0.78, CPS 0.91; IHDP 0.002.
- **H3 (good overlap).** If the overlap coefficient of the logit-propensity densities exceeds 0.5 and fewer than 5 %
  of treated units lie outside the control support, DML-IRM / X-learner / causal forest have lower RMSE than the
  best classical estimator; otherwise they do not. Pilot: IHDP (0.60; 0.036) yes; LaLonde (0.12-0.17) no.
- **H4 (contrast).** The AUC of the logistic propensity model predicts neither the winner nor the ranking of
  estimator families (Spearman correlation with relative RMSE not different from zero). Pilot: PSID 0.977 and
  CPS 0.971 with opposite rankings.
- **Q1 (open question, not a hypothesis).** Why weighting / balancing undershoot by 450-620 USD on CPS with
  near-perfect balance while matching is accurate.

## Fixed diagnostics (attsel/diagnostics.py, one logistic model with main effects, no outcome)

frac_treated_outside_support, frac_control_e_lt_001, frac_treated_e_gt_099, overlap_coef, bhattacharyya,
ess_control_ipw (+ _rel = / N0, + _per_treated = / N1), max_control_weight_share, mean_abs_smd_before,
max_abs_smd_before, n_treated, n_control, ratio_n1_n0, auc_lr. The list is closed; any new diagnostic is exploratory.

## Estimators (psm-benchmark configurations, unchanged)

| ID | Estimator | Class |
|----|-----------|-------|
| M1 | PSM 1:1 NN with replacement, LR, caliper 0.2 SD | matching with replacement |
| M2 | PSM 1:1 NN without replacement, LR | matching without replacement |
| M3 | PSM 3:1 NN with replacement, LR | matching with replacement |
| M4 | kernel matching, Epanechnikov, h = 0.06 | kernel matching |
| M6 | IPW (ATT), normalised, trimmed at 0.99 | weighting |
| M8 | entropy balancing | balancing |
| X1 | DML-IRM (ATTE), GBM, 5-fold | orthogonalised ML |
| X3 | X-learner, GBM | heterogeneous-effect ML |
| X4 | causal forest (CausalForestDML), optional | heterogeneous-effect ML |

The rule selects a class; inside a class the estimator with the best mean RMSE on the training scenarios is fixed once.

## Data

- G1 LaLonde-DW PSID-1, G2 LaLonde-DW CPS-1, G3 IHDP replications 1-100: results of psm-benchmark are reused.
- G4 ACIC 2016 (Dorie et al. 2019): shared covariates (n = 4,802, 58 covariates), 77 generator settings,
  100 replications each with known mu0, mu1. Exported with data/acic2016/export_acic2016.R.
- G5 Twins, G6 Jobs: desirable second stage (needed for H2, see change log).

**Scenario selection (v1.1, before any estimator is run):** diagnostics for all 77 settings on replication 1;
strata = terciles of ess_control_per_treated x treatment-assignment model (linear / non-linear); in every non-empty
stratum the 2 settings closest to the stratum median of overlap_coef; plus the 2 settings with the smallest
ess_control_per_treated. Result: 14 settings — 1, 3, 5, 7, 10, 13, 17, 18, 20, 29, 34, 44, 49, 68
(results/acic2016/appendix_A.md); 30 replications each, extended to 50 if SE(RMSE) > 10 % of RMSE.

## Metrics, rule and validation

- Accuracy of an estimator in a scenario: RMSE over replications (ACIC, IHDP) or |bias| (LaLonde); coverage and
  length of 95 % intervals as secondary.
- Winner = minimal RMSE; oracle = always the winner. Regret of a selection strategy =
  RMSE(selected) / RMSE(winner) - 1, averaged over the scenarios of the held-out group; share of scenarios within 10 % of the winner.
- Baselines: always EB (M8), always DML (X1), always PSM 1:1 (M1), "by AUC" (ML class if AUC < 0.8, else classical).
- Rule: decision tree of depth <= 3, >= 3 scenarios per leaf, on the fixed diagnostics; reported as text.
  Ties within 5 % RMSE count every tied class as correct. Gradient boosting only as an upper bound.
- H1-H3: each rule applied as is to all scenarios; share of confirmations with 95 % Wilson interval.
- Leave-one-group-out over G1-G4 (ACIC further split by treatment model); regret vs baselines with bootstrap intervals.
- H4: Spearman correlation of AUC with relative RMSE of each class.

## Outcome criteria

- Positive: mean regret of the rule below the best baseline, bootstrap interval of the difference excludes zero, <= 3 nodes.
- Partial: individual H1-H3 confirmed (share >= 0.8, lower bound >= 0.6) but the overall rule not better than a baseline.
- Negative: nothing confirmed — reported with the same tables.

## Budget

ACIC: 14 settings x 30 replications x 8 estimators = 3,360 runs; bootstrap B = 100 only for M2, M4, M6, M8, X3;
about 50-70 hours on 4 cores, run in resumable chunks.

## Change log

- **v1.0, 2026-12-15** — initial.
- **v1.1, 2026-12-15** — after stage A (diagnostics of 77 ACIC settings, replication 1; no estimator run, no outcome used).
  (a) Scenario selection: primary stratification axis changed from overlap_coef to ess_control_per_treated
  (secondary: overlap_coef) and 2 extreme settings added. Reason: on ACIC overlap_coef lies in 0.37-0.90 and gave
  only 4 non-empty strata (8 scenarios), while ess_control_per_treated spans 0.002-2.04. Budget updated to 14 settings.
  (b) Limitation recorded: on ACIC the share of controls with e < 0.01 never exceeds 0.09, so H2 cannot be tested
  on ACIC (Twins / Jobs upgraded from optional to desirable); the H3 condition holds in 74 of 77 settings, so ACIC
  tests only the "ML wins under good overlap" half of H3. (c) H1 note: on ACIC, ESS/N1 < 1 (41 of 77) arises mostly
  from treated units outnumbering controls (root.trt = 0.65) rather than from lack of overlap as on PSID; the two
  mechanisms are separated by ess_control_ipw_rel. Unlike IHDP, treatment assignment varies across ACIC replications,
  so diagnostics are computed per replication; the selection used replication 1.
