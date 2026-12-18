# Experiment protocol (English summary of docs/protocol_v1.1_uk.docx)

Version 1.0 fixed on 2026-12-15 before any estimator was run on new data; version 1.1 (same day) after stage A
(diagnostics only, no outcomes used); version 1.2 (2026-12-18) after the main run, adding stage C — fixed before
any stage-C estimator was run. Any later change is logged in the change log below with date and reason;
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

## Stage C (v1.2): controlled violation of common support — fixed before the stage-C run

Motivation. In the main run the ML estimators (X1, X3, X4) win in all 15 scenarios with covered support and all
three fail only on LaLonde-PSID, the one scenario where 12 % of the treated lie outside the control support. One
scenario cannot establish a rule, so stage C creates such scenarios from ACIC 2016 under two pre-specified
manipulations (`attsel.support.trim_support`): keep every treated unit and remove the controls beyond the
(1 − τ) treated quantile along one direction —

- **D1 "logit"**: the logit of the logistic propensity fitted on the full replication — the direction the
  pre-estimation diagnostics look along, so the removed region is visible to them by construction;
- **D2 "mu0"**: the true baseline response surface μ₀(X) of the generator — the direction along which an outcome
  model must extrapolate; unknown to the analyst and, when μ₀ is non-linear in X, invisible to a logistic propensity.

Grid: settings 1, 5, 7, 29, 49 (ESS/N₁ > 1 in the main run, so control deficit does not confound; linear /
polynomial / step treatment models, linear / exponential / step response surfaces) × τ ∈ {0.1, 0.2, 0.3} ×
replications 1–20 × estimators M1, M2, M3, M4, M6, M8, X1, X4 (X3 dropped for budget: the cate_ml class is
represented by X4; B = 100). 4,800 runs, ≈ 4–5 h on 8 cores. The true ATT is unchanged by the trimming (treated
untouched); the control pool shrinks by 2–8 % (D1) or 10–27 % (D2). Output: `results/acic2016_support/`.

Pre-registered predictions (a probe of two replications of settings 1 and 7 at τ = 0.2 was used to formulate
them and is disclosed here; the full grid is new):

- **H5a (what the diagnostics see).** Under D1 the estimated share of treated outside the control support rises
  with τ and exceeds 0.05 at τ ≥ 0.2 in ≥ 80 % of replications; under D2 it stays below 0.05 in ≥ 80 % of
  replications — propensity-based diagnostics are blind to a support violation along the outcome direction.
- **H5b (ML under D1).** Under D1 the ML estimators keep their advantage: the regret of "always DML" against the
  oracle has median < 0.25 at every τ.
- **H5c (the PSID pattern).** Under D2 at τ ≥ 0.2 entropy balancing (M8) has lower RMSE than every ML estimator
  in ≥ 80 % of (setting, τ) scenarios, and the regret of "always DML" exceeds 1 in ≥ 80 % of them.
- **H5d (exploratory).** The same support share computed on the out-of-fold logit of a gradient-boosting propensity
  (`frac_treated_outside_support_gbm`) detects D2: > 0.05 at τ ≥ 0.2 in ≥ 50 % of replications. If confirmed, the
  recommended diagnostic becomes the support check with a flexible propensity model; this is a new diagnostic and is
  reported as exploratory, outside the closed list of section 3.

Consequences. H5a + H5c confirmed and H5d rejected: the support violation that breaks ML is one the standard
diagnostics cannot see — the honest conclusion is "DML by default, with no reliable pre-estimation warning"; H5d
confirmed: the rule becomes "DML unless the flexible-propensity support check exceeds 0.05, then EB", to be
validated on PSID/CPS/IHDP as held-out scenarios.

### Stage C — results (2026-12-19, `analyze_stage_c.py` → `results/analysis/stage_c.md`)

4,800 runs, no errors. **H5a confirmed**: under D1 the logistic outside-support share exceeds 0.05 in 89 % (τ = 0.2)
and 96 % (τ = 0.3) of replications; under D2 it stays below 0.05 in 100 / 97 / 87 %. **H5b confirmed**: under D1 the
median regret of always-DML is 0 at every τ (ML remains best in all 15 scenarios; DML's own RMSE grows 1.3–2.1×,
EB's 1.7–2.9×, matching 1.1–1.8×). **H5c rejected**: under D2 every estimator degrades — at τ = 0.3 the mean RMSE
over the five settings is 1.74 for matching, 1.25 for EB, 1.14 for DML and 0.67 for the causal forest (against
0.59 / 0.33 / 0.10 / 0.10 at τ = 0) — but EB never beats every ML estimator (0/15): the causal forest stays the most
accurate in 13 of 15 D2 scenarios, DML falls to the level of EB. The PSID pattern (EB far ahead of every ML
estimator) is not reproduced by either manipulation up to τ = 0.3. **H5d rejected**: the GBM-based outside-support
share exceeds 0.05 in 36 % (τ = 0.2) and 61 % (τ = 0.3) of D2 replications, is more sensitive than the logistic one
(mean 0.043 vs 0.010 at τ = 0.2) but too weak for a rule; on PSID it is 0.011, lower than on CPS (0.070), so it
does not flag the one real failure either.

Reading. (i) A support violation along the outcome direction biases every estimator by about the same order
(mean bias ≈ τ × 4–6 in outcome units) while all pre-estimation diagnostics remain unremarkable: diagnostics can give
false reassurance, and no estimator class is immune. (ii) Within that, the ranking is stable: causal forest <
DML ≈ EB < matching ≈ IPW; the "ML by default" conclusion of the main run survives both manipulations. (iii) The
single scenario where ML loses, LaLonde-PSID, is therefore unexplained by support in a form reproducible on ACIC;
note that its experimental benchmark has SE ≈ 671 USD (NSW, 185 vs 260) and the estimators' own SEs are 850–1,800
USD (DML varies by 954 USD across cross-fitting seeds), so on PSID no method's bias is distinguishable from zero —
the H3 contrast rests on one noise-dominated point estimate.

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

- **v1.2, 2026-12-18** — after the main run (14 settings × 50 replications × 9 estimators) and before stage C.
  (a) Stage C added (section above) with hypotheses H5a–H5d. (b) X4 (causal forest) promoted from optional to
  part of the ML class; computed for all 14 settings. (c) Replications extended to 50 as §5.2 required; the
  criterion SE(RMSE) ≤ 10 % is not reachable at 50 replications for heavy-tailed error distributions (M6, M8:
  single replications with extreme weights; median relative SE 0.12, max 0.40), so tables report bootstrap
  intervals of RMSE instead of extending further — rankings are unaffected (margins 2–10×). (d) LaLonde accuracy:
  the protocol metric |mean bias| is primary; RMSE over seeds (which includes the seed-to-seed variance of X1/X3)
  is reported alongside, because X1 on CPS varies between 1,417 and 2,048 USD across cross-fitting seeds.
  (e) ACIC unit of analysis: the setting (accuracy over replications, diagnostics averaged) is primary; the
  replication level (700 scenarios with their own diagnostics) is exploratory, since in ACIC the treatment
  assignment and the diagnostics vary across replications as much as across settings. (f) X3 on CPS computed with
  B = 20 (bootstrap only for the SE; the metric is the point estimate). (g) H1c re-read: entropy balancing beats
  every matching estimator in 14/17 scenarios regardless of ESS/N₁ — an unconditional ranking, not a selection rule.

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
