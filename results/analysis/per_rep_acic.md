# Exploratory: ACIC at the replication level (420 scenarios = setting × replication)

Within ACIC the diagnostics vary across replications almost as much as across settings; here every (setting, rep) is a scenario with its own diagnostics and |error| of each estimator.

Spearman correlation of |error| with the diagnostics (n = 700):

| estimator | ess_control_per_treated | ess_control_ipw_rel | overlap_coef | max_abs_smd_before | auc_lr | n_treated |
|---|---|---|---|---|---|---|
| M1 | 0.10* | -0.01 | -0.04 | 0.04 | 0.03 | -0.14* |
| M2 | -0.16* | -0.13* | -0.11* | 0.11* | 0.10* | 0.08 |
| M3 | 0.09 | -0.03 | -0.04 | 0.03 | 0.03 | -0.14* |
| M4 | 0.13* | -0.01 | -0.02 | 0.02 | 0.02 | -0.17* |
| M6 | -0.08 | -0.21* | -0.21* | 0.21* | 0.19* | -0.15* |
| M8 | -0.02 | -0.13* | -0.13* | 0.10 | 0.12* | -0.08 |
| X1 | -0.02 | 0.01 | 0.01 | 0.02 | -0.01 | 0.02 |
| X3 | -0.04 | -0.11* | -0.08 | 0.08 | 0.09 | -0.05 |
| X4 | -0.15* | -0.09 | -0.06 | 0.08 | 0.06 | 0.10* |

(* p < 0.01)

ESS/N1 < 1 in 388 of 700 replications. Share of treated kept by M2: median 0.62 when ESS/N1 < 1 vs 0.99 otherwise.

Winner by replication: X1 222, X3 167, X4 149, M8 64, M1 35, M6 23, M3 16, M4 15, M2 9.

Best classical by replication: M8 350, M1 113, M6 84, M2 60, M3 48, M4 45.

ML beats the best classical in 538/700 replications (0.77); median ratio best-classical / best-ML = 3.80.
