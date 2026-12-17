# Exploratory: ACIC at the replication level (420 scenarios = setting × replication)

Within ACIC the diagnostics vary across replications almost as much as across settings; here every (setting, rep) is a scenario with its own diagnostics and |error| of each estimator.

Spearman correlation of |error| with the diagnostics (n = 420):

| estimator | ess_control_per_treated | ess_control_ipw_rel | overlap_coef | max_abs_smd_before | auc_lr | n_treated |
|---|---|---|---|---|---|---|
| M1 | 0.13* | 0.00 | -0.02 | 0.04 | 0.01 | -0.14* |
| M2 | -0.15* | -0.10 | -0.09 | 0.09 | 0.08 | 0.11 |
| M3 | 0.09 | -0.01 | -0.01 | 0.02 | 0.00 | -0.12 |
| M4 | 0.14* | 0.01 | 0.01 | -0.00 | -0.01 | -0.16* |
| M6 | -0.06 | -0.20* | -0.19* | 0.21* | 0.17* | -0.15* |
| M8 | -0.01 | -0.10 | -0.08 | 0.07 | 0.07 | -0.04 |
| X1 | 0.02 | 0.03 | 0.03 | 0.01 | -0.04 | 0.02 |
| X3 | -0.00 | -0.08 | -0.06 | 0.10 | 0.06 | -0.05 |

(* p < 0.01)

ESS/N1 < 1 in 236 of 420 replications. Share of treated kept by M2: median 0.62 when ESS/N1 < 1 vs 0.99 otherwise.

Winner by replication: X1 175, X3 132, M8 52, M1 17, M6 17, M2 10, M4 9, M3 8.

Best classical by replication: M8 207, M1 68, M6 54, M2 42, M4 25, M3 24.

ML beats the best classical in 307/420 replications (0.73); median ratio best-classical / best-ML = 3.10.
