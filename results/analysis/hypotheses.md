# Pre-registered checks (protocol §2, §7.3)

17 scenarios: acic_s01, acic_s03, acic_s05, acic_s07, acic_s10, acic_s13, acic_s17, acic_s18, acic_s20, acic_s29, acic_s34, acic_s44, acic_s49, acic_s68, lalonde_psid, lalonde_cps, ihdp

- **H1a: ESS/N1 < 1 → 1:1 matching without replacement discards > 10 % of the treated** — holds in 8/8 scenarios where the condition is met (95 % Wilson 0.68–1.00); contrast — the consequent fails as predicted in 9/9 scenarios where it is not met (0.70–1.00).
  - met: acic_s13✓, acic_s17✓, acic_s18✓, acic_s20✓, acic_s34✓, acic_s44✓, acic_s68✓, lalonde_psid✓
  - not met: acic_s01✓, acic_s03✓, acic_s05✓, acic_s07✓, acic_s10✓, acic_s29✓, acic_s49✓, lalonde_cps✓, ihdp✓
- **H1b: ESS/N1 < 1 → matching without replacement (M2) at least 20 % worse than with replacement (M1)** — holds in 5/8 scenarios where the condition is met (95 % Wilson 0.31–0.86); contrast — the consequent fails as predicted in 9/9 scenarios where it is not met (0.70–1.00).
  - met: acic_s13✓, acic_s17✗, acic_s18✓, acic_s20✓, acic_s34✗, acic_s44✓, acic_s68✗, lalonde_psid✓
  - not met: acic_s01✓, acic_s03✓, acic_s05✓, acic_s07✓, acic_s10✓, acic_s29✓, acic_s49✓, lalonde_cps✓, ihdp✓
- **H1c: ESS/N1 < 1 → weighting or balancing beats every matching estimator** — holds in 7/8 scenarios where the condition is met (95 % Wilson 0.53–0.98); contrast — the consequent fails as predicted in 1/9 scenarios where it is not met (0.02–0.44).
  - met: acic_s13✗, acic_s17✓, acic_s18✓, acic_s20✓, acic_s34✓, acic_s44✓, acic_s68✓, lalonde_psid✓
  - not met: acic_s01✗, acic_s03✗, acic_s05✗, acic_s07✗, acic_s10✗, acic_s29✗, acic_s49✗, lalonde_cps✓, ihdp✗
- **H1c′: same with entropy balancing alone (M8 < best matching)** — holds in 7/8 scenarios where the condition is met (95 % Wilson 0.53–0.98); contrast — the consequent fails as predicted in 1/9 scenarios where it is not met (0.02–0.44).
  - met: acic_s13✗, acic_s17✓, acic_s18✓, acic_s20✓, acic_s34✓, acic_s44✓, acic_s68✓, lalonde_psid✓
  - not met: acic_s01✗, acic_s03✗, acic_s05✗, acic_s07✗, acic_s10✗, acic_s29✗, acic_s49✗, lalonde_cps✓, ihdp✗
- **H2: share of controls with e < 0.01 > 0.5 → kernel matching ≥ 3× worse than the best classical** — holds in 2/2 scenarios where the condition is met (95 % Wilson 0.34–1.00); contrast — the consequent fails as predicted in 14/15 scenarios where it is not met (0.70–0.99).
  - met: lalonde_psid✓, lalonde_cps✓
  - not met: acic_s01✓, acic_s03✓, acic_s05✓, acic_s07✓, acic_s10✓, acic_s13✓, acic_s17✓, acic_s18✓, acic_s20✓, acic_s29✓, acic_s34✓, acic_s44✗, acic_s49✓, acic_s68✓, ihdp✓
- **H3: overlap > 0.5 and < 5 % treated outside support → DML / X-learner beat the best classical by > 5 %** — holds in 15/15 scenarios where the condition is met (95 % Wilson 0.80–1.00); contrast — the consequent fails as predicted in 1/2 scenarios where it is not met (0.09–0.91).
  - met: acic_s01✓, acic_s03✓, acic_s05✓, acic_s07✓, acic_s10✓, acic_s13✓, acic_s17✓, acic_s18✓, acic_s20✓, acic_s29✓, acic_s34✓, acic_s44✓, acic_s49✓, acic_s68✓, ihdp✓
  - not met: lalonde_psid✓, lalonde_cps✗

## H4: AUC of the logistic propensity model vs relative accuracy (Spearman over scenarios)

| class / estimator | rho | p | n |
|---|---|---|---|
| M1 (match_repl) | -0.20 | 0.43 | 17 |
| M2 (match_norepl) | 0.07 | 0.79 | 17 |
| M3 (match_repl) | -0.19 | 0.46 | 17 |
| M4 (kernel) | 0.11 | 0.69 | 17 |
| M6 (weighting) | 0.25 | 0.33 | 17 |
| M8 (balancing) | 0.05 | 0.85 | 17 |
| X1 (dml) | 0.01 | 0.96 | 17 |
| X3 (cate_ml) | 0.33 | 0.22 | 16 |
| X4 (cate_ml) | 0.49 | 0.05 | 16 |

For comparison, the same correlations with the H3 diagnostics:

| estimator | overlap_coef rho (p) | frac_control_e_lt_001 rho (p) | ess_control_per_treated rho (p) |
|---|---|---|---|
| M1 | 0.21 (0.41) | 0.30 (0.25) | -0.16 (0.54) |
| M2 | -0.09 (0.73) | 0.41 (0.11) | -0.63 (0.01) |
| M3 | 0.20 (0.44) | 0.31 (0.22) | -0.23 (0.38) |
| M4 | -0.10 (0.69) | 0.60 (0.01) | 0.04 (0.88) |
| M6 | -0.26 (0.31) | 0.66 (0.00) | -0.31 (0.22) |
| M8 | -0.02 (0.93) | 0.48 (0.05) | 0.09 (0.72) |
| X1 | -0.01 (0.96) | 0.01 (0.96) | 0.28 (0.28) |
| X3 | -0.31 (0.24) | 0.61 (0.01) | -0.49 (0.05) |
| X4 | -0.56 (0.02) | 0.40 (0.12) | -0.71 (0.00) |