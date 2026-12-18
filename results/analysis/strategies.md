# Selection strategies — regret = accuracy(chosen) / accuracy(winner) − 1

Representatives per class (lowest mean relative accuracy over all scenarios): {'weighting': 'M6', 'kernel': 'M4', 'dml': 'X1', 'match_repl': 'M3', 'balancing': 'M8', 'match_norepl': 'M2', 'cate_ml': 'X3'}

| strategy                                            |   mean_regret_all |   median_regret_all |   within10_all |   regret_acic_linear |   regret_acic_nonlinear |   regret_ihdp |   regret_lalonde_cps |   regret_lalonde_psid |
|:----------------------------------------------------|------------------:|--------------------:|---------------:|---------------------:|------------------------:|--------------:|---------------------:|----------------------:|
| oracle                                              |             0     |               0     |          1     |                0     |                   0     |         0     |                0     |                 0     |
| always_EB (M8)                                      |             3.414 |               3.075 |          0.059 |                3.919 |                   3.459 |         0.615 |                6.237 |                 0     |
| always_DML (X1)                                     |             1.316 |               0     |          0.765 |                0     |                   0.082 |         0.346 |                0     |                21.377 |
| always_PSM (M1)                                     |             5.449 |               5.192 |          0     |                5     |                   6.214 |         2.21  |                2.32  |                 8.388 |
| by_AUC (<0.8 → X1, else M8)                         |             0.426 |               0     |          0.765 |                0     |                   0.082 |         0.346 |                6.237 |                 0     |
| rule_H3 (overlap>0.5 & outside<0.05 → DML, else EB) |             0.426 |               0     |          0.765 |                0     |                   0.082 |         0.346 |                6.237 |                 0     |
| rule_H2 (controls e<0.01 > 0.5 → EB, else DML)      |             0.426 |               0     |          0.765 |                0     |                   0.082 |         0.346 |                6.237 |                 0     |

- rule_H3 − always_EB (M8): mean regret difference -2.988 (bootstrap 95 % -4.032 … -1.975; negative = rule better)
- rule_H3 − always_DML (X1): mean regret difference -0.891 (bootstrap 95 % -3.772 … +1.101; negative = rule better)
- rule_H3 − by_AUC (<0.8 → X1, else M8): mean regret difference +0.000 (bootstrap 95 % +0.000 … +0.000; negative = rule better)