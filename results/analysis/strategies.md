# Selection strategies — regret = accuracy(chosen) / accuracy(winner) − 1

Representatives per class (lowest mean relative accuracy over all scenarios): {'match_norepl': 'M2', 'kernel': 'M4', 'cate_ml': 'X3', 'weighting': 'M6', 'dml': 'X1', 'balancing': 'M8', 'match_repl': 'M3'}

| strategy                                            |   mean_regret_all |   median_regret_all |   within10_all |   regret_acic_linear |   regret_acic_nonlinear |   regret_ihdp |   regret_lalonde_cps |   regret_lalonde_psid |
|:----------------------------------------------------|------------------:|--------------------:|---------------:|---------------------:|------------------------:|--------------:|---------------------:|----------------------:|
| oracle                                              |             0     |               0     |          1     |                0     |                   0     |         0     |                0     |                 0     |
| always_EB (M8)                                      |             3.23  |               3.12  |          0.059 |                3.954 |                   3.041 |         0.615 |                6.237 |                 0     |
| always_DML (X1)                                     |             1.302 |               0     |          0.765 |                0     |                   0.051 |         0.346 |                0     |                21.377 |
| always_PSM (M1)                                     |             5.109 |               5.315 |          0     |                5.158 |                   5.374 |         2.21  |                2.32  |                 8.388 |
| by_AUC (<0.8 → X1, else M8)                         |             0.411 |               0     |          0.765 |                0     |                   0.051 |         0.346 |                6.237 |                 0     |
| rule_H3 (overlap>0.5 & outside<0.05 → DML, else EB) |             0.411 |               0     |          0.765 |                0     |                   0.051 |         0.346 |                6.237 |                 0     |
| rule_H2 (controls e<0.01 > 0.5 → EB, else DML)      |             0.411 |               0     |          0.765 |                0     |                   0.051 |         0.346 |                6.237 |                 0     |

- rule_H3 − always_EB (M8): mean regret difference -2.818 (bootstrap 95 % -3.772 … -1.902; negative = rule better)
- rule_H3 − always_DML (X1): mean regret difference -0.891 (bootstrap 95 % -3.772 … +1.101; negative = rule better)
- rule_H3 − by_AUC (<0.8 → X1, else M8): mean regret difference +0.000 (bootstrap 95 % +0.000 … +0.000; negative = rule better)