# Appendix A. Selected ACIC 2016 settings (protocol v1.1)

Diagnostics on replication 1; strata = terciles of ess_control_per_treated (low <= 0.484 < mid <= 1.378 < high) x treatment model (linear / nonlinear); 2 settings per stratum closest to the stratum median of overlap_coef; plus the 2 settings with the smallest ess_control_per_treated.

Stratum sizes: high/linear: 2, high/nonlinear: 24, low/linear: 2, low/nonlinear: 24, mid/linear: 2, mid/nonlinear: 23

|   setting | model.trt   | overlap.trt   |   root.trt | model.rsp   | te.hetero   | stratum        | reason                  |   n_treated |   overlap_coef |   ess_control_per_treated |   frac_control_e_lt_001 |   frac_treated_outside_support |   max_abs_smd_before |   auc_lr |
|----------:|:------------|:--------------|-----------:|:------------|:------------|:---------------|:------------------------|------------:|---------------:|--------------------------:|------------------------:|-------------------------------:|---------------------:|---------:|
|         1 | linear      | one-term      |      0.350 | linear      | high        | mid/linear     | stratum mid/linear      |         858 |          0.473 |                     1.291 |                   0.007 |                          0.000 |                1.118 |    0.798 |
|         3 | linear      | one-term      |      0.350 | linear      | none        | high/linear    | stratum high/linear     |        1420 |          0.738 |                     1.612 |                   0.001 |                          0.001 |                0.510 |    0.669 |
|         5 | linear      | one-term      |      0.350 | exponential | high        | high/linear    | stratum high/linear     |        1444 |          0.748 |                     1.637 |                   0.000 |                          0.003 |                0.396 |    0.663 |
|         7 | polynomial  | one-term      |      0.350 | exponential | high        | high/nonlinear | stratum high/nonlinear  |        1504 |          0.792 |                     1.609 |                   0.000 |                          0.000 |                0.288 |    0.643 |
|        10 | linear      | one-term      |      0.350 | exponential | high        | low/linear     | stratum low/linear      |        1191 |          0.662 |                     0.121 |                   0.000 |                          0.001 |                0.413 |    0.721 |
|        13 | linear      | one-term      |      0.650 | exponential | high        | mid/linear     | stratum mid/linear      |        2663 |          0.733 |                     0.530 |                   0.000 |                          0.000 |                0.388 |    0.663 |
|        17 | step        | one-term      |      0.650 | step        | high        | mid/nonlinear  | stratum mid/nonlinear   |        2699 |          0.805 |                     0.612 |                   0.000 |                          0.004 |                0.318 |    0.634 |
|        18 | linear      | one-term      |      0.650 | exponential | high        | low/linear     | stratum low/linear      |        2660 |          0.691 |                     0.360 |                   0.000 |                          0.007 |                0.486 |    0.697 |
|        20 | polynomial  | one-term      |      0.650 | exponential | high        | low/nonlinear  | stratum low/nonlinear   |        2887 |          0.786 |                     0.481 |                   0.000 |                          0.001 |                0.367 |    0.643 |
|        29 | polynomial  | full          |      0.350 | step        | med         | high/nonlinear | stratum high/nonlinear  |        1707 |          0.799 |                     1.384 |                   0.000 |                          0.001 |                0.319 |    0.643 |
|        34 | polynomial  | one-term      |      0.650 | step        | med         | mid/nonlinear  | stratum mid/nonlinear   |        2871 |          0.802 |                     0.507 |                   0.000 |                          0.000 |                0.274 |    0.635 |
|        44 | polynomial  | full          |      0.650 | exponential | med         | low/nonlinear  | stratum low/nonlinear   |        3132 |          0.792 |                     0.333 |                   0.000 |                          0.005 |                0.272 |    0.642 |
|        49 | step        | one-term      |      0.350 | step        | high        | low/nonlinear  | extreme control deficit |         990 |          0.572 |                     0.002 |                   0.000 |                          0.001 |                0.714 |    0.773 |
|        68 | step        | one-term      |      0.650 | exponential | med         | low/nonlinear  | extreme control deficit |        1832 |          0.367 |                     0.014 |                   0.089 |                          0.002 |                1.227 |    0.853 |

Stage B export:

    Rscript data/acic2016/export_acic2016.R --settings 1,3,5,7,10,13,17,18,20,29,34,44,49,68 --reps 1:30
