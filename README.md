# att-estimator-selection

Do pre-estimation diagnostics of overlap and balance predict which ATT estimator will be accurate?
Code, data pipeline and pre-registered protocol of the article

> Timrova N., Lobyntsev A., Bogatyrev O. *Pre-estimation diagnostics predict which ATT estimator works:
> evidence from four benchmarks* (in preparation, 2027).

This is the follow-up to [psm-benchmark](https://github.com/aobogatyrev/psm-benchmark)
(*Does machine learning improve propensity score matching?*, Вісник ЧНУ, 2026; Zenodo
[10.5281/zenodo.24061648](https://doi.org/10.5281/zenodo.24061648)). All estimators, the LaLonde / IHDP loaders and
the balance tools are taken from that repository unchanged: it is included as the git submodule
`external/psm-benchmark`, pinned to tag `v1.0.0` — exactly the version archived at Zenodo. Everything here is new:
the outcome-free diagnostics, the ACIC 2016 pipeline, the scenario selection, the rule-building and validation code.

## Protocol

The experiment is pre-registered in [PROTOCOL.md](PROTOCOL.md) (English summary) and
`docs/protocol_v1.2_uk.docx` (full text, Ukrainian): hypotheses H0–H4, the closed list of diagnostics, the
estimator set, the data, the metric (regret against the oracle), leave-one-group-out validation and the criteria
for a positive, partial or negative result. Changes are logged there with date and reason.

## Setup

```bash
git clone --recurse-submodules https://github.com/aobogatyrev/att-estimator-selection.git
cd att-estimator-selection
pip install -r external/psm-benchmark/requirements.txt -r requirements.txt
(cd external/psm-benchmark && python data/download.py)        # LaLonde and IHDP (~18 MB, md5-verified)
Rscript data/acic2016/export_acic2016.R                        # ACIC 2016, stage A: 77 settings × replication 1 (~20 s)
python -m pytest -q tests
```

The ACIC export needs R ≥ 4.1; the script installs the package `aciccomp2016`
([vdorie/aciccomp](https://github.com/vdorie/aciccomp)) from GitHub on first use. Because the package stores the
competition's random seeds, every (setting, replication) file is reproduced bit-for-bit — compare with
`data/acic2016/checksums.md5`.

## Pipeline

| Step | Command | Output |
|------|---------|--------|
| Diagnostics of the four benchmarks of psm-benchmark | `python make_diagnostics.py` | `results/diagnostics/T6_diagnostics.{csv,md}` |
| Stage A: diagnostics of all 77 ACIC settings and scenario selection (protocol §5.2) | `python select_acic_scenarios.py` | `results/acic2016/diagnostics_rep1.csv`, `selected_scenarios.csv`, `appendix_A.md` |
| Stage B: export of the selected settings | `Rscript data/acic2016/export_acic2016.R --settings 1,3,5,7,10,13,17,18,20,29,34,44,49,68 --reps 1:30` | `data/acic2016/sims/` (420 files, ~2 min) |
| Main run of the estimators on the selected scenarios (resumable; `--jobs N` processes) | `python run_acic.py` | `results/acic2016/runs.csv`, `diagnostics_runs.csv` |
| Hypothesis checks, strategies, rule, leave-one-group-out validation | `python analyze.py` | `results/analysis/` |
| Stage C analysis (H5a–H5d) | `python analyze_stage_c.py` | `results/analysis/stage_c.md` |
| Figures F1–F4 of the article (English; `--lang uk` for Ukrainian) | `python make_figures2.py` | `results/figures/` |
| Stage C: controlled support violation (protocol v1.2, two directions × τ ∈ {0.1, 0.2, 0.3}) | `python run_acic.py --settings 1,5,7,29,49 --reps 1-20 --configs M1,M2,M3,M4,M6,M8,X1,X4 --support logit --tau 0.1,0.2,0.3 --out results/acic2016_support` and the same with `--support mu0` | `results/acic2016_support/` |

Runtime of one (setting, replication) with all eight estimators and bootstrap B = 100: about 11 minutes on one core
(X3 ≈ 9 min, M4 and M8 ≈ 1 min each, the rest seconds), i.e. ≈ 75 core-hours for the 420 pairs — run with
`--jobs` equal to the number of cores and let it resume after interruptions.

## Layout

```
att-estimator-selection/
  attsel/
    __init__.py           puts external/psm-benchmark on sys.path; load_dataset() = psmbench datasets + acic2016
    diagnostics.py        the 15 outcome-free diagnostics (diagnose(df, spec), DIAGNOSTICS)
    acic.py               load_acic2016(setting, rep) → (df, DatasetSpec); true ATT = mean(mu1 − mu0 | z = 1)
    support.py            stage C: trim_support(df, spec, tau, direction) along the logit or the mu0 direction; support_gbm()
  data/acic2016/
    export_acic2016.R     export from aciccomp2016; parameters.csv; checksums.md5 (sims/ and *.csv.gz are not tracked)
  make_diagnostics.py     T6 for LaLonde-PSID, LaLonde-CPS, NSW experiment, IHDP
  select_acic_scenarios.py  stage A (--strata ess|overlap, --per-stratum, --force-extremes)
  run_acic.py             main run (14 settings × 50 replications × 9 estimators) and stage C (--support, --tau); resumable
  analyze.py              scenarios table, H1–H4 checks, regret of strategies, tree, leave-one-group-out, per-replication view
  results/diagnostics/    T6_diagnostics.csv / .md
  results/acic2016/       diagnostics_rep1.csv, selected_scenarios.csv, appendix_A.md
  docs/                   protocol_v1.2_uk.docx
  external/psm-benchmark  submodule, tag v1.0.0
  tests/test_smoke.py
```

## Data

ACIC 2016: Dorie V., Hill J., Shalit U., Scott M., Cervone D. (2019). Automated versus do-it-yourself methods for
causal inference: lessons learned from a data analysis competition. *Statistical Science*, 34(1), 43–68.
Covariates of the Collaborative Perinatal Project as shipped in `aciccomp2016::input_2016` (4,802 × 58; the three
categorical variables are one-hot coded after pooling levels with fewer than 50 units). LaLonde and IHDP: see
`external/psm-benchmark/data/README.md`.

## Authors and license

Nadiia Timrova, Andrii Lobyntsev, Oleksandr Bogatyrev (Bohdan Khmelnytsky National University of Cherkasy).
MIT License.
