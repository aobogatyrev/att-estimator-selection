# Data

LaLonde (Dehejia–Wahba) and IHDP are provided by the submodule: `cd external/psm-benchmark && python data/download.py`
(see `external/psm-benchmark/data/README.md`).

## ACIC 2016 (Dorie et al. 2019)

Source: the R package `aciccomp2016` from [vdorie/aciccomp](https://github.com/vdorie/aciccomp)
(`remotes::install_github("vdorie/aciccomp/2016")`): `input_2016` — 4,802 units × 58 covariates of the
Collaborative Perinatal Project (3 categorical: `x_2`, `x_21`, `x_24`), `parameters_2016` — 77 generator settings
(`model.trt` linear/polynomial/step, `root.trt` 0.35/0.65, `overlap.trt` full/one-term, `model.rsp`, `alignment`,
`te.hetero`), `dgp_2016(input_2016, setting, rep)` — the competition's stored seeds, so every (setting, rep) is
reproduced exactly.

Export: `Rscript data/acic2016/export_acic2016.R` (stage A: 77 settings × replication 1, ~20 s) and
`Rscript data/acic2016/export_acic2016.R --settings <ids> --reps 1:30` (stage B, the settings fixed in Appendix A
of the protocol). Files: `parameters.csv`, `covariates_raw.csv.gz`, `covariates.csv.gz` (categorical levels with
fewer than 50 units pooled into "other", one-hot with the modal level as reference → 69 numeric columns),
`sims/sNN_rRRR.csv.gz` (`z, y, y0, y1, mu0, mu1, e`), `checksums.md5`. Loader: `attsel.load_dataset("acic2016", setting=s, rep=r)`;
true ATT of a replication = `mean(mu1 − mu0 | z = 1)` (setting 1, rep 1: 2.7219, N1 = 858).

Stage A diagnostics and the scenario selection: `python select_acic_scenarios.py` → `results/acic2016/`.
