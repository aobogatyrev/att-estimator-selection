"""analyze_stage_c.py — stage C of protocol v1.2: controlled violation of common support (H5a–H5d).

    python analyze_stage_c.py [--out results/analysis]

Inputs: results/acic2016_support/{runs,diagnostics_runs}.csv (5 settings × 2 directions × 3 τ × 20 reps × 8 estimators)
and the untrimmed baseline (τ = 0) from results/acic2016/runs.csv (same settings, replications 1–20).
Output: stage_c.md (tables + verdicts) and stage_c_rmse.csv.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
M = ["M1", "M2", "M3", "M4", "M6", "M8", "X1", "X4"]
ML = ["X1", "X4"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/analysis")
    a = ap.parse_args()
    out = ROOT / a.out; out.mkdir(parents=True, exist_ok=True)

    r = pd.read_csv(ROOT / "results/acic2016_support/runs.csv")
    d = pd.read_csv(ROOT / "results/acic2016_support/diagnostics_runs.csv")
    settings, reps = sorted(r.setting.unique()), sorted(r.rep.unique())
    base = pd.read_csv(ROOT / "results/acic2016/runs.csv")
    base = base[(base.direction == "none") & base.setting.isin(settings) & base.rep.isin(reps) & base.config_id.isin(M)]
    allr = pd.concat([base, r], ignore_index=True)

    g = allr.groupby(["direction", "tau", "setting", "config_id"])["bias"]
    rmse = g.apply(lambda b: float(np.sqrt(np.mean(b ** 2)))).unstack()[M]
    bias = g.mean().unstack()[M]
    rmse.to_csv(out / "stage_c_rmse.csv", float_format="%.4f")
    best = rmse.min(axis=1)
    regret_dml = rmse["X1"] / best - 1
    best_ml = rmse[ML].min(axis=1)

    dg = d.groupby(["direction", "tau"])
    diag = dg[["frac_treated_outside_support", "frac_treated_outside_support_gbm", "overlap_coef", "overlap_coef_gbm",
               "ess_control_per_treated", "n_control_kept"]].mean()
    h5a = dg["frac_treated_outside_support"].apply(lambda x: float((x > 0.05).mean()))
    h5d = dg["frac_treated_outside_support_gbm"].apply(lambda x: float((x > 0.05).mean()))

    L = ["# Stage C — controlled violation of common support (protocol v1.2, H5a–H5d)\n",
         f"Settings {settings}, replications {reps[0]}–{reps[-1]}, estimators {M}; baseline τ = 0 from the main run.\n",
         "## Mean diagnostics by direction and τ\n", diag.round(3).to_markdown(), "",
         "## RMSE by direction, τ and setting\n", rmse.round(3).to_markdown(), "",
         "## Mean bias\n", bias.round(3).to_markdown(), "",
         "## Mean RMSE over the five settings (relative to τ = 0)\n"]
    mean_rmse = rmse.groupby(level=[0, 1]).mean()
    base_row = mean_rmse.loc[("none", 0.0)]
    L += [pd.concat([mean_rmse.round(3), (mean_rmse / base_row).round(2).add_prefix("rel_")], axis=1).to_markdown(), ""]

    # verdicts
    L.append("## Pre-registered checks\n")
    def share(dirn, tau, s):
        return s.loc[(dirn, tau)] if (dirn, tau) in s.index else np.nan
    a1 = all(share("logit", t, h5a) >= 0.8 for t in (0.2, 0.3))
    a2 = all(1 - share("mu0", t, h5a) >= 0.8 for t in (0.1, 0.2, 0.3))
    L.append(f"- **H5a** — D1 (logit): share of replications with estimated outside-support > 0.05 = "
             + ", ".join(f"τ={t}: {share('logit', t, h5a):.2f}" for t in (0.1, 0.2, 0.3))
             + "; D2 (mu0): " + ", ".join(f"τ={t}: {share('mu0', t, h5a):.2f}" for t in (0.1, 0.2, 0.3))
             + f". Criterion (≥ 0.80 at τ ≥ 0.2 under D1; ≤ 0.20 under D2): **{'confirmed' if a1 and a2 else 'rejected'}**.")
    med = regret_dml.groupby(level=[0, 1]).median()
    b_ok = all(med.loc[("logit", t)] < 0.25 for t in (0.1, 0.2, 0.3))
    L.append(f"- **H5b** — median regret of always-DML under D1: " + ", ".join(f"τ={t}: {med.loc[('logit', t)]:.2f}" for t in (0.1, 0.2, 0.3))
             + f" (under D2: " + ", ".join(f"τ={t}: {med.loc[('mu0', t)]:.2f}" for t in (0.1, 0.2, 0.3)) + f"). Criterion (< 0.25): **{'confirmed' if b_ok else 'rejected'}**.")
    eb_wins = (rmse["M8"] < best_ml).groupby(level=[0, 1]).mean()
    reg_gt1 = (regret_dml > 1).groupby(level=[0, 1]).mean()
    c_ok = all(eb_wins.loc[("mu0", t)] >= 0.8 and reg_gt1.loc[("mu0", t)] >= 0.8 for t in (0.2, 0.3))
    L.append(f"- **H5c** — under D2, share of (setting, τ) scenarios where EB beats every ML estimator: "
             + ", ".join(f"τ={t}: {eb_wins.loc[('mu0', t)]:.2f}" for t in (0.1, 0.2, 0.3))
             + "; share with regret of always-DML > 1: " + ", ".join(f"τ={t}: {reg_gt1.loc[('mu0', t)]:.2f}" for t in (0.1, 0.2, 0.3))
             + f". Criterion (both ≥ 0.80 at τ ≥ 0.2): **{'confirmed' if c_ok else 'rejected'}**.")
    d_ok = all(share("mu0", t, h5d) >= 0.5 for t in (0.2, 0.3))
    L.append(f"- **H5d (exploratory)** — share of D2 replications with GBM-based outside-support > 0.05: "
             + ", ".join(f"τ={t}: {share('mu0', t, h5d):.2f}" for t in (0.1, 0.2, 0.3))
             + f" (D1: " + ", ".join(f"τ={t}: {share('logit', t, h5d):.2f}" for t in (0.1, 0.2, 0.3)) + f"). Criterion (≥ 0.50 at τ ≥ 0.2): **{'confirmed' if d_ok else 'rejected'}**.")
    win = rmse.idxmin(axis=1)
    L.append("\n## Winners by scenario\n")
    L.append(pd.DataFrame({"winner": win, "best_classical": rmse[[m for m in M if m[0] == 'M']].idxmin(axis=1),
                           "regret_always_DML": regret_dml.round(2), "regret_always_EB": (rmse["M8"] / best - 1).round(2),
                           "regret_always_CF": (rmse["X4"] / best - 1).round(2)}).to_markdown())
    text = "\n".join(L)
    (out / "stage_c.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
