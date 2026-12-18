"""make_tables2.py — LaTeX tables T1–T7 of article 2 from the analysis outputs (booktabs; natbib-agnostic).

    python make_tables2.py [--out paper/tables]

T1 diagnostics (closed list)            attsel.diagnostics.DIAGNOSTICS
T2 estimators and classes               psmbench.configs
T3 scenarios: generator + diagnostics   results/analysis/scenarios.csv
T4 accuracy 9 estimators × 17 scenarios results/analysis/scenarios.csv
T5 pre-registered checks H1–H3          results/analysis/hypotheses.md (recomputed here from scenarios.csv)
T6 regret of selection strategies        results/analysis/strategies.csv
T7 stage C: mean RMSE by direction and τ results/analysis/stage_c_rmse.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from attsel import DIAGNOSTICS  # noqa: E402
from analyze import wilson, METHODS, CLASSICAL, MATCHING, ML, TIE  # noqa: E402

GROUP = {"n_treated": "size", "n_control": "size", "ratio_n1_n0": "size", "mean_abs_smd_before": "balance",
         "max_abs_smd_before": "balance", "frac_treated_outside_support": "support", "frac_control_e_lt_001": "support",
         "frac_treated_e_gt_099": "support", "overlap_coef": "overlap", "bhattacharyya": "overlap",
         "ess_control_ipw": "weights", "ess_control_ipw_rel": "weights", "ess_control_per_treated": "weights",
         "max_control_weight_share": "weights", "auc_lr": "fit (contrast)"}
LABEL = {"lalonde_psid": "LaLonde--PSID", "lalonde_cps": "LaLonde--CPS", "ihdp": "IHDP"}


def tex(s: str) -> str:
    return s.replace("_", r"\_").replace("%", r"\%").replace("&", r"\&")


def table(cols, rows, caption, label, colspec=None, note=None, size=r"\small", colsep=None):
    colspec = colspec or "l" + "r" * (len(cols) - 1)
    out = [r"\begin{table}[htbp]", r"\centering", size] + ([rf"\setlength{{\tabcolsep}}{{{colsep}}}"] if colsep else []) + [rf"\caption{{{caption}}}", rf"\label{{{label}}}",
           rf"\begin{{tabular}}{{{colspec}}}", r"\toprule", " & ".join(cols) + r" \\", r"\midrule"]
    out += [" & ".join(str(c) for c in r) + r" \\" for r in rows]
    out += [r"\bottomrule", r"\end{tabular}"]
    if note:
        out += [r"\par\smallskip", r"\begin{minipage}{0.95\linewidth}\footnotesize " + note + r"\end{minipage}"]
    out += [r"\end{table}", ""]
    return "\n".join(out)


def scen_label(s):
    return LABEL[s] if s in LABEL else f"ACIC~{int(s[-2:])}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="paper/tables")
    a = ap.parse_args()
    out = ROOT / a.out; out.mkdir(parents=True, exist_ok=True)
    sc = pd.read_csv(ROOT / "results/analysis/scenarios.csv", index_col=0)
    pars = pd.read_csv(ROOT / "data/acic2016/parameters.csv").set_index("setting")

    # T1
    rows = [(GROUP[k], rf"\texttt{{{tex(k)}}}", tex(d)) for k, d in DIAGNOSTICS]
    (out / "T1_diagnostics.tex").write_text(table(
        ["Group", "Diagnostic", "Definition"], rows,
        "The closed list of pre-estimation diagnostics. All are computed from $(X, T)$ with one logistic propensity model "
        "(main effects) and never use the outcome.", "tab:diagnostics", colspec=r"l l p{8.2cm}", size=r"\footnotesize"))

    # T2
    est = [("M1", "PSM 1:1 NN with replacement, LR, caliper 0.2\\,SD(logit)", "matching (with replacement)", "Abadie--Imbens"),
           ("M2", "PSM 1:1 NN without replacement, LR", "matching (without replacement)", "bootstrap"),
           ("M3", "PSM 3:1 NN with replacement, LR", "matching (with replacement)", "Abadie--Imbens"),
           ("M4", "kernel matching, Epanechnikov, $h = 0.06$", "kernel matching", "bootstrap"),
           ("M6", "IPW for the ATT, normalised, trimmed at $\\hat e > 0.99$", "weighting", "bootstrap"),
           ("M8", "entropy balancing (first moments; second for continuous)", "balancing", "bootstrap"),
           ("X1", "DML-IRM, ATTE score, GBM nuisances, 5-fold cross-fitting", "orthogonalised ML", "analytic"),
           ("X3", "X-learner, GBM base learners", "heterogeneous-effect ML", "bootstrap"),
           ("X4", "causal forest (CausalForestDML, 1\\,000 honest trees)", "heterogeneous-effect ML", "analytic")]
    (out / "T2_estimators.tex").write_text(table(
        ["ID", "Estimator", "Class", "SE"], est,
        "Estimators and the classes a selection rule chooses between. Configurations are those of \\citet{timrova2026} "
        "and are unchanged (psm-benchmark v1.0.0).", "tab:estimators", colspec=r"l p{7.2cm} l l", size=r"\footnotesize"))

    # T3 scenarios
    rows = []
    for s, r in sc.iterrows():
        if s.startswith("acic"):
            p = pars.loc[int(s[-2:])]
            ab = {"linear": "lin", "polynomial": "poly", "step": "step", "exponential": "exp"}
            gen = f"{ab[p['model.trt']]}/{ab[p['model.rsp']]}/{p['root.trt']:.2f}/{p['te.hetero']}"
        else:
            gen = {"lalonde_psid": "NSW + PSID-1", "lalonde_cps": "NSW + CPS-1", "ihdp": "Hill (2011) B"}[s]
        rows.append((scen_label(s), gen, f"{int(r.n_treated)}", f"{int(r.n_control)}", f"{r.overlap_coef:.2f}",
                     f"{r.frac_treated_outside_support:.3f}", f"{r.frac_control_e_lt_001:.3f}", f"{r.ess_control_per_treated:.2f}",
                     f"{r.max_abs_smd_before:.2f}", f"{r.auc_lr:.2f}"))
    (out / "T3_scenarios.tex").write_text(table(
        ["Scenario", "Generator (trt/rsp/rate/het.) or source", "$N_1$", "$N_0$", "ovl.", "outside", "$e<0.01$",
         r"ESS$_0/N_1$", r"max$|$SMD$|$", "AUC"], rows,
        "The 17 base scenarios and their pre-estimation diagnostics (ACIC: mean over replications; $N_1$, $N_0$ rounded). "
        "ovl.: overlap coefficient of the logit-propensity densities; outside: share of treated outside the control support; "
        "$e<0.01$: share of controls with $\\hat e(X) < 0.01$; ESS$_0/N_1$: effective sample size of the controls after IPW per treated unit.",
        "tab:scenarios", colspec=r"l l r r r r r r r r", size=r"\scriptsize", colsep="2.5pt"))

    # T4 accuracy
    rows = []
    for s, r in sc.iterrows():
        cells = []
        best = r[METHODS].min()
        for m in METHODS:
            v = r[m]
            if pd.isna(v):
                cells.append("--"); continue
            txt = f"{v:,.0f}".replace(",", "\\,") if s.startswith("lalonde") else f"{v:.3f}"
            cells.append(rf"\textbf{{{txt}}}" if v <= best * (1 + TIE) else txt)
        rows.append((scen_label(s),) + tuple(cells))
    (out / "T4_accuracy.tex").write_text(table(
        ["Scenario"] + METHODS, rows,
        "Accuracy of the nine estimators in the 17 scenarios: RMSE of the ATT estimate over replications (ACIC: 50; IHDP: 100) "
        "and $|$mean bias$|$ in USD against the experimental benchmark of 1\\,794 USD (LaLonde; 10 seeds on PSID, 5 on CPS). "
        "Bold: within 5\\,\\% of the best estimator in the scenario.", "tab:accuracy", size=r"\scriptsize", colsep="3.5pt"))

    # T5 checks
    acc = sc[METHODS]
    checks = [
        ("H1a", r"ESS$_0/N_1 < 1$ $\rightarrow$ matching without replacement discards $>10\,\%$ of the treated",
         sc.ess_control_per_treated < 1, sc.used_M2 < 0.9),
        ("H1b", r"ESS$_0/N_1 < 1$ $\rightarrow$ M2 at least 20\,\% worse than M1", sc.ess_control_per_treated < 1, acc.M2 > 1.2 * acc.M1),
        ("H1c", r"ESS$_0/N_1 < 1$ $\rightarrow$ weighting or balancing beats every matching estimator", sc.ess_control_per_treated < 1,
         acc[["M6", "M8"]].min(axis=1) < acc[MATCHING].min(axis=1)),
        ("H2", r"share of controls with $e<0.01$ $>0.5$ $\rightarrow$ kernel matching $\ge 3\times$ worse than the best classical",
         sc.frac_control_e_lt_001 > 0.5, acc.M4 >= 3 * acc[CLASSICAL].min(axis=1)),
        ("H3", r"overlap $>0.5$ and outside $<0.05$ $\rightarrow$ an ML estimator beats the best classical by $>5\,\%$",
         (sc.overlap_coef > 0.5) & (sc.frac_treated_outside_support < 0.05), acc[ML].min(axis=1) < acc[CLASSICAL].min(axis=1) * (1 - TIE)),
    ]
    rows = []
    for name, text, cond, pred in checks:
        k, n = int((pred & cond).sum()), int(cond.sum()); lo, hi = wilson(k, n)
        k2, n2 = int((~pred & ~cond).sum()), int((~cond).sum())
        rows.append((name, text, f"{k}/{n}", f"{lo:.2f}--{hi:.2f}", f"{k2}/{n2}"))
    (out / "T5_checks.tex").write_text(table(
        ["Rule", "Condition $\\rightarrow$ consequent", "Holds", "95\\,\\% Wilson", "Contrast"], rows,
        "Pre-registered rules applied as stated to the 17 scenarios. Holds: scenarios in which the consequent is true among those "
        "meeting the condition; Contrast: scenarios in which the consequent is false among those not meeting it.",
        "tab:checks", colspec=r"l p{8.6cm} r l r", size=r"\footnotesize"))

    # T6 strategies
    st = pd.read_csv(ROOT / "results/analysis/strategies.csv", index_col=0)
    names = {"oracle": "oracle", "always_EB (M8)": "always EB (M8)", "always_DML (X1)": "always DML (X1)",
             "always_PSM (M1)": "always PSM (M1)", "by_AUC (<0.8 → X1, else M8)": "by AUC ($<0.8$: X1, else M8)",
             "rule_H3 (overlap>0.5 & outside<0.05 → DML, else EB)": "rule H3 (support covered: X1, else M8)",
             "rule_H2 (controls e<0.01 > 0.5 → EB, else DML)": "rule H2 (irrelevant controls: M8, else X1)"}
    rows = [(names.get(k, k), f"{v.mean_regret_all:.2f}", f"{v.median_regret_all:.2f}", f"{v.within10_all:.2f}",
             f"{v.regret_acic_linear:.2f}", f"{v.regret_acic_nonlinear:.2f}", f"{v.regret_ihdp:.2f}", f"{v.regret_lalonde_cps:.2f}",
             f"{v.regret_lalonde_psid:.2f}") for k, v in st.iterrows()]
    (out / "T6_strategies.tex").write_text(table(
        ["Strategy", "mean", "median", r"$\le 10\,\%$", "ACIC lin.", "ACIC nonlin.", "IHDP", "CPS", "PSID"], rows,
        "Regret of selection strategies, accuracy(chosen)/accuracy(best) $- 1$: mean and median over the 17 scenarios, share of scenarios "
        "within 10\\,\\% of the best estimator, and mean regret by group.", "tab:strategies", size=r"\scriptsize", colsep="3.5pt"))

    # T7 stage C
    rm = pd.read_csv(ROOT / "results/analysis/stage_c_rmse.csv")
    M8 = [m for m in METHODS if m in rm.columns]
    base = rm[rm.direction == "none"][M8].mean()
    rows = [("none", "0", *[f"{base[m]:.2f}" for m in M8])]
    for d, dn in (("logit", "D1 (propensity)"), ("mu0", "D2 (outcome)")):
        for t, g in rm[rm.direction == d].groupby("tau"):
            mean = g[M8].mean()
            rows.append((dn, f"{t:.1f}", *[f"{mean[m]:.2f} ({mean[m] / base[m]:.1f})" for m in M8]))
    (out / "T7_stage_c.tex").write_text(table(
        ["Direction", r"$\tau$"] + M8, rows,
        "Stage C: mean RMSE over the five settings (1, 5, 7, 29, 49; 20 replications) after removing the controls beyond the "
        "$(1-\\tau)$ treated quantile along the logistic propensity (D1) or the true baseline outcome $\\mu_0(X)$ (D2); in parentheses "
        "the ratio to $\\tau = 0$.", "tab:stagec", size=r"\scriptsize", colsep="3pt"))
    print("tables written to", out)


if __name__ == "__main__":
    main()
