"""analyze.py — hypothesis checks, selection strategies and the rule (protocol v1.1, sections 6–8).

    python analyze.py [--out results/analysis]

Inputs
  results/acic2016/runs.csv, diagnostics_runs.csv        main run (14 settings × 30 replications × 8 estimators)
  external/psm-benchmark/results/final/runs.csv          article 1: LaLonde-PSID, LaLonde-CPS, IHDP (G1–G3)
  results/lalonde_ext/runs.csv                           X1, X3 on CPS (missing from article 1), optional
  results/diagnostics/T6_diagnostics.csv                 diagnostics of G1–G3

Scenario = one ACIC setting (accuracy = RMSE over its replications, diagnostics = mean over replications),
IHDP (RMSE over 100 replications), LaLonde-PSID and LaLonde-CPS (|mean bias| against 1,794 USD).
Outputs (--out): scenarios.csv (accuracy of every estimator + diagnostics per scenario), hypotheses.md,
strategies.csv / .md (regret per strategy and group), tree.txt, logo.csv, per_rep_acic.md (exploratory).
"""
from __future__ import annotations

import argparse
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import attsel  # noqa: F401,E402  (puts psm-benchmark on sys.path)

METHODS = ["M1", "M2", "M3", "M4", "M6", "M8", "X1", "X3", "X4"]
CLASS = {"M1": "match_repl", "M3": "match_repl", "M2": "match_norepl", "M4": "kernel",
         "M6": "weighting", "M8": "balancing", "X1": "dml", "X3": "cate_ml", "X4": "cate_ml"}
CLASSICAL = ["M1", "M2", "M3", "M4", "M6", "M8"]
MATCHING = ["M1", "M2", "M3", "M4"]
ML = ["X1", "X3", "X4"]
DIAG = ["n_treated", "n_control", "ratio_n1_n0", "overlap_coef", "bhattacharyya", "frac_treated_outside_support",
        "frac_control_e_lt_001", "frac_treated_e_gt_099", "ess_control_ipw_rel", "ess_control_per_treated",
        "max_control_weight_share", "mean_abs_smd_before", "max_abs_smd_before", "auc_lr"]
TIE = 0.05  # estimators within 5 % of the winner count as winners (protocol §7.1)


def wilson(k: int, n: int, z: float = 1.96):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (max(0.0, c - h), min(1.0, c + h))


# ----------------------------------------------------------------------------- scenarios
def build_scenarios(lalonde_metric: str = "abs_bias") -> pd.DataFrame:
    rows = []
    # ACIC 2016
    r = pd.read_csv(ROOT / "results/acic2016/runs.csv")
    d = pd.read_csv(ROOT / "results/acic2016/diagnostics_runs.csv")
    pars = pd.read_csv(ROOT / "data/acic2016/parameters.csv").set_index("setting")
    for s, g in r.groupby("setting"):
        row = {"scenario": f"acic_s{s:02d}", "group": "acic_" + ("linear" if pars.loc[s, "model.trt"] == "linear" else "nonlinear"),
               "metric": "rmse", "n_reps": int(g["rep"].nunique())}
        for m in METHODS:
            b = g.loc[g.config_id == m, "bias"].values
            row[m] = float(np.sqrt(np.mean(b ** 2)))
            row[f"used_{m}"] = float(g.loc[g.config_id == m, "frac_treated_used"].median())
            row[f"cover_{m}"] = float(g.loc[g.config_id == m, "covered"].mean())
        row.update(d.loc[d.setting == s, DIAG].mean().to_dict())
        rows.append(row)
    # article 1: PSID, CPS, IHDP
    a1 = pd.read_csv(ROOT / "external/psm-benchmark/results/final/runs.csv")
    ext = ROOT / "results/lalonde_ext/runs.csv"
    if ext.exists():
        a1 = pd.concat([a1, pd.read_csv(ext)], ignore_index=True)
    t6 = pd.read_csv(ROOT / "results/diagnostics/T6_diagnostics.csv").set_index("diagnostic")
    for ds, name, grp, metric in [("lalonde_dw_psid", "lalonde_psid", "lalonde_psid", lalonde_metric),
                                  ("lalonde_dw_cps", "lalonde_cps", "lalonde_cps", lalonde_metric),
                                  ("ihdp", "ihdp", "ihdp", "rmse")]:
        g = a1[a1.dataset == ds]
        row = {"scenario": name, "group": grp, "metric": metric, "n_reps": int(g["seed"].nunique() if ds != "ihdp" else g["rep"].nunique())}
        for m in METHODS:
            b = g.loc[g.config_id == m, "bias"].values
            if len(b) == 0:
                row[m] = np.nan; continue
            row[m] = float(np.sqrt(np.mean(b ** 2))) if metric == "rmse" else float(abs(b.mean()))
            row[f"used_{m}"] = float(g.loc[g.config_id == m, "frac_treated_used"].median())
            row[f"cover_{m}"] = float(g.loc[g.config_id == m, "covered"].mean())
        row.update({k: float(t6.loc[k, ds]) for k in DIAG})
        rows.append(row)
    sc = pd.DataFrame(rows).set_index("scenario")
    acc = sc[METHODS]
    sc["winner"] = acc.idxmin(axis=1)
    sc["best_classical"] = acc[CLASSICAL].idxmin(axis=1)
    sc["best_matching"] = acc[MATCHING].idxmin(axis=1)
    sc["best_ml"] = acc[ML].idxmin(axis=1)
    sc["winner_class"] = sc["winner"].map(CLASS)
    # coarse label for the rule: the two ML classes tie within 5 % in most scenarios, so the rule decides
    # ml vs balancing vs matching vs kernel vs weighting (protocol §7.1: tied classes count as correct)
    sc["winner_coarse"] = sc["winner_class"].replace({"dml": "ml", "cate_ml": "ml"})
    sc["tied_classes"] = [",".join(sorted({CLASS[m] for m in METHODS if acc.loc[i, m] <= acc.loc[i].min() * (1 + TIE)}))
                          for i in sc.index]
    return sc


# ----------------------------------------------------------------------------- hypotheses
def check_hypotheses(sc: pd.DataFrame) -> str:
    acc = sc[METHODS]
    out = ["# Pre-registered checks (protocol §2, §7.3)\n",
           f"{len(sc)} scenarios: {', '.join(sc.index)}\n"]

    def report(title, cond, pred, contrast_pred=None):
        """cond: boolean Series (antecedent); pred: boolean Series (consequent)."""
        k, n = int((pred & cond).sum()), int(cond.sum())
        lo, hi = wilson(k, n)
        line = f"- **{title}** — holds in {k}/{n} scenarios where the condition is met (95 % Wilson {lo:.2f}–{hi:.2f})"
        if contrast_pred is not None:
            k2, n2 = int((contrast_pred & ~cond).sum()), int((~cond).sum())
            lo2, hi2 = wilson(k2, n2)
            line += f"; contrast — the consequent fails as predicted in {k2}/{n2} scenarios where it is not met ({lo2:.2f}–{hi2:.2f})"
        out.append(line + ".")
        out.append("  - met: " + ", ".join(f"{i}{'✓' if pred[i] else '✗'}" for i in sc.index[cond]))
        out.append("  - not met: " + ", ".join(f"{i}{'✓' if (contrast_pred if contrast_pred is not None else ~pred)[i] else '✗'}" for i in sc.index[~cond]))

    # H1: ESS/N1 < 1
    c1 = sc["ess_control_per_treated"] < 1
    h1a = sc["used_M2"] < 0.9
    report("H1a: ESS/N1 < 1 → 1:1 matching without replacement discards > 10 % of the treated", c1, h1a, ~h1a)
    h1b = acc["M2"] > acc["M1"] * 1.2
    report("H1b: ESS/N1 < 1 → matching without replacement (M2) at least 20 % worse than with replacement (M1)", c1, h1b, ~h1b)
    h1c = acc[["M6", "M8"]].min(axis=1) < acc[MATCHING].min(axis=1)
    report("H1c: ESS/N1 < 1 → weighting or balancing beats every matching estimator", c1, h1c, ~h1c)
    h1d = acc["M8"] < acc[MATCHING].min(axis=1)
    report("H1c′: same with entropy balancing alone (M8 < best matching)", c1, h1d, ~h1d)
    # H2
    c2 = sc["frac_control_e_lt_001"] > 0.5
    h2 = acc["M4"] >= 3 * acc[CLASSICAL].min(axis=1)
    report("H2: share of controls with e < 0.01 > 0.5 → kernel matching ≥ 3× worse than the best classical", c2, h2, ~h2)
    # H3
    c3 = (sc["overlap_coef"] > 0.5) & (sc["frac_treated_outside_support"] < 0.05)
    h3 = acc[ML].min(axis=1) < acc[CLASSICAL].min(axis=1) * (1 - TIE)
    report("H3: overlap > 0.5 and < 5 % treated outside support → DML / X-learner beat the best classical by > 5 %", c3, h3, ~h3)
    # H4
    out.append("\n## H4: AUC of the logistic propensity model vs relative accuracy (Spearman over scenarios)\n")
    rel = acc.div(acc.min(axis=1), axis=0)
    out.append("| class / estimator | rho | p | n |\n|---|---|---|---|")
    for m in METHODS:
        ok = rel[m].notna()
        rho, p = spearmanr(sc.loc[ok, "auc_lr"], rel.loc[ok, m])
        out.append(f"| {m} ({CLASS[m]}) | {rho:.2f} | {p:.2f} | {int(ok.sum())} |")
    out.append("\nFor comparison, the same correlations with the H3 diagnostics:\n")
    out.append("| estimator | overlap_coef rho (p) | frac_control_e_lt_001 rho (p) | ess_control_per_treated rho (p) |\n|---|---|---|---|")
    for m in METHODS:
        ok = rel[m].notna()
        cells = []
        for dg in ["overlap_coef", "frac_control_e_lt_001", "ess_control_per_treated"]:
            rho, p = spearmanr(sc.loc[ok, dg], rel.loc[ok, m])
            cells.append(f"{rho:.2f} ({p:.2f})")
        out.append(f"| {m} | " + " | ".join(cells) + " |")
    return "\n".join(out)


# ----------------------------------------------------------------------------- strategies / regret
def representative(sc: pd.DataFrame, train_idx) -> dict:
    """Fixed estimator per class: lowest mean relative accuracy on the training scenarios (protocol §4)."""
    acc = sc.loc[train_idx, METHODS]
    rel = acc.div(acc.min(axis=1), axis=0).mean()
    rep = {}
    for cls in set(CLASS.values()):
        ms = [m for m in METHODS if CLASS[m] == cls]
        rep[cls] = min(ms, key=lambda m: rel[m])
    return rep


def strategies(sc: pd.DataFrame, rep: dict):
    """Return {strategy: Series of chosen estimator per scenario}."""
    acc = sc[METHODS]
    s = {
        "oracle": acc.idxmin(axis=1),
        "always_EB (M8)": pd.Series("M8", index=sc.index),
        "always_DML (X1)": pd.Series("X1", index=sc.index),
        "always_PSM (M1)": pd.Series("M1", index=sc.index),
        "by_AUC (<0.8 → X1, else M8)": pd.Series(np.where(sc["auc_lr"] < 0.8, "X1", "M8"), index=sc.index),
        "rule_H3 (overlap>0.5 & outside<0.05 → DML, else EB)": pd.Series(
            np.where((sc["overlap_coef"] > 0.5) & (sc["frac_treated_outside_support"] < 0.05), rep["dml"], rep["balancing"]), index=sc.index),
        "rule_H2 (controls e<0.01 > 0.5 → EB, else DML)": pd.Series(
            np.where(sc["frac_control_e_lt_001"] > 0.5, rep["balancing"], rep["dml"]), index=sc.index),
    }
    return s


def regret_table(sc: pd.DataFrame, strat: dict) -> pd.DataFrame:
    acc = sc[METHODS]
    best = acc.min(axis=1)
    rows = []
    for name, choice in strat.items():
        chosen = pd.Series([acc.loc[i, choice[i]] for i in sc.index], index=sc.index)
        reg = chosen / best - 1
        within = (reg <= 0.10)
        row = {"strategy": name, "mean_regret_all": reg.mean(), "median_regret_all": reg.median(), "within10_all": within.mean()}
        for grp, g in sc.groupby("group"):
            row[f"regret_{grp}"] = reg[g.index].mean()
        rows.append(row)
    return pd.DataFrame(rows).set_index("strategy")


def bootstrap_regret_diff(sc, strat, a, b, B=2000, seed=0):
    acc = sc[METHODS]; best = acc.min(axis=1)
    ra = pd.Series([acc.loc[i, strat[a][i]] for i in sc.index], index=sc.index) / best - 1
    rb = pd.Series([acc.loc[i, strat[b][i]] for i in sc.index], index=sc.index) / best - 1
    diff = (ra - rb).values
    rng = np.random.default_rng(seed)
    boots = [rng.choice(diff, len(diff), replace=True).mean() for _ in range(B)]
    return diff.mean(), np.percentile(boots, 2.5), np.percentile(boots, 97.5)


# ----------------------------------------------------------------------------- tree + leave-one-group-out
def fit_tree(sc: pd.DataFrame, idx, features):
    from sklearn.tree import DecisionTreeClassifier
    X = sc.loc[idx, features].values
    y = sc.loc[idx, "winner_coarse"].values
    t = DecisionTreeClassifier(max_depth=3, min_samples_leaf=3, random_state=0).fit(X, y)
    return t


def tree_text(t, features):
    from sklearn.tree import export_text
    return export_text(t, feature_names=list(features), decimals=3)


def logo(sc: pd.DataFrame, features):
    acc = sc[METHODS]; best = acc.min(axis=1)
    rows = []
    for grp in sc["group"].unique():
        test = sc.index[sc["group"] == grp]; train = sc.index[sc["group"] != grp]
        rep = representative(sc, train)
        t = fit_tree(sc, train, features)
        pred_cls = t.predict(sc.loc[test, features].values)
        for i, cls in zip(test, pred_cls):
            m = rep[cls] if cls != "ml" else min(ML, key=lambda k: acc.loc[train, k].div(acc.loc[train].min(axis=1)).mean())
            rows.append({"held_out_group": grp, "scenario": i, "predicted_class": cls, "chosen": m,
                         "winner": sc.loc[i, "winner"], "regret": acc.loc[i, m] / best[i] - 1,
                         "regret_always_EB": acc.loc[i, "M8"] / best[i] - 1,
                         "regret_always_DML": acc.loc[i, "X1"] / best[i] - 1,
                         "correct_within_5pct": cls in sc.loc[i, "tied_classes"].replace("dml", "ml").replace("cate_ml", "ml").split(",")})
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- exploratory: per replication (ACIC)
def per_rep_acic() -> str:
    r = pd.read_csv(ROOT / "results/acic2016/runs.csv")
    d = pd.read_csv(ROOT / "results/acic2016/diagnostics_runs.csv")
    err = r.pivot_table(index=["setting", "rep"], columns="config_id", values="bias").abs()
    used = r.pivot_table(index=["setting", "rep"], columns="config_id", values="frac_treated_used")
    dd = d.set_index(["setting", "rep"]).loc[err.index]
    out = ["# Exploratory: ACIC at the replication level (420 scenarios = setting × replication)\n",
           "Within ACIC the diagnostics vary across replications almost as much as across settings; "
           "here every (setting, rep) is a scenario with its own diagnostics and |error| of each estimator.\n"]
    out.append("Spearman correlation of |error| with the diagnostics (n = %d):\n" % len(err))
    out.append("| estimator | ess_control_per_treated | ess_control_ipw_rel | overlap_coef | max_abs_smd_before | auc_lr | n_treated |\n|---|---|---|---|---|---|---|")
    for m in METHODS:
        cells = []
        for dg in ["ess_control_per_treated", "ess_control_ipw_rel", "overlap_coef", "max_abs_smd_before", "auc_lr", "n_treated"]:
            rho, p = spearmanr(dd[dg], err[m]); cells.append(f"{rho:.2f}{'*' if p < 0.01 else ''}")
        out.append(f"| {m} | " + " | ".join(cells) + " |")
    out.append("\n(* p < 0.01)\n")
    lo = dd["ess_control_per_treated"] < 1
    out.append(f"ESS/N1 < 1 in {int(lo.sum())} of {len(lo)} replications. Share of treated kept by M2: "
               f"median {used.loc[lo, 'M2'].median():.2f} when ESS/N1 < 1 vs {used.loc[~lo, 'M2'].median():.2f} otherwise.\n")
    win = err.idxmin(axis=1)
    out.append("Winner by replication: " + ", ".join(f"{k} {v}" for k, v in win.value_counts().items()) + ".\n")
    best_cl = err[CLASSICAL].idxmin(axis=1)
    out.append("Best classical by replication: " + ", ".join(f"{k} {v}" for k, v in best_cl.value_counts().items()) + ".\n")
    mlwin = (err[ML].min(axis=1) < err[CLASSICAL].min(axis=1))
    out.append(f"ML beats the best classical in {int(mlwin.sum())}/{len(mlwin)} replications "
               f"({mlwin.mean():.2f}); median ratio best-classical / best-ML = {(err[CLASSICAL].min(axis=1) / err[ML].min(axis=1)).median():.2f}.\n")
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/analysis")
    ap.add_argument("--lalonde-metric", choices=["abs_bias", "rmse"], default="abs_bias",
                    help="LaLonde accuracy: |mean bias| over seeds (protocol) or RMSE over seeds (adds the seed variance of X1/X3)")
    a = ap.parse_args()
    out = ROOT / a.out; out.mkdir(parents=True, exist_ok=True)

    sc = build_scenarios(a.lalonde_metric)
    sc.to_csv(out / "scenarios.csv", float_format="%.4f")
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
    show = ["group", "metric", "n_reps"] + METHODS + ["winner", "best_classical", "overlap_coef", "frac_treated_outside_support",
                                                      "frac_control_e_lt_001", "ess_control_per_treated", "auc_lr"]
    print(sc[show].round(3).to_string())

    hyp = check_hypotheses(sc)
    (out / "hypotheses.md").write_text(hyp)
    print("\n" + hyp)

    rep = representative(sc, sc.index)
    strat = strategies(sc, rep)
    reg = regret_table(sc, strat)
    reg.to_csv(out / "strategies.csv", float_format="%.4f")
    lines = ["# Selection strategies — regret = accuracy(chosen) / accuracy(winner) − 1\n",
             f"Representatives per class (lowest mean relative accuracy over all scenarios): {rep}\n",
             reg.round(3).to_markdown(), ""]
    for b in ["always_EB (M8)", "always_DML (X1)", "by_AUC (<0.8 → X1, else M8)"]:
        m, lo, hi = bootstrap_regret_diff(sc, strat, "rule_H3 (overlap>0.5 & outside<0.05 → DML, else EB)", b)
        lines.append(f"- rule_H3 − {b}: mean regret difference {m:+.3f} (bootstrap 95 % {lo:+.3f} … {hi:+.3f}; negative = rule better)")
    (out / "strategies.md").write_text("\n".join(lines))
    print("\n" + "\n".join(lines))

    features = ["overlap_coef", "frac_treated_outside_support", "frac_control_e_lt_001", "ess_control_per_treated",
                "ess_control_ipw_rel", "max_abs_smd_before", "auc_lr"]
    t = fit_tree(sc, sc.index, features)
    tt = tree_text(t, features)
    (out / "tree.txt").write_text("Decision tree (depth ≤ 3, min 3 scenarios per leaf) on all scenarios; label = class of the winner\n\n" + tt)
    print("\nTree on all scenarios:\n" + tt)
    lg = logo(sc, features)
    lg.to_csv(out / "logo.csv", index=False, float_format="%.4f")
    summ = lg.groupby("held_out_group")[["regret", "regret_always_EB", "regret_always_DML", "correct_within_5pct"]].mean()
    print("\nLeave-one-group-out (mean over held-out scenarios):\n" + summ.round(3).to_string())
    print(f"\nLOGO overall: regret rule {lg['regret'].mean():.3f} | always EB {lg['regret_always_EB'].mean():.3f} | "
          f"always DML {lg['regret_always_DML'].mean():.3f}; class correct within 5 %: {lg['correct_within_5pct'].mean():.2f}")

    pr = per_rep_acic()
    (out / "per_rep_acic.md").write_text(pr)
    print("\n" + pr)


if __name__ == "__main__":
    main()
