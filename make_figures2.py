"""make_figures2.py — figures of article 2 (PNG + PDF), from results/analysis and results/acic2016_support.

    python make_figures2.py [--out results/figures] [--lang en|uk]

F1  scenarios in the plane of two diagnostics, marker = class of the winner
F2  heat map of relative RMSE (accuracy / best in the scenario), 17 scenarios × 9 estimators
F3  stage C: RMSE against the trimmed share τ, by estimator, for the two trimming directions
F4  stage C: what the diagnostics see — estimated share outside support (logistic and GBM) against τ
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
M = ["M1", "M2", "M3", "M4", "M6", "M8", "X1", "X3", "X4"]
C = {"ml": "#257de0", "eb": "#f47230", "cf": "#00b894", "ipw": "#6a4ce2", "match": "#8a8a8a", "text": "#191919", "grid": "#d9d9d9"}
COLOR = {"M1": C["match"], "M2": C["match"], "M3": C["match"], "M4": C["match"], "M6": C["ipw"], "M8": C["eb"],
         "X1": C["ml"], "X3": C["ml"], "X4": C["cf"]}
STYLE = {"M1": "-", "M2": "--", "M3": ":", "M4": "-.", "M6": "-", "M8": "-", "X1": "-", "X3": "--", "X4": "-"}
TXT = {
    "en": dict(f1_x="overlap coefficient of logit-propensity densities", f1_y="ESS of controls after IPW / N$_1$",
               f1_x2="share of controls with e(X) < 0.01", f1_y2="share of treated outside the control support",
               winner="winner: ", ml="DML / X-learner / causal forest", eb="entropy balancing", match="matching",
               f2_title="RMSE relative to the best estimator in the scenario", f2_y="scenario",
               f3_y="RMSE of the ATT estimate (mean over 5 settings)", f3_x="trimmed share of the treated, τ",
               d1="D1: trimming along the logistic propensity", d2="D2: trimming along the true baseline outcome",
               f4_y="estimated share of treated\noutside the control support", lr="logistic propensity", gbm="GBM propensity",
               thr="rule threshold 0.05", psid="LaLonde-PSID (0.124)"),
    "uk": dict(f1_x="коефіцієнт перекриття щільностей логіта схильності", f1_y="ESS контролю після IPW / N$_1$",
               f1_x2="частка контролів з e(X) < 0,01", f1_y2="частка оброблених поза support контролю",
               winner="переможець: ", ml="DML / X-learner / каузальний ліс", eb="ентропійне балансування", match="зіставлення",
               f2_title="RMSE відносно найкращого методу в сценарії", f2_y="сценарій",
               f3_y="RMSE оцінки ATT (середнє за 5 налаштуваннями)", f3_x="вирізана частка оброблених, τ",
               d1="D1: вирізання вздовж логістичної схильності", d2="D2: вирізання вздовж істинної поверхні відгуку",
               f4_y="оцінена частка оброблених\nпоза support контролю", lr="логістична схильність", gbm="GBM-схильність",
               thr="поріг правила 0,05", psid="LaLonde-PSID (0,124)"),
}


def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": C["grid"], "axes.linewidth": 0.8,
                         "axes.grid": True, "grid.color": C["grid"], "grid.linewidth": 0.5, "axes.spines.top": False,
                         "axes.spines.right": False, "legend.frameon": False, "text.color": C["text"],
                         "axes.labelcolor": C["text"], "xtick.color": C["text"], "ytick.color": C["text"]})


def label(s):
    return {"lalonde_psid": "PSID", "lalonde_cps": "CPS", "ihdp": "IHDP"}.get(s, "s" + s[-2:])


def f1(sc, T, out):
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.4))
    cls = sc["winner"].map(lambda w: "ml" if w[0] == "X" else ("eb" if w == "M8" else "match"))
    col = {"ml": C["ml"], "eb": C["eb"], "match": C["match"]}; mk = {"ml": "o", "eb": "s", "match": "^"}
    for ax, (x, y, xl, yl) in zip(axes, [("overlap_coef", "ess_control_per_treated", T["f1_x"], T["f1_y"]),
                                         ("frac_control_e_lt_001", "frac_treated_outside_support", T["f1_x2"], T["f1_y2"])]):
        for k in ["ml", "eb", "match"]:
            m = cls == k
            if not m.any():
                continue
            ax.scatter(sc.loc[m, x], sc.loc[m, y], s=36, c=col[k], marker=mk[k], edgecolor="white", linewidth=0.8,
                       label=T["winner"] + T[k], zorder=3)
        for s, r in sc.iterrows():
            if s in ("lalonde_psid", "lalonde_cps", "ihdp") or r[y] == sc[y].max():
                ax.annotate(label(s), (r[x], r[y]), xytext=(4, 3), textcoords="offset points", fontsize=8)
        ax.set_xlabel(xl); ax.set_ylabel(yl)
    axes[1].axhline(0.05, color=C["grid"], lw=1, ls="--"); axes[1].text(0.02, 0.055, T["thr"], fontsize=7, color="#666")
    axes[0].legend(loc="lower right", fontsize=7.5)
    for i, ax in enumerate(axes):
        ax.text(-0.12, 1.04, "ab"[i], transform=ax.transAxes, fontweight="bold")
    fig.tight_layout(); save(fig, out / "F1_scenarios")


def f2(sc, T, out):
    acc = sc[M]
    rel = acc.div(acc.min(axis=1), axis=0)
    fig, ax = plt.subplots(figsize=(6.2, 5.2))
    data = np.log10(rel.values.astype(float))
    im = ax.imshow(data, cmap="Blues", aspect="auto", vmin=0, vmax=np.log10(30))
    ax.set_xticks(range(len(M))); ax.set_xticklabels(M)
    ax.set_yticks(range(len(rel))); ax.set_yticklabels([label(s) for s in rel.index])
    ax.grid(False)
    for i in range(rel.shape[0]):
        for j in range(rel.shape[1]):
            v = rel.values[i, j]
            if np.isnan(v):
                ax.text(j, i, "–", ha="center", va="center", fontsize=7, color="#666"); continue
            ax.text(j, i, f"{v:.1f}" if v < 10 else f"{v:.0f}", ha="center", va="center", fontsize=7,
                    color="white" if v > 6 else C["text"], fontweight="bold" if v <= 1.05 else "normal")
    cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02, ticks=[0, np.log10(2), np.log10(5), 1, np.log10(30)])
    cb.ax.set_yticklabels(["1", "2", "5", "10", "30"]); cb.outline.set_visible(False)
    ax.set_title(T["f2_title"], fontsize=9, loc="left"); ax.set_ylabel(T["f2_y"])
    fig.tight_layout(); save(fig, out / "F2_relative_rmse")


def stage_c_mean():
    rm = pd.read_csv(ROOT / "results/analysis/stage_c_rmse.csv")
    base = rm[rm.direction == "none"].drop(columns=["direction", "tau", "setting"]).mean()
    rows = []
    for d in ("logit", "mu0"):
        rows.append(pd.Series(base, name=(d, 0.0)))
        for t, g in rm[rm.direction == d].groupby("tau"):
            rows.append(pd.Series(g.drop(columns=["direction", "tau", "setting"]).mean(), name=(d, t)))
    return pd.DataFrame(rows)


def f3(T, out):
    mean = stage_c_mean()
    ms = [m for m in M if m in mean.columns]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6), sharey=True)
    for ax, d, title in zip(axes, ("logit", "mu0"), (T["d1"], T["d2"])):
        sub = mean.loc[d]
        for m in ms:
            ax.plot(sub.index, sub[m], STYLE[m], color=COLOR[m], lw=1.6 if COLOR[m] != C["match"] else 1.0,
                    marker="o", ms=3.5, mfc="white", mew=1.2)
        ax.set_title(title, fontsize=9, loc="left"); ax.set_xlabel(T["f3_x"]); ax.set_xticks([0, 0.1, 0.2, 0.3])
        ax.set_ylim(0, 2.0)
        # direct labels at the right end, de-overlapped
        ends = sorted([(sub[m].iloc[-1], m) for m in ms])
        ys = []
        for v, m in ends:
            y = v
            if ys and y - ys[-1] < 0.09:
                y = ys[-1] + 0.09
            ys.append(y)
            ax.annotate(m, (0.3, v), xytext=(0.312, y), textcoords="data", fontsize=7.5, color=COLOR[m] if COLOR[m] != C["match"] else "#555",
                        va="center", arrowprops=dict(arrowstyle="-", color=C["grid"], lw=0.5) if abs(y - v) > 0.01 else None)
        ax.set_xlim(-0.01, 0.36)
    axes[0].set_ylabel(T["f3_y"])
    for i, ax in enumerate(axes):
        ax.text(-0.1, 1.06, "ab"[i], transform=ax.transAxes, fontweight="bold")
    fig.tight_layout(); save(fig, out / "F3_stage_c_rmse")


def f4(T, out):
    d = pd.read_csv(ROOT / "results/acic2016_support/diagnostics_runs.csv")
    base = pd.read_csv(ROOT / "results/acic2016/diagnostics_runs.csv")
    base = base[base.setting.isin(d.setting.unique()) & base.rep.isin(d.rep.unique())]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.4), sharey=True)
    for ax, dirn, title in zip(axes, ("logit", "mu0"), (T["d1"], T["d2"])):
        g = d[d.direction == dirn].groupby("tau")
        for col, name, color, ls in [("frac_treated_outside_support", T["lr"], C["ml"], "-"),
                                     ("frac_treated_outside_support_gbm", T["gbm"], C["eb"], "--")]:
            q = g[col].quantile([0.1, 0.5, 0.9]).unstack()
            if col.endswith("support"):
                b0 = base["frac_treated_outside_support"].median()
                x = [0.0] + list(q.index); med = [b0] + list(q[0.5]); lo = [b0] + list(q[0.1]); hi = [b0] + list(q[0.9])
            else:
                x = list(q.index); med = list(q[0.5]); lo = list(q[0.1]); hi = list(q[0.9])
            ax.fill_between(x, lo, hi, color=color, alpha=0.12, lw=0)
            ax.plot(x, med, ls, color=color, lw=1.6, marker="o", ms=3.5, mfc="white", mew=1.2, label=name)
        ax.axhline(0.05, color=C["grid"], lw=1, ls="--"); ax.text(0.005, 0.055, T["thr"], fontsize=7, color="#666")
        ax.axhline(0.124, color="#999", lw=0.8, ls=":"); ax.text(0.005, 0.129, T["psid"], fontsize=7, color="#666")
        ax.set_title(title, fontsize=9, loc="left"); ax.set_xlabel(T["f3_x"]); ax.set_xticks([0, 0.1, 0.2, 0.3])
    axes[0].set_ylabel(T["f4_y"]); axes[0].legend(loc="upper left", fontsize=7.5)
    for i, ax in enumerate(axes):
        ax.text(-0.1, 1.06, "ab"[i], transform=ax.transAxes, fontweight="bold")
    fig.tight_layout(); save(fig, out / "F4_stage_c_diagnostics")


def save(fig, stem):
    fig.savefig(str(stem) + ".png", dpi=300); fig.savefig(str(stem) + ".pdf"); plt.close(fig)
    print("written", stem)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/figures")
    ap.add_argument("--lang", default="en", choices=["en", "uk"])
    a = ap.parse_args()
    out = ROOT / a.out / ("" if a.lang == "en" else "uk"); out.mkdir(parents=True, exist_ok=True)
    T = TXT[a.lang]; style()
    sc = pd.read_csv(ROOT / "results/analysis/scenarios.csv", index_col=0)
    f1(sc, T, out); f2(sc, T, out); f3(T, out); f4(T, out)


if __name__ == "__main__":
    main()
