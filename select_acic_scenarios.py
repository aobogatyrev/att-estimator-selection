"""select_acic_scenarios.py — stage A of the ACIC 2016 experiment (protocol v1.0, section 5.2).

    python select_acic_scenarios.py [--rep 1] [--per-stratum 2] [--out results/acic2016]

1. Pre-estimation diagnostics (attsel.diagnostics) for all 77 settings of ACIC 2016, replication `--rep`
   (files from `Rscript data/acic2016/export_acic2016.R`), merged with the generator parameters.
2. Stratification (protocol v1.1): terciles of ess_control_per_treated (ESS of the controls after logistic
   IPW / N1 — the only diagnostic with real spread on ACIC 2016) × type of the treatment-assignment model
   (linear vs non-linear = polynomial / step). `--strata overlap` reproduces the v1.0 rule (terciles of
   overlap_coef, secondary axis ess_control_per_treated).
3. Selection: in every non-empty stratum the `--per-stratum` settings closest to the stratum median of the
   secondary diagnostic (overlap_coef; ties: smaller setting id), plus the `--force-extremes` settings with the
   smallest ess_control_per_treated (extreme control deficit) if not already chosen. The selected ids are fixed
   in Appendix A of the protocol BEFORE any estimator is run.

Output (--out):
    diagnostics_rep1.csv   77 rows: setting, generator parameters, all diagnostics, stratum
    selected_scenarios.csv the selected settings with their diagnostics
    appendix_A.md          table for Appendix A of the protocol + the Rscript command for stage B
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from attsel import load_dataset, ACIC_DIR  # noqa: E402
from attsel import diagnose  # noqa: E402

APPENDIX_COLS = ["setting", "model.trt", "overlap.trt", "root.trt", "model.rsp", "te.hetero", "stratum", "reason",
                 "n_treated", "overlap_coef", "ess_control_per_treated", "frac_control_e_lt_001",
                 "frac_treated_outside_support", "max_abs_smd_before", "auc_lr"]


def compute_diagnostics(rep: int) -> pd.DataFrame:
    pars = pd.read_csv(ACIC_DIR / "parameters.csv")
    rows = []
    for s in pars["setting"]:
        df, spec = load_dataset("acic2016", setting=int(s), rep=rep)
        d = diagnose(df, spec)
        d["setting"] = int(s)
        d["true_att"] = spec.true_att
        rows.append(d)
        print(f"setting {s:2d}: N1={d['n_treated']:4d}  overlap={d['overlap_coef']:.3f}  "
              f"ESS/N1={d['ess_control_per_treated']:.2f}  e<0.01={d['frac_control_e_lt_001']:.3f}  "
              f"outside={d['frac_treated_outside_support']:.3f}  AUC={d['auc_lr']:.3f}")
    diag = pd.DataFrame(rows)
    return pars.merge(diag, on="setting")


STRATA_AXES = {"ess": ("ess_control_per_treated", "overlap_coef"),      # v1.1: primary, secondary
               "overlap": ("overlap_coef", "ess_control_per_treated")}  # v1.0


def stratify(tab: pd.DataFrame, strata: str = "ess") -> pd.DataFrame:
    tab = tab.copy()
    primary, secondary = STRATA_AXES[strata]
    q = tab[primary].quantile([1 / 3, 2 / 3]).values
    tab["tercile"] = np.where(tab[primary] <= q[0], "low", np.where(tab[primary] <= q[1], "mid", "high"))
    tab["trt_type"] = np.where(tab["model.trt"] == "linear", "linear", "nonlinear")
    tab["stratum"] = tab["tercile"] + "/" + tab["trt_type"]
    tab.attrs.update(tercile_cuts=(float(q[0]), float(q[1])), primary=primary, secondary=secondary)
    return tab


def select(tab: pd.DataFrame, per_stratum: int, force_extremes: int = 0) -> pd.DataFrame:
    secondary = tab.attrs["secondary"]
    chosen = []
    for stratum, g in tab.groupby("stratum", sort=True):
        med = g[secondary].median()
        g = g.assign(_dist=(g[secondary] - med).abs()).sort_values(["_dist", "setting"])
        chosen.append(g.head(per_stratum).drop(columns="_dist").assign(reason=f"stratum {stratum}"))
    sel = pd.concat(chosen)
    if force_extremes:
        ext = tab.sort_values(["ess_control_per_treated", "setting"]).head(force_extremes)
        ext = ext[~ext["setting"].isin(sel["setting"])].assign(reason="extreme control deficit")
        sel = pd.concat([sel, ext])
    return sel.sort_values("setting").reset_index(drop=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rep", type=int, default=1)
    ap.add_argument("--per-stratum", type=int, default=2)
    ap.add_argument("--strata", choices=list(STRATA_AXES), default="ess")
    ap.add_argument("--force-extremes", type=int, default=2,
                    help="also include the N settings with the smallest ess_control_per_treated")
    ap.add_argument("--reps-main", type=int, default=30, help="replications per selected setting in stage B")
    ap.add_argument("--out", default="results/acic2016")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    tab = stratify(compute_diagnostics(a.rep), a.strata)
    tab.to_csv(out / f"diagnostics_rep{a.rep}.csv", index=False, float_format="%.4f")
    sel = select(tab, a.per_stratum, a.force_extremes)
    sel.to_csv(out / "selected_scenarios.csv", index=False, float_format="%.4f")

    lo, hi = tab.attrs["tercile_cuts"]
    ids = ",".join(str(s) for s in sel["setting"])
    cmd = f"Rscript data/acic2016/export_acic2016.R --settings {ids} --reps 1:{a.reps_main}"
    with open(out / "appendix_A.md", "w") as f:
        f.write(f"# Appendix A. Selected ACIC 2016 settings (protocol v1.1)\n\n")
        f.write(f"Diagnostics on replication {a.rep}; strata = terciles of {tab.attrs['primary']} "
                f"(low <= {lo:.3f} < mid <= {hi:.3f} < high) x treatment model (linear / nonlinear); "
                f"{a.per_stratum} settings per stratum closest to the stratum median of {tab.attrs['secondary']}; "
                f"plus the {a.force_extremes} settings with the smallest ess_control_per_treated.\n\n")
        f.write("Stratum sizes: " + ", ".join(f"{k}: {v}" for k, v in tab["stratum"].value_counts().sort_index().items()) + "\n\n")
        f.write(sel[APPENDIX_COLS].to_markdown(index=False, floatfmt=".3f"))
        f.write(f"\n\nStage B export:\n\n    {cmd}\n")
    pd.set_option("display.width", 250)
    print("\nstrata:\n" + tab.groupby("stratum")["setting"].count().to_string())
    print("\nselected:\n" + sel[APPENDIX_COLS].round(3).to_string(index=False))
    print(f"\nnext: {cmd}")


if __name__ == "__main__":
    main()
