"""run_acic.py — main run of the estimators on the selected ACIC 2016 scenarios (protocol v1.1, sections 4–5, 9).

    python run_acic.py                                   # all selected settings × reps 1-30 × protocol estimators
    python run_acic.py --settings 49,68 --reps 1-5       # a subset
    python run_acic.py --configs M1,M8 --jobs 4          # chosen estimators, 4 processes
    python run_acic.py --dry-run                         # count the jobs that are still missing

Every (setting, rep, config) is one row of results/acic2016/runs.csv; the diagnostics of every (setting, rep)
go to results/acic2016/diagnostics_runs.csv (treatment assignment varies across ACIC replications, protocol §5.2).
The run is resumable: rows already present in runs.csv are skipped, results are written after every chunk,
so an interrupted run continues with `python run_acic.py` again. Seeds: SEED_BASE + rep (as in psm-benchmark).
Bootstrap B = 100 (protocol §9) for the configurations with bootstrap SE (M2, M4, M6, M8, X3).
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from attsel import load_dataset, diagnose  # noqa: E402
from attsel.support import trim_support, support_gbm, DIRECTIONS  # noqa: E402
from psmbench import estimate, get_configs  # noqa: E402

PROTOCOL_CONFIGS = ["M1", "M2", "M3", "M4", "M6", "M8", "X1", "X3"]   # X4 (causal forest) optional
# Approximate single-core seconds per run (setting 1, rep 1, B = 100); used to order the jobs so that the slow
# ones are spread over all workers instead of one X3 job holding a chunk while the other workers idle.
COST = {"X3": 540, "M4": 51, "M8": 51, "X4": 60, "M2": 6, "M6": 3.5, "X1": 3, "M1": 0.1, "M3": 0.1}
KEY = ["setting", "rep", "config_id", "direction", "tau"]   # direction = "none", tau = 0 for the main run
SEED_BASE = 20260001
DATASET = "acic2016"


def parse_ints(s: str):
    out = []
    for part in s.split(","):
        a, _, b = part.partition("-")
        out.extend(range(int(a), int(b or a) + 1))
    return out


def run_one(setting: int, rep: int, cfg: dict, B: int, direction: str = "none", tau: float = 0.0) -> dict:
    df, spec = load_dataset(DATASET, setting=setting, rep=rep)
    if direction != "none":
        df, spec = trim_support(df, spec, tau, direction)
    seed = SEED_BASE + rep
    key = {"setting": setting, "rep": rep, "config_id": cfg["id"], "direction": direction, "tau": tau}
    try:
        r = estimate(df, spec, cfg, seed=seed, bootstrap_B=B)
    except Exception as e:  # a failed estimator is a result too (e.g. no match inside the caliper)
        return {**key, "seed": seed, "family": cfg["family"],
                "estimator": cfg["estimator"], "true_att": spec.true_att, "att": np.nan, "error": repr(e)[:200]}
    true = spec.true_att
    pehe = np.nan
    if r.cate is not None:
        pehe = float(np.sqrt(np.mean((r.cate - (df["mu1"] - df["mu0"]).values) ** 2)))
    return {
        **key, "seed": seed,
        "family": cfg["family"], "estimator": cfg["estimator"], "ps_model": cfg.get("ps_model") or "",
        "params": json.dumps(cfg.get("params", {}), sort_keys=True),
        "n_treated": r.n_treated, "n_control": r.n_control, "n_treated_used": r.n_treated_used,
        "frac_treated_used": r.n_treated_used / r.n_treated, "ess_control": r.ess_control,
        "naive": r.naive, "att": r.att, "se": r.se, "se_method": r.se_method,
        "ci_low": r.ci_low, "ci_high": r.ci_high, "true_att": true, "bias": r.att - true,
        "covered": int(r.ci_low <= true <= r.ci_high) if np.isfinite(r.se) else np.nan,
        "ci_length": r.ci_high - r.ci_low, "pehe": pehe,
        **{f"ps_{k}": v for k, v in r.ps_metrics.items()},
        **r.balance, **{k: v for k, v in r.info.items()},
        "runtime_s": r.runtime_s, "error": "",
    }


def diag_one(setting: int, rep: int, direction: str = "none", tau: float = 0.0) -> dict:
    df, spec = load_dataset(DATASET, setting=setting, rep=rep)
    if direction != "none":
        df, spec = trim_support(df, spec, tau, direction)
    row = {"setting": setting, "rep": rep, "direction": direction, "tau": tau, "true_att": spec.true_att,
           "n_control_kept": int((df[spec.treatment] == 0).sum()), **diagnose(df, spec)}
    if direction != "none":
        row.update(support_gbm(df, spec, seed=SEED_BASE + rep))   # exploratory (protocol v1.2, H5d)
    return row


def upsert(path: Path, new: pd.DataFrame, key):
    if path.exists():
        old = pd.read_csv(path)
        new = pd.concat([old, new], ignore_index=True).drop_duplicates(subset=key, keep="last")
    new.sort_values(key).to_csv(path, index=False)
    return new


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--settings", default=None, help="default: results/acic2016/selected_scenarios.csv")
    ap.add_argument("--reps", default="1-30")
    ap.add_argument("--configs", default=",".join(PROTOCOL_CONFIGS))
    ap.add_argument("--bootstrap", type=int, default=100)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--chunk", type=int, default=0, help="jobs per write to runs.csv (default 2 × jobs)")
    ap.add_argument("--out", default="results/acic2016")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--support", default="none", choices=("none",) + DIRECTIONS,
                    help="stage C: trim the control support along this direction (attsel.support)")
    ap.add_argument("--tau", default="0", help="stage C: trimmed treated share(s), e.g. 0.1,0.2,0.3")
    a = ap.parse_args()

    out = ROOT / a.out; out.mkdir(parents=True, exist_ok=True)
    taus = [float(t) for t in a.tau.split(",")] if a.support != "none" else [0.0]
    variants = [(a.support, t) for t in taus]
    runs_path, diag_path = out / "runs.csv", out / "diagnostics_runs.csv"
    settings = parse_ints(a.settings) if a.settings else \
        pd.read_csv(out / "selected_scenarios.csv")["setting"].astype(int).tolist()
    reps = parse_ints(a.reps)
    ids = a.configs.split(",")
    cfgs = {c["id"]: c for c in get_configs("all")}
    missing = [i for i in ids if i not in cfgs]
    if missing:
        sys.exit(f"unknown configs: {missing}")
    cfgs = [cfgs[i] for i in ids]

    done = set()
    if runs_path.exists():
        old = pd.read_csv(runs_path)
        if "direction" not in old.columns:                       # runs.csv written before stage C
            old["direction"], old["tau"] = "none", 0.0
            old.to_csv(runs_path, index=False)
        done = set(map(tuple, old[KEY].itertuples(index=False, name=None)))
    jobs = [(s, r, c, d, t) for s in settings for r in reps for c in cfgs for d, t in variants
            if (s, r, c["id"], d, t) not in done]
    jobs.sort(key=lambda j: (-COST.get(j[2]["id"], 10), j[0], j[1]))   # slowest estimators first, all workers busy
    chunk = a.chunk or 2 * a.jobs
    cost = lambda js: sum(COST.get(j[2]["id"], 10) for j in js)
    diag_done = set()
    if diag_path.exists():
        old = pd.read_csv(diag_path)
        if "direction" not in old.columns:
            old["direction"], old["tau"] = "none", 0.0
            old.to_csv(diag_path, index=False)
        diag_done = set(map(tuple, old[["setting", "rep", "direction", "tau"]].itertuples(index=False, name=None)))
    diag_jobs = [(s, r, d, t) for s in settings for r in reps for d, t in variants if (s, r, d, t) not in diag_done]
    print(f"settings {settings}; reps {reps[0]}-{reps[-1]}; configs {ids}; B={a.bootstrap}; jobs={a.jobs}; "
          f"support={a.support} tau={taus if a.support != 'none' else '-'}\n"
          f"{len(jobs)} estimator runs to do ({len(done)} already in {runs_path.name}), "
          f"{len(diag_jobs)} diagnostics rows to do")
    if a.dry_run or not (jobs or diag_jobs):
        return

    if diag_jobs:
        rows = Parallel(n_jobs=a.jobs)(delayed(diag_one)(*j) for j in diag_jobs)
        upsert(diag_path, pd.DataFrame(rows), ["setting", "rep", "direction", "tau"])
        print(f"diagnostics written: {len(rows)} rows")

    t0 = time.time()
    total_cost = cost(jobs)
    for i in range(0, len(jobs), chunk):
        part = jobs[i:i + chunk]
        rows = Parallel(n_jobs=a.jobs)(delayed(run_one)(s, r, c, a.bootstrap, d, t) for s, r, c, d, t in part)
        upsert(runs_path, pd.DataFrame(rows), KEY)
        el = time.time() - t0; n = i + len(part); done_cost = cost(jobs[:n])
        print(f"{n}/{len(jobs)} runs  {el / 60:.1f} min elapsed, ~{el / done_cost * (total_cost - done_cost) / 60:.0f} min left  "
              f"(last: setting {part[-1][0]} rep {part[-1][1]} {part[-1][2]['id']})", flush=True)

    runs = pd.read_csv(runs_path)
    runs = runs[runs["setting"].isin(settings) & runs["direction"].eq(a.support) & runs["tau"].isin(taus)]
    summ = (runs.groupby(["setting", "tau", "config_id"])
            .agg(n=("att", "size"), rmse=("bias", lambda b: float(np.sqrt(np.nanmean(b ** 2)))),
                 bias=("bias", "mean"), coverage=("covered", "mean"), runtime_s=("runtime_s", "median")))
    with pd.option_context("display.width", 200, "display.max_rows", 200, "display.float_format", "{:.3f}".format):
        print("\nRMSE / mean bias / coverage per (setting, estimator):")
        print(summ)


if __name__ == "__main__":
    main()
