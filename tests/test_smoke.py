"""Smoke tests: run with `python -m pytest -q tests` after `git submodule update --init`
and `python external/psm-benchmark/data/download.py` (LaLonde / IHDP), optionally after the ACIC export."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from attsel import load_dataset, diagnose, DIAGNOSTICS, ACIC_DIR  # noqa: E402

LALONDE = Path(__file__).resolve().parents[1] / "external" / "psm-benchmark" / "data" / "lalonde" / "lalonde_nsw_exp.csv"


@pytest.mark.skipif(not LALONDE.exists(), reason="psm-benchmark data not downloaded")
def test_diagnostics_are_outcome_free_and_sane():
    df, spec = load_dataset("lalonde_nsw_exp")
    d = diagnose(df, spec)
    assert set(d) == {k for k, _ in DIAGNOSTICS}
    assert d["overlap_coef"] > 0.5 and d["mean_abs_smd_before"] < 0.15 and d["ess_control_ipw_rel"] > 0.5
    df2 = df.copy(); df2[spec.outcome] = np.random.default_rng(0).permutation(df2[spec.outcome].values)
    assert diagnose(df2, spec) == d


@pytest.mark.skipif(not (ACIC_DIR / "sims" / "s01_r001.csv.gz").exists(), reason="ACIC 2016 not exported")
def test_acic2016_loader():
    df, spec = load_dataset("acic2016", setting=1, rep=1)
    assert len(df) == 4802 and df["treat"].sum() == 858
    assert abs(spec.true_att - 2.7219) < 1e-3
    assert "y" not in spec.covariates and "mu1" not in spec.covariates


@pytest.mark.skipif(not (ACIC_DIR / "sims" / "s01_r001.csv.gz").exists(), reason="ACIC 2016 not exported")
def test_run_acic_one_fast_estimator():
    from run_acic import run_one
    from psmbench import get_configs
    cfg = {c["id"]: c for c in get_configs("all")}["M1"]
    row = run_one(1, 1, cfg, B=10)
    assert row["error"] == "" and abs(row["bias"]) < 1.0 and row["n_treated"] == 858


@pytest.mark.skipif(not (ACIC_DIR / "sims" / "s01_r001.csv.gz").exists(), reason="ACIC 2016 not exported")
def test_trim_support_keeps_treated_and_att():
    from attsel.support import trim_support
    df, spec = load_dataset("acic2016", setting=1, rep=1)
    for direction in ("logit", "mu0"):
        d2, s2 = trim_support(df, spec, 0.2, direction)
        assert (d2["treat"] == 1).sum() == (df["treat"] == 1).sum() and abs(s2.true_att - spec.true_att) < 1e-9
        assert (d2["treat"] == 0).sum() < (df["treat"] == 0).sum()
