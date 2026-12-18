"""Stage C (protocol v1.2): ACIC 2016 scenarios with a controlled violation of common support.

trim_support(df, spec, tau, direction) keeps every treated unit and removes the controls that lie beyond the
(1 - tau) quantile of the treated along one direction of the covariate space:

  direction = "logit": the logit of the logistic propensity fitted on the full replication (main effects) — the
      direction the pre-estimation diagnostics themselves look along; the removed region is visible to them by
      construction;
  direction = "mu0": the true baseline response surface mu0(X) of the generator — the direction along which an
      outcome model has to extrapolate; unknown to the analyst and, when mu0 is non-linear in X, invisible to a
      logistic propensity model.

Afterwards a share tau of the treated has no control at least as extreme as itself along that direction.
The true ATT of the replication is unchanged (the treated sample is untouched); the control sample shrinks by
2–8 % (logit) or 10–27 % (mu0) at tau = 0.2–0.3 in the selected settings.
"""
from __future__ import annotations

import dataclasses

import numpy as np
import pandas as pd

from psmbench.propensity import fit_propensity

DIRECTIONS = ("logit", "mu0")


def trim_support(df: pd.DataFrame, spec, tau: float, direction: str = "logit"):
    """Return (df, spec) with the controls beyond the (1 - tau) treated quantile of `direction` removed."""
    if tau <= 0:
        return df, spec
    if direction not in DIRECTIONS:
        raise ValueError(f"direction must be one of {DIRECTIONS}")
    T = df[spec.treatment].values.astype(int)
    v = fit_propensity(df, spec, "lr").logit if direction == "logit" else df["mu0"].values
    cut = np.quantile(v[T == 1], 1 - tau)
    keep = (T == 1) | (v <= cut)
    out = df.loc[keep].reset_index(drop=True)
    true_att = float((out["mu1"] - out["mu0"])[out[spec.treatment] == 1].mean())
    spec = dataclasses.replace(spec, name=f"{spec.name}_{direction}{tau:.2f}", true_att=true_att)
    return out, spec


def support_gbm(df: pd.DataFrame, spec, seed: int = 0) -> dict:
    """Exploratory diagnostic (not in the closed list): share of treated outside the control support and
    overlap measured on the out-of-fold logit of a gradient-boosting propensity model instead of the logistic one."""
    from .diagnostics import _hist_overlap
    T = df[spec.treatment].values.astype(int)
    lg = fit_propensity(df, spec, "gbm", seed=seed).logit
    lo, hi = lg[T == 0].min(), lg[T == 0].max()
    ovl, _ = _hist_overlap(lg[T == 1], lg[T == 0])
    return {"frac_treated_outside_support_gbm": float(np.mean((lg[T == 1] < lo) | (lg[T == 1] > hi))),
            "overlap_coef_gbm": ovl}
