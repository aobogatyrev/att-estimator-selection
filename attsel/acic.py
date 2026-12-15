"""ACIC 2016 (Dorie et al. 2019) in the psmbench form: DataFrame + DatasetSpec.

Files are produced by data/acic2016/export_acic2016.R: shared covariates (covariates.csv.gz, the numeric design
with one-hot coded categoricals) and one simulation file per (setting, replication) with z, y, y0, y1, mu0, mu1, e.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from psmbench.data import DatasetSpec

ACIC_DIR = Path(__file__).resolve().parents[1] / "data" / "acic2016"
_CACHE = {}


def load_acic2016(setting: int, rep: int, acic_dir: Path = ACIC_DIR):
    """Return (df, spec) for ACIC 2016 setting 1..77, replication 1..100.

    Columns with more than ten distinct values are treated as continuous (second moments in entropy balancing,
    SMD denominator). True ATT of the replication = mean(mu1 - mu0 | z = 1).
    """
    key = str(acic_dir)
    if key not in _CACHE:
        X = pd.read_csv(acic_dir / "covariates.csv.gz")
        _CACHE[key] = (X, [c for c in X.columns if X[c].nunique() > 10])
    X, cont = _CACHE[key]
    sim_path = acic_dir / "sims" / f"s{setting:02d}_r{rep:03d}.csv.gz"
    if not sim_path.exists():
        raise FileNotFoundError(f"{sim_path} is missing: run Rscript data/acic2016/export_acic2016.R "
                                f"--settings {setting} --reps {rep}")
    sim = pd.read_csv(sim_path)
    df = pd.concat([sim.rename(columns={"z": "treat"}), X], axis=1)
    true_att = float((df["mu1"] - df["mu0"])[df["treat"] == 1].mean())
    spec = DatasetSpec(name=f"acic2016_s{setting:02d}", treatment="treat", outcome="y",
                       covariates=list(X.columns), continuous=cont, true_att=true_att, rep=rep)
    return df, spec
