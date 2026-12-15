"""attsel — can pre-estimation diagnostics of overlap and balance predict which ATT estimator is accurate?

The estimators, data loaders and balance tools come from psm-benchmark (Timrova, Lobyntsev & Bogatyrev, 2026),
pinned as the git submodule external/psm-benchmark; importing this package puts it on sys.path.
"""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
PSMBENCH_DIR = ROOT / "external" / "psm-benchmark"
if not (PSMBENCH_DIR / "psmbench").exists():
    raise ImportError("external/psm-benchmark is empty: run `git submodule update --init`")
if str(PSMBENCH_DIR) not in sys.path:
    sys.path.insert(0, str(PSMBENCH_DIR))

from .acic import load_acic2016, ACIC_DIR  # noqa: E402
from .diagnostics import DIAGNOSTICS, diagnose  # noqa: E402

__all__ = ["ROOT", "PSMBENCH_DIR", "ACIC_DIR", "load_acic2016", "DIAGNOSTICS", "diagnose", "load_dataset"]


def load_dataset(name, rep=None, setting=None):
    """psmbench datasets (lalonde_dw_psid, lalonde_dw_cps, lalonde_nsw_exp, ihdp) plus acic2016."""
    if name == "acic2016":
        if rep is None or setting is None:
            raise ValueError("for acic2016 pass setting=1..77 and rep=1..100")
        return load_acic2016(setting, rep)
    from psmbench import load_dataset as _load
    return _load(name, rep=rep)
