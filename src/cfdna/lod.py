"""Limit of detection: simulate dilution series, calibrate the call threshold at a fixed specificity, report
sensitivity versus tumor fraction and the LOD95 (smallest tumor fraction with >= 95% sensitivity)."""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import simulate as S
from . import tumorfraction as T


def _stat(X, N, ref, sizes=None):
    return T.estimate_tf(X, N, ref, sizes).lrt


def calibrate_threshold(panel, ref, depth: float, n_null: int, rng, specificity: float = 0.99,
                        n_frag: int = 20000, use_sizes: bool = False) -> float:
    """Empirical (1-specificity) upper quantile of the LRT among healthy (tf=0) simulated samples."""
    X, N = S.simulate_methylation(panel, 0.0, depth, n_null, rng)
    sz = S.simulate_fragments(0.0, n_frag, n_null, rng) if use_sizes else [None] * n_null
    stats = np.array([_stat(X[i], N[i], ref, sz[i]) for i in range(n_null)])
    return float(np.quantile(stats, specificity))


def sensitivity_curve(panel, ref, tfs, depth: float, n_rep: int, threshold: float, rng,
                      n_frag: int = 20000, use_sizes: bool = False, baseline_cut: float | None = None):
    rows = []
    for tf in tfs:
        X, N = S.simulate_methylation(panel, tf, depth, n_rep, rng)
        sz = S.simulate_fragments(tf, n_frag, n_rep, rng) if use_sizes else [None] * n_rep
        est = [T.estimate_tf(X[i], N[i], ref, sz[i]) for i in range(n_rep)]
        call = np.array([e.lrt > threshold for e in est])
        rows.append({"tf": tf, "depth": depth, "sensitivity": call.mean(),
                     "mean_tf_hat": np.mean([e.tf for e in est]),
                     "bias": np.mean([e.tf for e in est]) - tf,
                     "ci_coverage": np.mean([(e.ci_low <= tf <= e.ci_high) for e in est])})
    return pd.DataFrame(rows)


def lod95(curve: pd.DataFrame, target: float = 0.95) -> float:
    """Linear interpolation of the first crossing of ``target`` sensitivity; NaN if never reached."""
    c = curve.sort_values("tf")
    tf, se = c["tf"].to_numpy(), c["sensitivity"].to_numpy()
    for i in range(len(tf)):
        if se[i] >= target:
            if i == 0:
                return float(tf[0])
            return float(tf[i - 1] + (target - se[i - 1]) * (tf[i] - tf[i - 1]) / (se[i] - se[i - 1] + 1e-12))
    return float("nan")
