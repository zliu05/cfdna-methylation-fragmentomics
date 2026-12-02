"""Sample-level QC metrics, thresholds chosen from passing-sample distributions, and failure-mode scoring."""
from __future__ import annotations

from dataclasses import replace

import numpy as np
import pandas as pd

from . import simulate as S

METRICS = ["median_depth", "frac_markers_ge_100x", "fp_rate", "median_fragment", "frac_long"]
# direction: "low" = fail when below threshold, "high" = fail when above, "both" = outside a band
DIRECTION = {"median_depth": "low", "frac_markers_ge_100x": "low", "fp_rate": "high",
             "median_fragment": "both", "frac_long": "high"}


def interpolated_median(sizes) -> float:
    """Median of a binned size histogram, interpolated within the median bin."""
    cum = np.cumsum(sizes)
    half = cum[-1] / 2
    i = int(np.searchsorted(cum, half))
    prev = cum[i - 1] if i else 0
    width = S.SIZE_EDGES[1] - S.SIZE_EDGES[0]
    return float(S.SIZE_EDGES[i] + width * (half - prev) / max(sizes[i], 1))


def sample_metrics(X, N, sizes, ctrl_reads) -> dict:
    """Metrics for one sample. ``ctrl_reads = (methylated, total)`` counts at unmethylated spike-in control
    molecules; their methylated fraction estimates the conversion-failure (false-positive) rate."""
    N = np.asarray(N)
    med = interpolated_median(np.asarray(sizes, float))
    return {"median_depth": float(np.median(N)),
            "frac_markers_ge_100x": float((N >= 100).mean()),
            "fp_rate": float(ctrl_reads[0] / max(ctrl_reads[1], 1)),
            "median_fragment": float(med),
            "frac_long": float(sizes[S.SIZE_CENTERS > 300].sum() / sizes.sum())}


def simulate_cohort(panel, n: int, mode: str, rng, depth: float = 1000.0, n_frag: int = 20000,
                    tf: float = 0.0) -> pd.DataFrame:
    """Simulate ``n`` samples under a named condition: pass, low_depth, incomplete_conversion, degraded (short,
    fragmented), gdna_contamination (long fragments)."""
    rows = []
    for _ in range(n):
        p, d, g = panel, depth, 0.0
        if mode == "low_depth":
            d = depth * rng.uniform(0.1, 0.4)
        elif mode == "incomplete_conversion":
            p = replace(panel, fp=panel.fp + rng.uniform(0.01, 0.03))
        elif mode == "gdna_contamination":
            g = rng.uniform(0.1, 0.4)
        X, N = S.simulate_methylation(p, tf, d, 1, rng)
        sizes = S.simulate_fragments(tf, n_frag, 1, rng)[0]
        if mode == "degraded":
            shift = int(rng.integers(2, 4))
            sizes = np.roll(sizes, -shift)
        if g:
            long = rng.multinomial(int(n_frag * g), _long_pmf())
            sizes = (sizes * (1 - g)).astype(int) + long
        n_ctrl = int(rng.poisson(20000 * d / depth))  # spike-in control reads scale with sequencing depth
        ctrl = (int(rng.binomial(n_ctrl, p.fp)), n_ctrl)
        rows.append(sample_metrics(X[0], N[0], sizes, ctrl) | {"mode": mode})
    return pd.DataFrame(rows)


def _long_pmf():
    x = S.SIZE_CENTERS
    w = np.where(x > 250, 1.0, 0.1) * np.exp(-((x - 350) / 120) ** 2)
    return w / w.sum()


def fit_thresholds(passing: pd.DataFrame, specificity: float = 0.99) -> dict:
    """Thresholds from passing-sample quantiles: a pass-rate of ``specificity`` is kept for each rule jointly
    (Sidak-style split of the false-reject budget across metrics)."""
    k = len(METRICS)
    per = 1 - specificity ** (1 / k)
    th = {}
    for m in METRICS:
        v = passing[m].to_numpy()
        d = DIRECTION[m]
        if d == "low":
            th[m] = (float(np.quantile(v, per)), None)
        elif d == "high":
            th[m] = (None, float(np.quantile(v, 1 - per)))
        else:
            th[m] = (float(np.quantile(v, per / 2)), float(np.quantile(v, 1 - per / 2)))
    return th


def apply_thresholds(df: pd.DataFrame, th: dict) -> pd.DataFrame:
    fails = {}
    for m, (lo, hi) in th.items():
        bad = np.zeros(len(df), bool)
        if lo is not None:
            bad |= df[m].to_numpy() < lo
        if hi is not None:
            bad |= df[m].to_numpy() > hi
        fails[m] = bad
    out = pd.DataFrame(fails, index=df.index)
    out["fail"] = out.any(axis=1)
    return out
