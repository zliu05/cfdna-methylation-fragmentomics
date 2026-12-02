"""Differential methylation (DML) between two groups with a beta-binomial model and shrunken dispersion.

A compact re-implementation of the idea behind DSS's ``DMLtest(smoothing=FALSE)`` (Feng, Conneely & Wu 2014;
Wu et al. 2015): counts are beta-binomial, the group means are estimated from pooled counts, and the dispersion
is estimated per CpG and shrunk toward the genome-wide behaviour. This version uses method-of-moments
dispersion and a fixed-weight shrinkage on the log scale (not DSS's fitted log-normal prior), so the two are
expected to agree closely but not exactly; ``tests/test_dss_agreement.py`` measures the agreement.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats


def dml_test(X: np.ndarray, N: np.ndarray, group2: np.ndarray, prior_df: float = 5.0) -> pd.DataFrame:
    """Per-locus test of mean(group1) vs mean(group2).

    X, N: (n_loci, n_samples) methylated and total read counts; ``group2``: boolean mask of group-2 samples.
    Returns a DataFrame with mu1, mu2, diff, phi (shrunken dispersion), stat (Wald z), pval, fdr.
    """
    X, N = np.asarray(X, float), np.asarray(N, float)
    g2 = np.asarray(group2, bool)
    g1 = ~g2
    if g1.sum() < 2 or g2.sum() < 2:
        raise ValueError("need at least two replicates per group")

    def mean_of(mask):
        n = N[:, mask].sum(1)
        return np.divide(X[:, mask].sum(1), n, out=np.full(len(n), np.nan), where=n > 0)

    mu1, mu2 = mean_of(g1), mean_of(g2)
    mu_i = np.where(g2[None, :], mu2[:, None], mu1[:, None])
    mu_c = np.clip(mu_i, 1e-3, 1 - 1e-3)

    # Pearson residual of each sample under a binomial; E[resid^2] = 1 + (N-1) phi under beta-binomial
    valid = N > 0
    pearson = np.where(valid, (X - N * mu_c) ** 2 / np.maximum(N * mu_c * (1 - mu_c), 1e-12), np.nan)
    n_valid = valid.sum(1)
    df = np.maximum(n_valid - 2, 1)  # two group means were estimated
    num = np.nansum(pearson - 1, 1)
    den = np.nansum(np.where(valid, N - 1, 0), 1)
    phi_raw = np.clip(num / np.maximum(den, 1) * (n_valid / df), 1e-4, 0.99)
    # shrink log(phi) toward the across-locus median, weight = df / (df + prior_df)
    prior = np.log(np.nanmean(phi_raw[n_valid >= 3]))  # log of the mean: raw estimates are unbiased for phi, their logs are not
    w = df / (df + prior_df)
    phi = np.exp(w * np.log(phi_raw) + (1 - w) * prior)

    def var_mean(mask, mu):
        mu = np.clip(mu, 1e-3, 1 - 1e-3)
        Ng = np.where(valid, N, 0)[:, mask]
        v = (Ng * mu[:, None] * (1 - mu[:, None]) * (1 + np.maximum(Ng - 1, 0) * phi[:, None])).sum(1)
        return v / np.maximum(Ng.sum(1), 1) ** 2

    se = np.sqrt(var_mean(g1, mu1) + var_mean(g2, mu2))
    diff = mu1 - mu2
    stat = diff / se
    pval = 2 * stats.t.sf(np.abs(stat), df + prior_df)  # moderated t: dispersion is uncertain, as in limma-style shrinkage
    ok = np.isfinite(pval)
    fdr = np.full(len(pval), np.nan)
    from scipy.stats import false_discovery_control

    fdr[ok] = false_discovery_control(pval[ok], method="bh")
    return pd.DataFrame({"mu1": mu1, "mu2": mu2, "diff": diff, "phi": phi, "stat": stat, "pval": pval, "fdr": fdr})
