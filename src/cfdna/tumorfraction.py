"""Tumor-fraction estimation from targeted methylation counts (and optionally fragment sizes).

Generative model per marker m (the same one ``simulate.py`` draws from):
    b      ~ Beta(mean beta_h_m, intra-class correlation rho_m)        healthy person's true methylation
    p      = obs[(1 - tf) * b + tf * beta_t_m]                          mixture with tumor, then assay error
    X_m | N_m ~ Binomial(N_m, p)
with obs[b] = fp + (1 - fn - fp) * b. The likelihood marginalises ``b`` numerically (``J`` Beta quantile
nodes). A moment-matched beta-binomial was tried first and rejected: near the error floor the true marginal is
very non-beta-binomial, and the resulting likelihood-ratio test had ~50% false positives even with the true
reference (see docs/validation_report.md). Optional second term: fragment-size histogram ~ Multinomial(F(tf)) with
F(tf) = (1-tf) F_h + tf F_t, tempered by ``size_weight`` (an effective-sample-size correction for the
between-person variation that a plain multinomial ignores).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import optimize, special, stats


def _obs(p, fp, fn):
    return p * (1 - fn) + (1 - p) * fp


def bb_loglik(X, N, p, rho):
    """Beta-binomial log-likelihood (summed). rho = intra-class correlation, >0."""
    conc = 1 / rho - 1
    a, b = p * conc, (1 - p) * conc
    ll = (special.gammaln(N + 1) - special.gammaln(X + 1) - special.gammaln(N - X + 1)
          + special.betaln(X + a, N - X + b) - special.betaln(a, b))
    return ll.sum()


@dataclass
class Reference:
    beta_h: np.ndarray
    beta_t: np.ndarray
    rho: np.ndarray
    fp: float = 0.002
    fn: float = 0.01
    f_h: np.ndarray | None = None  # fragment-size pmf, healthy
    f_t: np.ndarray | None = None  # fragment-size pmf, tumor
    n_nodes: int = 128

    def __post_init__(self):
        conc = 1 / self.rho - 1
        a = np.clip(self.beta_h * conc, 1e-6, None)[:, None]
        b = np.clip((1 - self.beta_h) * conc, 1e-6, None)[:, None]
        q = (np.arange(self.n_nodes) + 0.5) / self.n_nodes
        self.nodes = stats.beta.ppf(q[None, :], a, b)  # (M, J) quantiles of the healthy distribution


def loglik(tf: float, X, N, ref: Reference, sizes=None, size_weight: float = 0.02) -> float:
    X = np.asarray(X, float)[:, None]
    N = np.asarray(N, float)[:, None]
    p = np.clip(_obs((1 - tf) * ref.nodes + tf * ref.beta_t[:, None], ref.fp, ref.fn), 1e-9, 1 - 1e-9)
    lp = X * np.log(p) + (N - X) * np.log1p(-p)  # binomial coefficient is constant in tf and cancels
    ll = float((special.logsumexp(lp, axis=1) - np.log(ref.n_nodes)).sum())
    if sizes is not None and ref.f_h is not None:
        f = np.clip((1 - tf) * ref.f_h + tf * ref.f_t, 1e-12, None)
        ll += size_weight * float((sizes * np.log(f)).sum())
    return ll


@dataclass
class TFResult:
    tf: float
    ci_low: float
    ci_high: float
    lrt: float
    pval: float


def estimate_tf(X, N, ref: Reference, sizes=None, size_weight: float = 0.02, alpha: float = 0.05,
                upper: float = 0.5) -> TFResult:
    """MLE, profile-likelihood CI and boundary likelihood-ratio test of tf = 0."""
    f = lambda t: -loglik(t, X, N, ref, sizes, size_weight)  # noqa: E731
    grid = np.linspace(0, upper, 101)
    vals = np.array([f(t) for t in grid])
    k = int(vals.argmin())
    lo, hi = grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)]
    t_hat = optimize.minimize_scalar(f, bounds=(lo, hi), method="bounded", options={"xatol": 1e-6}).x
    if f(0.0) <= f(t_hat):
        t_hat = 0.0
    ll_hat, ll0 = -f(t_hat), -f(0.0)
    lrt = max(2 * (ll_hat - ll0), 0.0)
    pval = 0.5 * stats.chi2.sf(lrt, 1) if lrt > 0 else 1.0  # boundary: 0.5*chi2_1
    crit = stats.chi2.ppf(1 - alpha, 1) / 2
    g = lambda t: ll_hat + f(t) - crit  # noqa: E731  (=0 on CI boundary)
    ci_low = 0.0 if g(0.0) <= 0 else optimize.brentq(g, 0.0, t_hat)
    ci_high = upper if g(upper) <= 0 else optimize.brentq(g, t_hat, upper)
    return TFResult(float(t_hat), float(ci_low), float(ci_high), float(lrt), float(pval))


def nnls_baseline(X, N, ref: Reference) -> float:
    """Baseline estimator: regress observed methylation fraction on the expected tumor signal (least squares).

    obs_m = a_m + tf * d_m with a_m = obs(beta_h), d_m = obs(beta_t) - obs(beta_h); tf = sum(d*(y-a))/sum(d^2),
    weighted by depth. Ignores overdispersion; used to show what the joint model buys.
    """
    y = np.divide(X, N, out=np.zeros(len(N)), where=N > 0)
    a = _obs(ref.beta_h, ref.fp, ref.fn)
    d = _obs(ref.beta_t, ref.fp, ref.fn) - a
    w = N.astype(float)
    return float(np.clip((w * d * (y - a)).sum() / (w * d * d).sum(), 0.0, 1.0))


def reference_from_cohorts(X_h, N_h, X_t, N_t, f_h=None, f_t=None, fp=0.002, fn=0.01) -> Reference:
    """Build a Reference from healthy-cohort counts (n_samples, M) and tumor-tissue counts.

    Observed rates are converted back to true methylation by inverting the assay error model; between-person
    overdispersion rho is estimated by the method of moments per marker, shrunk to the panel median.
    """
    def true_from_obs(q):
        return np.clip((q - fp) / (1 - fn - fp), 1e-4, 1 - 1e-4)

    q_h = X_h.sum(0) / np.maximum(N_h.sum(0), 1)
    q_t = X_t.sum(0) / np.maximum(N_t.sum(0), 1)
    # between-sample variance of observed fractions in excess of binomial sampling variance
    frac = X_h / np.maximum(N_h, 1)
    var_tot = frac.var(0, ddof=1)
    var_bin = (q_h * (1 - q_h) / np.maximum(N_h.mean(0), 1))
    rho_obs = np.clip((var_tot - var_bin) / np.maximum(q_h * (1 - q_h), 1e-6), 1e-6, 0.5)
    b_h = true_from_obs(q_h)
    k = (1 - fn - fp) ** 2  # convert observed-scale ICC to true-methylation-scale ICC
    rho_raw = np.clip(rho_obs * q_h * (1 - q_h) / (k * b_h * (1 - b_h)), 1e-4, 0.5)
    rho = np.exp(0.5 * np.log(rho_raw) + 0.5 * np.log(np.median(rho_raw)))
    return Reference(true_from_obs(q_h), true_from_obs(q_t), rho, fp, fn, f_h, f_t)
