"""Genotype-preserving ("5-base" style) methylation readout and a variant-aware estimator.

Read model at a reference CpG whose C is at position i (reference orientation):

* Top-strand molecules: methylated C reads as T, unmodified C stays C. A C>T variant allele also reads T.
* Bottom-strand molecules (reference-orientation base at i is G): G stays G on the reference allele. A C>T
  variant (C:G -> T:A) reads A at position i. Methylation does not change this base.

So the bottom strand reports the variant allele fraction ``v`` and the top strand reports ``t = v + (1-v) m``,
where ``m`` is the methylation of the reference alleles. The naive estimator ``t`` is biased upward by the
variant; the variant-aware estimator ``m = (t - v) / (1 - v)`` removes the bias.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import stats


def simulate_site_reads(m, v, n_top, n_bot, rng, eps: float = 0.002):
    """Return (top_T, top_C, bot_A, bot_G) counts for sites with methylation ``m`` and variant fraction ``v``."""
    m, v = np.broadcast_arrays(np.asarray(m, float), np.asarray(v, float))
    t = v + (1 - v) * m
    t_obs = t * (1 - eps) + (1 - t) * eps
    b_obs = v * (1 - eps) + (1 - v) * eps
    top_T = rng.binomial(n_top, t_obs)
    bot_A = rng.binomial(n_bot, b_obs)
    return top_T, n_top - top_T, bot_A, n_bot - bot_A


@dataclass
class SiteEstimate:
    t: float
    v: float
    m_naive: float
    m_aware: float
    se_aware: float
    variant_p: float


def estimate_site(top_T, top_C, bot_A, bot_G, eps: float = 0.002) -> SiteEstimate:
    n_top, n_bot = top_T + top_C, bot_A + bot_G
    t = top_T / max(n_top, 1)
    v_raw = bot_A / max(n_bot, 1)
    v = float(np.clip((v_raw - eps) / (1 - 2 * eps), 0, 1))
    m_aware = float(np.clip((t - v) / max(1 - v, 1e-6), 0, 1))
    # delta-method variance of (t - v)/(1 - v)
    vt = t * (1 - t) / max(n_top, 1)
    vv = v_raw * (1 - v_raw) / max(n_bot, 1)
    dm_dt, dm_dv = 1 / (1 - v), (t - 1) / (1 - v) ** 2
    se = float(np.sqrt(dm_dt**2 * vt + dm_dv**2 * vv))
    p = float(stats.binomtest(int(bot_A), int(n_bot), eps, alternative="greater").pvalue) if n_bot else 1.0
    return SiteEstimate(float(t), v, float(t), m_aware, se, p)


def estimate_sites(top_T, top_C, bot_A, bot_G, eps: float = 0.002):
    """Vectorised estimator; returns arrays (m_naive, m_aware, v)."""
    top_T, top_C, bot_A, bot_G = (np.asarray(a, float) for a in (top_T, top_C, bot_A, bot_G))
    t = top_T / np.maximum(top_T + top_C, 1)
    v_raw = bot_A / np.maximum(bot_A + bot_G, 1)
    v = np.clip((v_raw - eps) / (1 - 2 * eps), 0, 1)
    m_aware = np.clip((t - v) / np.maximum(1 - v, 1e-6), 0, 1)
    return t, m_aware, v
