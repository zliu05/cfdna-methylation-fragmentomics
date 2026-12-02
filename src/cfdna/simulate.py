"""Simulate targeted-methylation + fragment-size data from cfDNA with a known tumor fraction.

Model (all parameters are explicit and documented in ``docs/model_card.md``):

* Marker panel: ``M`` regions. 70% are tumor-hypermethylated (healthy beta ~0.02, tumor ~0.87), 30% are
  tumor-hypomethylated (healthy ~0.88, tumor ~0.15).
* Healthy cfDNA methylation varies between people: sample-level beta ~ Beta with mean ``beta_h`` and intra-class
  correlation ``rho_h`` (per marker).
* A sample with tumor fraction ``tf`` has true methylation ``(1-tf)*beta_healthy_sample + tf*beta_tumor``.
* The assay misreads: unmethylated read as methylated with prob ``fp`` (incomplete conversion), methylated read as
  unmethylated with prob ``fn``. Per-marker unique depth is negative-binomial.
* Fragment sizes: healthy and tumor size distributions are mixtures of nucleosomal peaks (tumor DNA is shorter,
  centred near 145 bp vs 167 bp). Per-sample histograms are Dirichlet-multinomial (between-person variation).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

SIZE_EDGES = np.arange(50, 401, 10)  # 35 bins of 10 bp covering 50-400 bp
SIZE_CENTERS = (SIZE_EDGES[:-1] + SIZE_EDGES[1:]) / 2


@dataclass
class Panel:
    beta_h: np.ndarray  # healthy mean methylation per marker
    beta_t: np.ndarray  # tumor mean methylation per marker
    rho_h: np.ndarray  # healthy between-person overdispersion (intra-class correlation)
    fp: float = 0.002  # P(read methylated | truly unmethylated)
    fn: float = 0.01  # P(read unmethylated | truly methylated)

    @property
    def n_markers(self) -> int:
        return len(self.beta_h)


def make_panel(n_markers: int = 400, seed: int = 0, fp: float = 0.002, fn: float = 0.01) -> Panel:
    rng = np.random.default_rng(seed)
    hyper = rng.random(n_markers) < 0.7
    beta_h = np.where(hyper, rng.beta(1, 40, n_markers), rng.beta(15, 2, n_markers))
    beta_t = np.where(hyper, rng.beta(20, 3, n_markers), rng.beta(3, 15, n_markers))
    rho_h = np.exp(rng.normal(np.log(0.01), 0.5, n_markers))
    return Panel(beta_h, beta_t, rho_h, fp, fn)


def _observed(p: np.ndarray, fp: float, fn: float) -> np.ndarray:
    return p * (1 - fn) + (1 - p) * fp


def simulate_methylation(panel: Panel, tf: float | np.ndarray, depth: float, n_samples: int,
                         rng: np.random.Generator, tumor_tissue: bool = False):
    """Return (X methylated reads, N depth), each (n_samples, M). ``tf`` may be a scalar or per-sample array.

    ``tumor_tissue=True`` simulates pure tumor DNA (tf=1) used as the tumor reference.
    """
    M = panel.n_markers
    tf = np.broadcast_to(np.asarray(1.0 if tumor_tissue else tf, float), (n_samples,))[:, None]
    # between-person variation of the healthy component
    conc = 1 / panel.rho_h - 1
    a, b = panel.beta_h * conc, (1 - panel.beta_h) * conc
    beta_person = rng.beta(np.broadcast_to(a, (n_samples, M)), np.broadcast_to(b, (n_samples, M)))
    p_true = (1 - tf) * beta_person + tf * panel.beta_t
    p_obs = _observed(p_true, panel.fp, panel.fn)
    # negative binomial depth (mean ``depth``, dispersion 0.1)
    r = 1 / 0.1
    N = rng.negative_binomial(r, r / (r + depth), size=(n_samples, M))
    X = rng.binomial(N, p_obs)
    return X, N


def _size_pdf(components: list[tuple[float, float, float]]) -> np.ndarray:
    x = SIZE_CENTERS
    pdf = np.zeros_like(x, float)
    for w, mu, sd in components:
        pdf += w * np.exp(-0.5 * ((x - mu) / sd) ** 2) / sd
    return pdf / pdf.sum()


F_HEALTHY = _size_pdf([(0.80, 167, 10), (0.10, 120, 30), (0.10, 330, 25)])
F_TUMOR = _size_pdf([(0.60, 145, 10), (0.20, 167, 10), (0.14, 120, 30), (0.06, 330, 25)])


def simulate_fragments(tf: float | np.ndarray, n_frag: int, n_samples: int, rng: np.random.Generator,
                       tumor_tissue: bool = False, concentration: float = 3000.0) -> np.ndarray:
    """Per-sample fragment-size histograms (n_samples, n_bins). ``concentration`` sets between-person variation."""
    tf = np.broadcast_to(np.asarray(1.0 if tumor_tissue else tf, float), (n_samples,))
    out = np.zeros((n_samples, len(SIZE_CENTERS)), int)
    for i in range(n_samples):
        base = (1 - tf[i]) * F_HEALTHY + tf[i] * F_TUMOR
        p = rng.dirichlet(base * concentration)
        out[i] = rng.multinomial(n_frag, p)
    return out
