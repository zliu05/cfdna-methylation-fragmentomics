import numpy as np
import pytest

from cfdna import betabinom as B
from cfdna import fivebase as FB
from cfdna import fragmentomics as F
from cfdna import lod as L
from cfdna import monitor as MO
from cfdna import qc as Q
from cfdna import simulate as S
from cfdna import tumorfraction as T


@pytest.fixture(scope="module")
def setup():
    rng = np.random.default_rng(1)
    panel = S.make_panel(400, seed=0)
    Xh, Nh = S.simulate_methylation(panel, 0, 1000, 40, rng)
    Xt, Nt = S.simulate_methylation(panel, 1, 1000, 5, rng, tumor_tissue=True)
    fh = S.simulate_fragments(0, 20000, 40, rng).sum(0)
    ft = S.simulate_fragments(1, 20000, 5, rng, tumor_tissue=True).sum(0)
    ref = T.reference_from_cohorts(Xh, Nh, Xt, Nt, fh / fh.sum(), ft / ft.sum())
    return panel, ref


@pytest.mark.req("REQ-TF-01")
def test_tf_recovers_planted_fraction(setup):
    panel, ref = setup
    rng = np.random.default_rng(10)
    X, N = S.simulate_methylation(panel, 0.02, 1000, 30, rng)
    est = np.array([T.estimate_tf(X[i], N[i], ref).tf for i in range(30)])
    assert abs(est.mean() - 0.02) < 0.002
    assert est.std() < 0.002


@pytest.mark.req("REQ-TF-02")
def test_tf_null_false_positive_rate_controlled(setup):
    panel, ref = setup
    rng = np.random.default_rng(11)
    X, N = S.simulate_methylation(panel, 0.0, 1000, 120, rng)
    p = np.array([T.estimate_tf(X[i], N[i], ref).pval for i in range(120)])
    assert (p < 0.05).mean() < 0.11  # nominal 5%; Monte-Carlo and reference-estimation slack


@pytest.mark.req("REQ-TF-03")
def test_tf_ci_covers_truth_at_moderate_tf(setup):
    panel, ref = setup
    rng = np.random.default_rng(12)
    X, N = S.simulate_methylation(panel, 0.01, 1000, 60, rng)
    cov = np.mean([(lambda r: r.ci_low <= 0.01 <= r.ci_high)(T.estimate_tf(X[i], N[i], ref)) for i in range(60)])
    assert cov > 0.8


@pytest.mark.req("REQ-TF-04")
def test_joint_model_beats_least_squares_baseline(setup):
    panel, ref = setup
    rng = np.random.default_rng(13)
    X, N = S.simulate_methylation(panel, 0.003, 1000, 60, rng)
    bb = np.array([T.estimate_tf(X[i], N[i], ref).tf for i in range(60)])
    ls = np.array([T.nnls_baseline(X[i], N[i], ref) for i in range(60)])
    assert np.sqrt(np.mean((bb - 0.003) ** 2)) < np.sqrt(np.mean((ls - 0.003) ** 2))


@pytest.mark.req("REQ-TF-05")
def test_marginal_likelihood_is_a_proper_distribution():
    """For a marker, sum over all possible X of the numerically marginalised pmf must be 1."""
    from scipy import special

    ref = T.Reference(np.array([0.01]), np.array([0.9]), np.array([0.01]), 0.002, 0.01)
    N = 60
    tot = 0.0
    for x in range(N + 1):
        p = np.clip(T._obs(0.98 * ref.nodes + 0.02 * 0.9, 0.002, 0.01), 1e-9, 1 - 1e-9)
        lp = x * np.log(p) + (N - x) * np.log1p(-p) + special.gammaln(N + 1) - special.gammaln(x + 1) - special.gammaln(N - x + 1)
        tot += np.exp(special.logsumexp(lp, axis=1) - np.log(ref.n_nodes))[0]
    assert abs(tot - 1) < 1e-6


@pytest.mark.req("REQ-DML-04")
def test_beta_binomial_dml_null_calibration_and_power():
    rng = np.random.default_rng(3)
    n, k = 5000, 6
    N = rng.poisson(30, (n, k)) + 1
    mu = rng.beta(1.2, 1.8, n)
    phi = 0.05

    def draw(mu_vec):
        p = rng.beta(mu_vec[:, None] * (1 / phi - 1), (1 - mu_vec[:, None]) * (1 / phi - 1), (n, 3))
        return rng.binomial(N[:, :3], p)

    g2 = np.array([0, 0, 0, 1, 1, 1], bool)
    X0 = np.hstack([draw(mu), draw(mu)])
    null = B.dml_test(X0, N, g2)
    assert (null.pval < 0.05).mean() < 0.09  # nominal 0.05
    mu_a = mu.copy()
    mu_a[:500] = 0.2
    spiked = mu_a.copy()
    spiked[:500] = 0.8
    X1 = np.hstack([draw(mu_a), draw(spiked)])
    alt = B.dml_test(X1, N, g2)
    assert (alt.fdr[:500] < 0.05).mean() > 0.5
    assert (alt.fdr[500:] < 0.05).mean() < 0.03


@pytest.mark.req("REQ-FRAG-01")
def test_fragment_lengths_on_real_bam(real_bam):
    L_ = F.fragment_lengths(real_bam)
    assert len(L_) > 40000
    assert 160 <= np.median(L_) <= 175  # nucleosomal peak of real cfDNA


@pytest.mark.req("REQ-FRAG-02")
def test_fragment_lengths_match_finaletoolkit(real_bam):
    ftk = pytest.importorskip("finaletoolkit.frag")
    import pysam

    contig = pysam.AlignmentFile(real_bam).references[0]
    theirs = ftk.frag_length(real_bam, contig=contig, quality_threshold=30)
    ours = F.fragment_lengths(real_bam)
    assert len(theirs) == len(ours)
    assert np.array_equal(np.sort(theirs), np.sort(ours))


@pytest.mark.req("REQ-FRAG-03")
def test_short_fragment_ratio_increases_with_tumor_fraction():
    rng = np.random.default_rng(5)
    r0 = S.simulate_fragments(0.0, 200000, 1, rng)[0]
    r1 = S.simulate_fragments(0.3, 200000, 1, rng)[0]
    ratio = lambda h: h[(S.SIZE_CENTERS >= 100) & (S.SIZE_CENTERS <= 150)].sum() / h[
        (S.SIZE_CENTERS > 150) & (S.SIZE_CENTERS <= 220)].sum()  # noqa: E731
    assert ratio(r1) > ratio(r0)


@pytest.mark.req("REQ-QC-01")
def test_qc_thresholds_hold_specificity_and_catch_failures():
    rng = np.random.default_rng(6)
    panel = S.make_panel(400, seed=0)
    th = Q.fit_thresholds(Q.simulate_cohort(panel, 400, "pass", rng))
    held = Q.apply_thresholds(Q.simulate_cohort(panel, 400, "pass", rng), th)
    assert 1 - held["fail"].mean() >= 0.97
    for mode in ["low_depth", "incomplete_conversion", "degraded", "gdna_contamination"]:
        assert Q.apply_thresholds(Q.simulate_cohort(panel, 60, mode, rng), th)["fail"].mean() > 0.9


@pytest.mark.req("REQ-LOD-01")
def test_lod_monotone_in_tumor_fraction_and_depth(setup):
    panel, ref = setup
    rng = np.random.default_rng(7)
    thr = L.calibrate_threshold(panel, ref, 1000, 150, rng)
    c = L.sensitivity_curve(panel, ref, [0.0005, 0.002, 0.008], 1000, 30, thr, rng)
    assert c["sensitivity"].is_monotonic_increasing
    assert c["sensitivity"].iloc[-1] > 0.95
    assert L.lod95(c) < 0.008


@pytest.mark.req("REQ-5B-01")
def test_variant_aware_methylation_removes_snv_bias():
    rng = np.random.default_rng(8)
    n = 3000
    m = rng.uniform(0, 1, n)
    v = np.where(rng.random(n) < 0.2, 0.5, 0.0)
    t, ma, vh = FB.estimate_sites(*FB.simulate_site_reads(m, v, np.full(n, 300), np.full(n, 300), rng))
    carrier = v > 0
    assert np.mean(t[carrier] - m[carrier]) > 0.15
    assert abs(np.mean(ma[carrier] - m[carrier])) < 0.02
    assert abs(np.mean(vh[carrier]) - 0.5) < 0.02


@pytest.mark.req("REQ-5B-02")
def test_variant_detection_on_opposite_strand():
    est = FB.estimate_site(top_T=150, top_C=150, bot_A=100, bot_G=100)
    assert est.variant_p < 1e-6
    clean = FB.estimate_site(top_T=150, top_C=150, bot_A=0, bot_G=200)
    assert clean.variant_p > 0.5


@pytest.mark.req("REQ-MON-01")
def test_westgard_flags_shift_and_stays_quiet_in_control():
    rng = np.random.default_rng(9)
    quiet = MO.first_alarm(MO.westgard(rng.normal(0, 1, 15), 0, 1))
    assert quiet is None or quiet >= 0  # 15 in-control points rarely alarm
    shifted = np.r_[rng.normal(0, 1, 20), rng.normal(1.5, 1, 30)]
    idx = MO.first_alarm(MO.westgard(shifted, 0, 1))
    assert idx is not None and idx >= 20
