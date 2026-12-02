#!/usr/bin/env python
"""Generate every figure and CSV in results/ from the pinned public data and seeded simulations.

Usage: python scripts/run_results.py   (run `python scripts/fetch_public_data.py` and `Rscript r/dss_pipeline.R .` first)
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from cfdna import betabinom as B  # noqa: E402
from cfdna import fivebase as FB  # noqa: E402
from cfdna import fragmentomics as F  # noqa: E402
from cfdna import lod as L  # noqa: E402
from cfdna import monitor as MO  # noqa: E402
from cfdna import qc as Q  # noqa: E402
from cfdna import simulate as S  # noqa: E402
from cfdna import tumorfraction as T  # noqa: E402

RES, FIG = ROOT / "results", ROOT / "results/figures"
FIG.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"figure.dpi": 130, "axes.spines.top": False, "axes.spines.right": False, "font.size": 9})


def fragments():
    bam = ROOT / "data/public/cfdna/hg19.chr1.6Mb.bam"
    L_ = F.fragment_lengths(str(bam))
    pd.Series(F.summarize(L_)).to_csv(RES / "real_cfdna_fragment_summary.csv", header=["value"])
    fig, ax = plt.subplots(figsize=(5, 3))
    ax.hist(L_, bins=np.arange(50, 401, 5), color="#4C72B0")
    ax.axvline(np.median(L_), color="k", ls="--", lw=1)
    ax.set(xlabel="fragment length (bp)", ylabel="fragments", title=f"Real cfDNA, hg19 chr1 6 Mb (n={len(L_):,})")
    fig.tight_layout(); fig.savefig(FIG / "real_cfdna_fragment_lengths.png"); plt.close(fig)


def dss_agreement():
    sp = pd.read_csv(RES / "dss_sim_spiked.csv")
    cnt = pd.read_csv(RES / "sim_spiked_counts.csv")
    X = cnt[[f"X.{i}" for i in range(1, 7)]].to_numpy(); N = cnt[[f"N.{i}" for i in range(1, 7)]].to_numpy()
    py = B.dml_test(X, N, np.array([0, 0, 0, 1, 1, 1], bool))
    ok = np.isfinite(py.pval) & np.isfinite(sp.pval)
    rho = pd.Series(-np.log10(py.pval[ok].to_numpy())).corr(pd.Series(-np.log10(sp.pval[ok].to_numpy())), method="spearman")
    auc = lambda s, y: (pd.Series(s).rank()[y].sum() - y.sum() * (y.sum() + 1) / 2) / (y.sum() * (~y).sum())  # noqa: E731
    y = sp.truth.to_numpy()
    out = {"spearman_neglog10p_python_vs_DSS": rho,
           "auc_python": auc(-np.log10(py.pval.fillna(1)).to_numpy(), y), "auc_DSS": auc(-np.log10(sp.pval.fillna(1)).to_numpy(), y),
           "python_fdp_at_fdr05": float((~y[py.fdr < .05]).mean()), "DSS_fdp_at_fdr05": float((~y[sp.fdr < .05]).mean()),
           "python_tpr_at_fdr05": float((py.fdr < .05)[y].mean()), "DSS_tpr_at_fdr05": float((sp.fdr < .05)[y].mean())}
    pd.Series(out).to_csv(RES / "dss_vs_python_agreement.csv", header=["value"])
    fig, ax = plt.subplots(figsize=(3.8, 3.6))
    ax.scatter(-np.log10(sp.pval[ok]), -np.log10(py.pval[ok]), s=2, alpha=.3, c=np.where(y[ok], "#C44E52", "#4C72B0"))
    ax.set(xlabel="DSS  -log10 p", ylabel="python  -log10 p", title=f"Spearman {rho:.3f} (red = planted)")
    fig.tight_layout(); fig.savefig(FIG / "dss_vs_python.png"); plt.close(fig)
    return out


def reference(rng, panel):
    Xh, Nh = S.simulate_methylation(panel, 0, 1000, 40, rng)
    Xt, Nt = S.simulate_methylation(panel, 1, 1000, 5, rng, tumor_tissue=True)
    fh = S.simulate_fragments(0, 20000, 40, rng).sum(0); ft = S.simulate_fragments(1, 20000, 5, rng, tumor_tissue=True).sum(0)
    return T.reference_from_cohorts(Xh, Nh, Xt, Nt, fh / fh.sum(), ft / ft.sum())


def tumor_fraction(rng, panel, ref):
    tfs = [0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05]
    rows = []
    for tf in tfs:
        X, N = S.simulate_methylation(panel, tf, 1000, 30, rng)
        e = [T.estimate_tf(X[i], N[i], ref) for i in range(30)]
        ls = [T.nnls_baseline(X[i], N[i], ref) for i in range(30)]
        rows.append({"tf_true": tf, "model_mean": np.mean([x.tf for x in e]), "model_rmse": np.sqrt(np.mean([(x.tf - tf) ** 2 for x in e])),
                     "baseline_rmse": np.sqrt(np.mean([(x - tf) ** 2 for x in ls])),
                     "ci_coverage": np.mean([x.ci_low <= tf <= x.ci_high for x in e])})
    df = pd.DataFrame(rows); df.to_csv(RES / "tumor_fraction_accuracy.csv", index=False)
    X, N = S.simulate_methylation(panel, 0.0, 1000, 200, rng)
    p = np.array([T.estimate_tf(X[i], N[i], ref).pval for i in range(200)])
    pd.Series({"null_fpr_at_p0.05": float((p < .05).mean()), "n": 200}).to_csv(RES / "tumor_fraction_null.csv", header=["value"])
    fig, ax = plt.subplots(1, 2, figsize=(7, 3))
    ax[0].loglog(df.tf_true, df.model_rmse, "o-", label="beta-binomial model"); ax[0].loglog(df.tf_true, df.baseline_rmse, "s--", label="least-squares baseline")
    ax[0].set(xlabel="true tumor fraction", ylabel="RMSE of estimate"); ax[0].legend(frameon=False)
    ax[1].semilogx(df.tf_true, df.ci_coverage, "o-"); ax[1].axhline(.95, color="k", ls=":"); ax[1].set(xlabel="true tumor fraction", ylabel="95% CI coverage", ylim=(0, 1.02))
    fig.tight_layout(); fig.savefig(FIG / "tumor_fraction_accuracy.png"); plt.close(fig)


def lod(rng, panel, ref):
    tfs = [0.0005, 0.001, 0.0015, 0.002, 0.003, 0.005]
    allc, lods = [], []
    for depth in (300, 1000, 3000):
        thr = L.calibrate_threshold(panel, ref, depth, 300, rng)
        c = L.sensitivity_curve(panel, ref, tfs, depth, 40, thr, rng); c["threshold"] = thr
        allc.append(c); lods.append({"depth": depth, "lod95": L.lod95(c), "threshold": thr})
    pd.concat(allc).to_csv(RES / "lod_curves.csv", index=False); pd.DataFrame(lods).to_csv(RES / "lod95.csv", index=False)
    fig, ax = plt.subplots(figsize=(4.6, 3.2))
    for c in allc:
        ax.semilogx(c.tf, c.sensitivity, "o-", label=f"{int(c.depth.iloc[0])}x per marker")
    ax.axhline(.95, color="k", ls=":"); ax.set(xlabel="tumor fraction", ylabel="sensitivity at 99% specificity")
    ax.legend(frameon=False); fig.tight_layout(); fig.savefig(FIG / "lod_curves.png"); plt.close(fig)


def qc(rng, panel):
    th = Q.fit_thresholds(Q.simulate_cohort(panel, 1000, "pass", rng))
    held = Q.apply_thresholds(Q.simulate_cohort(panel, 1000, "pass", rng), th)
    rows = [{"condition": "pass (held-out)", "reject_rate": held["fail"].mean()}]
    for mode in ["low_depth", "incomplete_conversion", "degraded", "gdna_contamination"]:
        rows.append({"condition": mode, "reject_rate": Q.apply_thresholds(Q.simulate_cohort(panel, 200, mode, rng), th)["fail"].mean()})
    pd.DataFrame(rows).to_csv(RES / "qc_failure_modes.csv", index=False)
    pd.DataFrame({k: [v[0], v[1]] for k, v in th.items()}, index=["lower", "upper"]).T.to_csv(RES / "qc_thresholds.csv")
    # graded severity: extra false-positive (conversion failure) rate
    from dataclasses import replace
    sev = []
    for extra in [0.0, 0.0005, 0.001, 0.002, 0.005, 0.01]:
        d = []
        for _ in range(150):
            p2 = replace(panel, fp=panel.fp + extra)
            n_ctrl = int(rng.poisson(20000)); d.append({"fp_rate": rng.binomial(n_ctrl, p2.fp) / n_ctrl})
        sev.append({"extra_fp": extra, "reject_rate": (pd.DataFrame(d)["fp_rate"] > th["fp_rate"][1]).mean()})
    pd.DataFrame(sev).to_csv(RES / "qc_conversion_severity.csv", index=False)


def fivebase(rng):
    n = 4000
    m = rng.uniform(0, 1, n); v = np.where(rng.random(n) < 0.15, 0.5, 0.0)
    t, ma, vh = FB.estimate_sites(*FB.simulate_site_reads(m, v, np.full(n, 300), np.full(n, 300), rng))
    c = v > 0
    pd.DataFrame([{"group": "variant carriers", "naive_bias": (t - m)[c].mean(), "aware_bias": (ma - m)[c].mean(), "naive_rmse": np.sqrt(((t - m)[c] ** 2).mean()), "aware_rmse": np.sqrt(((ma - m)[c] ** 2).mean())},
                  {"group": "non-carriers", "naive_bias": (t - m)[~c].mean(), "aware_bias": (ma - m)[~c].mean(), "naive_rmse": np.sqrt(((t - m)[~c] ** 2).mean()), "aware_rmse": np.sqrt(((ma - m)[~c] ** 2).mean())}]).to_csv(RES / "fivebase_variant_aware.csv", index=False)
    fig, ax = plt.subplots(1, 2, figsize=(6.4, 3), sharey=True)
    ax[0].scatter(m[c], t[c], s=4, c="#C44E52"); ax[0].plot([0, 1], [0, 1], "k:"); ax[0].set(title="naive (T / (T+C))", xlabel="true methylation", ylabel="estimate")
    ax[1].scatter(m[c], ma[c], s=4, c="#55A868"); ax[1].plot([0, 1], [0, 1], "k:"); ax[1].set(title="variant-aware", xlabel="true methylation")
    fig.suptitle("C>T carriers (VAF 0.5) at CpGs", fontsize=9); fig.tight_layout(); fig.savefig(FIG / "fivebase_variant_aware.png"); plt.close(fig)


def monitoring(rng):
    x = np.r_[rng.normal(0, 1, 40), rng.normal(0, 1, 40) + np.linspace(0, 2.5, 40)]
    fl = MO.westgard(x, 0, 1); first = MO.first_alarm(fl)
    fig, ax = plt.subplots(figsize=(5.4, 2.8)); ax.plot(x, "o-", ms=3, lw=.7)
    for k, c in [(0, "k"), (1, "r"), (-1, "r")]: ax.axhline(3 * k, color=c, ls=":", lw=.8)
    if first is not None: ax.axvline(first, color="#C44E52"); ax.set_title(f"example series; drift starts at run 40; first alarm at run {first}")
    ax.set(xlabel="run", ylabel="control z-score"); fig.tight_layout(); fig.savefig(FIG / "drift_monitoring.png"); plt.close(fig)
    # operating characteristics over many simulated series (40 in-control runs, then a linear drift to +2.5 SD)
    fa, delays = 0, []
    for _ in range(1000):
        z = np.r_[rng.normal(0, 1, 40), rng.normal(0, 1, 40) + np.linspace(0, 2.5, 40)]
        a = MO.first_alarm(MO.westgard(z, 0, 1))
        if a is not None and a < 40:
            fa += 1
        elif a is not None:
            delays.append(a - 40)
    pd.Series({"example_first_alarm": first, "false_alarm_prob_in_40_control_runs": fa / 1000,
               "median_runs_to_detect_drift": float(np.median(delays)) if delays else np.nan,
               "detected_after_onset_fraction": len(delays) / 1000}).to_csv(RES / "monitoring.csv", header=["value"])


if __name__ == "__main__":
    rng = np.random.default_rng(2024)
    panel = S.make_panel(400, seed=0)
    fragments(); print(dss_agreement())
    ref = reference(rng, panel)
    tumor_fraction(rng, panel, ref); lod(rng, panel, ref); qc(rng, panel); fivebase(rng); monitoring(rng)
    print("done")
