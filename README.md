# cfdna-methylation-fragmentomics

Methods for **cell-free DNA (cfDNA) methylation and fragmentomics in cancer detection**, built to be checked: every claim
below is backed by a test or a results file in this repo, and every limitation is stated.

| Topic | What is here | Data |
|---|---|---|
| Differential methylation | R pipeline with **DSS** (beta-binomial, dispersion shrinkage) + an independent Python re-implementation, compared head to head | Real RRBS example from DSS; simulation with planted truth |
| Tumor fraction (ctDNA) | Probabilistic mixture model of methylation counts (+ optional fragment-size term), profile-likelihood CI, boundary LRT, least-squares baseline | Simulation with known tumor fraction |
| Limit of detection | Dilution-series simulation, threshold calibrated at 99% specificity, LOD95 vs depth | Simulation |
| Fragmentomics | Fragment-length extraction with pysam, validated against FinaleToolkit | **Real cfDNA BAM** (FinaleToolkit test data, hg19 chr1 6 Mb) |
| Genotype-preserving methylation reads | Variant-aware estimator for chemistry where methylated C reads as T and unmodified C stays C | Simulation |
| QC and monitoring | Thresholds at 99% specificity, failure-mode scoring, Westgard drift rules | Simulation |
| Verification | Requirement-to-test trace, tests that fail if a requirement loses its test | -- |

## What is real and what is simulated

* **Real:** the DSS RRBS example (tissue, 2 vs 2 replicates) and a real paired-end cfDNA BAM (42,931 usable fragments, median
  169 bp). Both are downloaded from pinned commits of public GitHub repositories and checked by SHA-256
  (`scripts/fetch_public_data.py`).
* **Simulated:** all tumor-fraction, limit-of-detection, QC and 5-base-style results. I could not reach a public cfDNA
  methylation dataset with known tumor fraction from the environment this was built in, so those results show that the
  methods behave correctly **when the model is right**, not that they work on patient data. Real-data validation is the
  obvious next step (see "Limitations").

## Results (all reproducible with `make all`)

![fragments](results/figures/real_cfdna_fragment_lengths.png)

**Fragmentomics.** On real cfDNA the median fragment is 169 bp with the expected nucleosomal peak; my pysam extraction gives
exactly the same 42,931 lengths as `finaletoolkit.frag.frag_length` (test `REQ-FRAG-02`).

**Differential methylation** (`results/dss_sim_summary.csv`, `results/dss_vs_python_agreement.csv`)

| 3 vs 3 simulation, 8% planted differences | DSS (R) | Python re-implementation |
|---|---|---|
| AUC for planted CpGs | 0.914 | 0.917 |
| True-positive rate at FDR 5% | 0.41 | 0.26 |
| Observed false-discovery proportion at FDR 5% | 0.058 | 0.022 |

On null data DSS gives 4.0% of p-values below 0.05 and no FDR calls. Rankings agree (Spearman 0.96 on -log10 p); the Python
version is more conservative. On the real RRBS example DSS tests 18,075 CpGs and calls 710 at p < 0.001 and 189 DMRs.

![tf](results/figures/tumor_fraction_accuracy.png)

**Tumor fraction** (`results/tumor_fraction_accuracy.csv`). Estimates are essentially unbiased from 0.05% to 5%, RMSE 3-6 x 10^-4,
about 3-4x lower than a least-squares baseline; 95% CI coverage is 87-100% (30 samples per point, so +/- ~5 points).
False-positive rate on 200 healthy samples at p < 0.05: 2% (conservative).

![lod](results/figures/lod_curves.png)

**Limit of detection** (`results/lod95.csv`; simulated 400-marker panel, 99% specificity, 40 replicates per point).

| Depth per marker | LOD95 (tumor fraction) |
|---|---|
| 300x | 0.20% |
| 1000x | 0.15% |
| 3000x | 0.10% |

With 40 replicates per point each sensitivity has a standard error of up to ~0.08, so treat these as +/- 0.05 percentage points.

**QC** (`results/qc_failure_modes.csv`). Thresholds are quantiles of 1,000 passing simulated samples. Held-out passing samples are
rejected 2.4% of the time (target <= 1%, see validation report). The simulated failures are large and are all caught; a graded
conversion-failure series (`results/qc_conversion_severity.csv`) shows the transition: 16% rejected at +0.05 percentage points of
false-positive rate, 67% at +0.1, 100% at +0.2.

![5b](results/figures/fivebase_variant_aware.png)

**Genotype-preserving read model** (`results/fivebase_variant_aware.csv`). At C>T carrier CpGs the naive T/(T+C) estimate is biased
by +0.24 methylation; using the opposite-strand reads to estimate the variant fraction brings the bias to -0.0006 and RMSE from
0.29 to 0.06. Non-carriers are unaffected.

**Monitoring** (`results/monitoring.csv`). With all five Westgard rules, the chance of a false alarm within 40 in-control runs is
25%, and a linear drift to +2.5 SD is detected in a median 18 runs (75% detected within the series). The 4_1s and 10_x rules are
sensitive but noisy; a production scheme would use them as warnings and 1_3s / 2_2s / R_4s as rejections.

## How it is organised

```
src/cfdna/        simulate, tumorfraction, betabinom (DML), fragmentomics, qc, lod, fivebase, monitor, cli
r/dss_pipeline.R  DSS on real + simulated data, exports CSV;  r/tests/testthat/ checks the exports
tests/            pytest; each test is tagged with a requirement id (docs/requirements_trace.md)
scripts/          fetch_public_data.py (pinned, hash-checked), run_results.py (all figures/CSVs, seeded)
docs/             validation_report.md, model_card.md, requirements_trace.md
```

```bash
pip install -e ".[dev]"
make data      # pinned public data
make r         # DSS pipeline + testthat (needs R with DSS, bsseq)
make results   # figures and CSVs (about 6 minutes)
make test      # pytest (about 90 s)
```

CI (`.github/workflows/ci.yml`) and the `Dockerfile` are written but **were not run** where this was developed; the first
GitHub Actions run is their first test.

## Limitations

* No real cfDNA methylation with known tumor fraction was used; accuracy and LOD numbers are for simulated data and depend on
  the simulator's assumptions (documented in `docs/model_card.md`).
* The healthy reference is estimated from 40 simulated samples; errors in a real reference would add bias the CIs ignore.
* The Python DML is a compact re-implementation with AI assistance, not a replacement for DSS; it has no spatial smoothing.
* The fragment-size term is a minor contributor in these simulations and its weight (0.02) is a hand-set tempering factor.
* Sample sizes in the sensitivity curves are small (30-40 replicates per point).

## Licenses and data

Code: MIT. Data are not redistributed; `scripts/fetch_public_data.py` downloads files from DSS (GPL, `haowulab/DSS`) and
FinaleToolkit (MIT, `epifluidlab/FinaleToolkit`) at pinned commits.
