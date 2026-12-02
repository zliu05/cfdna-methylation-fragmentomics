# Model card: tumor-fraction estimator

**Purpose.** Estimate the fraction of cfDNA from a tumor in a sample from targeted methylation counts (and optionally fragment
sizes); decide whether tumor DNA is detected. Research demonstration, not for clinical use.

**Inputs.** Per-marker methylated-read count X and depth N; a reference built from healthy samples (per-marker mean methylation
and between-person correlation) and tumor tissue (per-marker mean methylation); optional fragment-size histograms.

**Model.** Healthy true methylation b ~ Beta(mean, rho); sample = obs[(1-tf) b + tf * tumor_mean]; obs[b] = fp + (1-fn-fp) b;
X ~ Binomial(N, .). b is marginalised numerically. Fragment term: multinomial likelihood of the size histogram under the
(1-tf)/tf mixture of healthy and tumor size distributions, weighted 0.02. Estimation: grid + bounded 1-D optimisation, profile
likelihood CI, boundary LRT (0.5 chi2_1). Detection calls use an empirical threshold from healthy simulated samples.

**Simulator assumptions** (`simulate.py`): 400 markers, 70% tumor-hypermethylated (healthy ~0.02, tumor ~0.87) and 30%
hypomethylated; healthy ICC around 0.01; error rates fp = 0.2%, fn = 1%; negative-binomial depth (dispersion 0.1); tumor
fragments centred at 145 bp vs 167 bp for healthy.

**Evaluated on:** simulation only (see README). **Not evaluated on:** real patient data, other tumor types, panels with
heterogeneous tumor methylation, clonal haematopoiesis or other non-tumor signal in the markers, batch effects between
reference and test samples.

**Failure modes to expect on real data:** reference mismatch (biases tf and is not reflected in the CI), markers whose healthy
variation is not Beta-shaped, overstated precision when tumor methylation is heterogeneous.
