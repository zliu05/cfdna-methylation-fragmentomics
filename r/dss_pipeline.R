#!/usr/bin/env Rscript
# Differential methylation with DSS (beta-binomial, dispersion shrinkage).
#   1. Real data: DSS's bundled RRBS example (2 vs 2 replicates), as in the DSS vignette.
#   2. Simulation with planted truth: 3 vs 3 replicates, 8% of CpGs differ by 0.15-0.4 (known labels),
#      plus a null set (no differences) to check p-value calibration.
# Outputs go to results/ as CSV so the Python implementation can be compared on identical inputs.
suppressPackageStartupMessages({library(DSS); library(bsseq)})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[1] else "."
dir.create(file.path(root, "results"), showWarnings = FALSE, recursive = TRUE)

read_example <- function(f) read.table(file.path(root, "data/public/dss", f), header = TRUE, stringsAsFactors = FALSE)

# ---- 1. real RRBS example -------------------------------------------------------------------------------------
c11 <- read_example("cond1_1.txt"); c12 <- read_example("cond1_2.txt")
c21 <- read_example("cond2_1.txt"); c22 <- read_example("cond2_2.txt")
bs <- makeBSseqData(list(c11, c12, c21, c22), c("C1", "C2", "N1", "N2"))
dml <- DMLtest(bs, group1 = c("C1", "C2"), group2 = c("N1", "N2"), smoothing = FALSE)
dml_s <- DMLtest(bs, group1 = c("C1", "C2"), group2 = c("N1", "N2"), smoothing = TRUE, smoothing.span = 500)
sig <- callDML(dml, p.threshold = 0.001)
dmr <- callDMR(dml_s, p.threshold = 0.01, minlen = 50, minCG = 3, dis.merge = 100)
write.csv(as.data.frame(dml), file.path(root, "results/dss_example_dml.csv"), row.names = FALSE)
write.csv(as.data.frame(dmr), file.path(root, "results/dss_example_dmr.csv"), row.names = FALSE)
cat(sprintf("real data: %d CpGs tested, %d DML at p<0.001, %d DMRs\n", nrow(dml), nrow(sig), nrow(dmr)))

# ---- 2. simulation with planted truth -------------------------------------------------------------------------
simulate_set <- function(n_loci, spike_frac, n_rep = 3, depth = 30, seed = 1) {
  set.seed(seed)
  base <- rbeta(n_loci, 1.2, 1.8)                       # baseline methylation
  phi  <- rbeta(n_loci, 1, 30) * 0.5 + 0.01              # between-replicate dispersion
  truth <- rep(FALSE, n_loci); truth[sample(n_loci, round(spike_frac * n_loci))] <- TRUE
  delta <- ifelse(truth, sample(c(-1, 1), n_loci, TRUE) * runif(n_loci, 0.15, 0.4), 0)
  mu2 <- pmin(pmax(base + delta, 0.02), 0.98)
  draw <- function(mu) {
    N <- rnbinom(n_loci * n_rep, mu = depth, size = 8) + 1
    N <- matrix(N, n_loci)
    X <- N
    for (j in seq_len(n_rep)) {
      p <- rbeta(n_loci, mu * (1 / phi - 1), (1 - mu) * (1 / phi - 1))
      X[, j] <- rbinom(n_loci, N[, j], p)
    }
    list(X = X, N = N)
  }
  a <- draw(base); b <- draw(mu2)
  list(X = cbind(a$X, b$X), N = cbind(a$N, b$N), truth = truth, mu1 = base, mu2 = mu2)
}

as_bs <- function(sim) {
  n <- ncol(sim$X)
  BSseq(chr = rep("chr1", nrow(sim$X)), pos = seq_len(nrow(sim$X)) * 100,
        M = sim$X, Cov = sim$N, sampleNames = paste0("s", seq_len(n)))
}

spk <- simulate_set(20000, 0.08, seed = 11)
nul <- simulate_set(20000, 0.00, seed = 12)
d_spk <- DMLtest(as_bs(spk), group1 = paste0("s", 1:3), group2 = paste0("s", 4:6), smoothing = FALSE)
d_nul <- DMLtest(as_bs(nul), group1 = paste0("s", 1:3), group2 = paste0("s", 4:6), smoothing = FALSE)

res <- data.frame(pos = d_spk$pos, truth = spk$truth, true_diff = (spk$mu1 - spk$mu2),
                  mu1 = d_spk$mu1, mu2 = d_spk$mu2, diff = d_spk$diff, stat = d_spk$stat,
                  pval = d_spk$pval, fdr = d_spk$fdr)
write.csv(res, file.path(root, "results/dss_sim_spiked.csv"), row.names = FALSE)
write.csv(data.frame(pos = d_nul$pos, pval = d_nul$pval, fdr = d_nul$fdr),
          file.path(root, "results/dss_sim_null.csv"), row.names = FALSE)
# counts, so the Python implementation can be run on the same inputs
write.csv(data.frame(pos = d_spk$pos, X = spk$X, N = spk$N), file.path(root, "results/sim_spiked_counts.csv"), row.names = FALSE)

# summary
rank_auc <- function(score, lab) { r <- rank(score); n1 <- sum(lab); n0 <- sum(!lab)
  (sum(r[lab]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
call <- res$fdr < 0.05
summ <- data.frame(
  metric = c("spiked_auc_by_pvalue", "spiked_tpr_fdr05", "spiked_observed_fdp_fdr05", "null_fraction_p_lt_0.05",
             "null_fraction_p_lt_0.001", "null_fdr05_calls"),
  value = c(rank_auc(-log10(res$pval), res$truth), mean(call[res$truth]), mean(!res$truth[call]),
            mean(d_nul$pval < 0.05, na.rm = TRUE), mean(d_nul$pval < 0.001, na.rm = TRUE),
            sum(d_nul$fdr < 0.05, na.rm = TRUE)))
write.csv(summ, file.path(root, "results/dss_sim_summary.csv"), row.names = FALSE)
print(summ)
