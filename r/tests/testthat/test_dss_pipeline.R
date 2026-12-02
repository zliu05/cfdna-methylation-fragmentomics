# Run after `Rscript r/dss_pipeline.R .` : checks the exported results.
library(testthat)
root <- Sys.getenv("CFDNA_ROOT", unset = "../../..")  # testthat runs with wd = this directory
rd <- function(f) read.csv(file.path(root, "results", f))

test_that("REQ-DML-01 DSS finds differential CpGs in the real RRBS example", {
  d <- rd("dss_example_dml.csv")
  expect_gt(nrow(d), 15000)  # 18,075 CpGs have coverage in both groups in the pinned fixture
  expect_gt(sum(d$fdr < 0.05, na.rm = TRUE), 50)
})

test_that("REQ-DML-02 on null data, p-values are not anti-conservative", {
  n <- rd("dss_sim_null.csv")
  expect_lt(mean(n$pval < 0.05, na.rm = TRUE), 0.08)
  expect_lt(mean(n$pval < 0.001, na.rm = TRUE), 0.003)
  expect_equal(sum(n$fdr < 0.05, na.rm = TRUE), 0)
})

test_that("REQ-DML-03 on spiked data, DSS ranks planted differences first (AUC) and controls FDR", {
  s <- rd("dss_sim_summary.csv"); v <- setNames(s$value, s$metric)
  expect_gt(v[["spiked_auc_by_pvalue"]], 0.9)
  expect_lt(v[["spiked_observed_fdp_fdr05"]], 0.10)
})
