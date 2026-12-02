# Requirements and verification trace

Each requirement has an id, the acceptance criterion, and the test that verifies it. `tests/test_requirements_trace.py`
fails if a Python-verified requirement has no test marked `@pytest.mark.req("<id>")`.

| Id | Requirement | Acceptance criterion | Verified by |
|---|---|---|---|
| REQ-TF-01 | Tumor-fraction estimate is accurate | mean error < 0.002 and SD < 0.002 at tf = 0.02 (30 simulated samples) | `test_tf_recovers_planted_fraction` |
| REQ-TF-02 | False-positive rate is controlled | <11% of healthy samples at p < 0.05 (nominal 5%) | `test_tf_null_false_positive_rate_controlled` |
| REQ-TF-03 | Confidence intervals are honest | >80% coverage at tf = 0.01 | `test_tf_ci_covers_truth_at_moderate_tf` |
| REQ-TF-04 | Model outperforms the naive baseline | lower RMSE than least squares at tf = 0.003 | `test_joint_model_beats_least_squares_baseline` |
| REQ-TF-05 | Likelihood is a proper distribution | marginal pmf sums to 1 (1e-6) | `test_marginal_likelihood_is_a_proper_distribution` |
| REQ-DML-01 | DSS pipeline detects differential CpGs in real data | >50 CpGs at FDR < 0.05 on the RRBS example | R: `test_dss_pipeline.R` |
| REQ-DML-02 | DSS p-values are not anti-conservative on null data | <8% at p<0.05; 0 FDR calls | R: `test_dss_pipeline.R` |
| REQ-DML-03 | DSS recovers planted differences | AUC > 0.9; observed FDP < 10% at FDR 5% | R: `test_dss_pipeline.R` |
| REQ-DML-04 | Python beta-binomial DML is calibrated and powered | null <9% at p<0.05; power >50%; <3% false calls at FDR 5% | `test_beta_binomial_dml_null_calibration_and_power` |
| REQ-FRAG-01 | Fragment sizes from real cfDNA show the nucleosomal peak | >40,000 fragments; median 160-175 bp | `test_fragment_lengths_on_real_bam` |
| REQ-FRAG-02 | Fragment extraction agrees with FinaleToolkit | identical multiset of lengths | `test_fragment_lengths_match_finaletoolkit` |
| REQ-FRAG-03 | Short-fragment ratio rises with tumor fraction | ratio(tf=0.3) > ratio(tf=0) | `test_short_fragment_ratio_increases_with_tumor_fraction` |
| REQ-QC-01 | QC thresholds hold specificity and catch failures | >=97% of held-out passing samples pass; >90% of each failure mode rejected | `test_qc_thresholds_hold_specificity_and_catch_failures` |
| REQ-LOD-01 | Sensitivity is monotone; LOD95 reported | monotone curve, >95% sensitivity at tf=0.008 | `test_lod_monotone_in_tumor_fraction_and_depth` |
| REQ-5B-01 | Variant-aware readout removes SNV bias at CpGs | bias at carriers < 0.02 (naive > 0.15) | `test_variant_aware_methylation_removes_snv_bias` |
| REQ-5B-02 | Variants are detectable from the opposite strand | p < 1e-6 with 100/200 alt reads; p > 0.5 with none | `test_variant_detection_on_opposite_strand` |
| REQ-MON-01 | Drift is flagged by Westgard rules | alarm at/after drift onset | `test_westgard_flags_shift_and_stays_quiet_in_control` |
