.PHONY: data test r results all
data:
	python scripts/fetch_public_data.py
test:
	python -m pytest -q
r:
	Rscript r/dss_pipeline.R . && Rscript -e 'testthat::test_dir("r/tests/testthat")'
results:
	python scripts/run_results.py
all: data r results test
