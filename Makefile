.PHONY: help test lint build-containers run-fixture run-fixture-smk-r run-fixture-smk-py run-fixture-nf-py docs clean

FIXTURE_DIR := tests/fixtures/synth
RESULTS_DIR := results
SMK_R_CONFIG := config/default.yaml
SMK_PY_CONFIG := config/default.yaml
APPTAINER_ARGS := --use-apptainer
SNAKEMAKE_CORES ?= 4

help:
	@echo "WGCNA Pipeline Makefile"
	@echo ""
	@echo "Targets:"
	@echo "  help               Show this help message"
	@echo "  test               Run all unit and integration tests"
	@echo "  lint               Run all linters (snakefmt, ruff, shellcheck, lintr)"
	@echo "  build-containers   Build Docker/Apptainer images"
	@echo "  run-fixture        Run all three pipelines on test fixture"
	@echo "  run-fixture-smk-r  Run Snakemake-R pipeline on fixture"
	@echo "  run-fixture-smk-py Run Snakemake-Python pipeline on fixture"
	@echo "  run-fixture-nf-py  Run Nextflow-Python pipeline on fixture"
	@echo "  docs               Build documentation site"
	@echo "  clean              Remove generated outputs"

# ─── Linting ────────────────────────────────────────────────────────────────

lint: lint-snakefmt lint-ruff lint-shellcheck lint-r lint-python-hdwgcna

lint-snakefmt:
	@echo "==> snakefmt"
	snakefmt --check workflows/smk_r/Snakefile workflows/smk_py/Snakefile 2>&1 || true

lint-ruff:
	@echo "==> ruff"
	ruff check bin/ wgcnax/ tests/ 2>&1

lint-shellcheck:
	@echo "==> shellcheck"
	find ci/ containers/ -name "*.sh" -exec shellcheck {} \; 2>&1 || true

lint-r:
	@echo "==> lintr"
	Rscript -e "lintr::lint_dir('workflows/smk_r/scripts', linters = lintr::default_linters())" 2>&1 || true

lint-python-hdwgcna:
	@echo "==> checking no hdWGCNA/ProjectModules imports"
	! grep -r "hdWGCNA\|ProjectModules" bin/ wgcnax/ 2>&1 || (echo "FAIL: hdWGCNA references found"; exit 1)

# ─── Tests ──────────────────────────────────────────────────────────────────

test: test-unit test-schema

test-unit:
	@echo "==> pytest unit tests"
	pytest tests/unit/ -v --tb=short 2>&1

test-schema:
	@echo "==> samplesheet schema validation"
	python3 tests/validate_schema.py 2>&1

# ─── Fixtures ───────────────────────────────────────────────────────────────

fixtures:
	@echo "==> generating synthetic fixture"
	python3 tests/fixtures/make_fixture.py --seed 42 --out $(FIXTURE_DIR)

# ─── Pipeline runs ──────────────────────────────────────────────────────────

run-fixture: run-fixture-smk-r run-fixture-smk-py run-fixture-nf-py

run-fixture-smk-r: fixtures
	@echo "==> Snakemake-R pipeline on fixture"
	snakemake -s workflows/smk_r/Snakefile \
		--config samplesheet=$(FIXTURE_DIR)/samplesheet.csv tx2gene=$(FIXTURE_DIR)/tx2gene.tsv \
		--configfile $(SMK_R_CONFIG) \
		$(APPTAINER_ARGS) \
		--cores $(SNAKEMAKE_CORES) \
		--directory $(RESULTS_DIR)/smk_r 2>&1

run-fixture-smk-py: fixtures
	@echo "==> Snakemake-Python pipeline on fixture"
	snakemake -s workflows/smk_py/Snakefile \
		--config samplesheet=$(FIXTURE_DIR)/samplesheet.csv tx2gene=$(FIXTURE_DIR)/tx2gene.tsv \
		--configfile $(SMK_PY_CONFIG) \
		$(APPTAINER_ARGS) \
		--cores $(SNAKEMAKE_CORES) \
		--directory $(RESULTS_DIR)/smk_py 2>&1

run-fixture-nf-py: fixtures
	@echo "==> Nextflow-Python pipeline on fixture"
	nextflow run workflows/nf_py/main.nf \
		-profile test,docker \
		--samplesheet $(FIXTURE_DIR)/samplesheet.csv \
		--tx2gene $(FIXTURE_DIR)/tx2gene.tsv \
		--outdir $(RESULTS_DIR)/nf_py 2>&1

cross-validate:
	@echo "==> cross-validate smk_r vs smk_py"
	pytest tests/cross_validate.py -v --tb=short 2>&1

# ─── Containers ─────────────────────────────────────────────────────────────

build-containers:
	@echo "==> building R container"
	docker build -f containers/Dockerfile.r -t wgcnax/r:0.1 containers/ 2>&1
	@echo "==> building Python container"
	docker build -f containers/Dockerfile.py -t wgcnax/py:0.1 containers/ 2>&1
	@echo "==> recording digests"
	python3 containers/record_digests.py 2>&1

# ─── Documentation ──────────────────────────────────────────────────────────

docs:
	@echo "==> building docs"
	mkdocs build 2>&1

docs-serve:
	mkdocs serve 2>&1

# ─── Cleanup ────────────────────────────────────────────────────────────────

clean:
	rm -rf $(RESULTS_DIR)/ $(FIXTURE_DIR)/ .snakemake/ work/ .nextflow/
