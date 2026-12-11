VENV_BIN := .venv/bin

.DEFAULT_GOAL := help
.PHONY: help sync format format-check lint typecheck deps test build check coverage clean

help:  ## Show developer commands
	@grep -E '^[a-zA-Z_-]+:.*?## ' $(MAKEFILE_LIST) \
		| awk 'BEGIN{FS=":.*?## "}{printf "  \033[36m%-14s\033[0m %s\n", $$1, $$2}'

sync:  ## Synchronize the locked development environment
	uv sync --group dev

format:  ## Format and autofix source and tests
	$(VENV_BIN)/ruff format src tests
	$(VENV_BIN)/ruff check --fix src tests

format-check:  ## Check formatting without changing files
	$(VENV_BIN)/ruff format --check src tests

lint:  ## Run Ruff lint checks
	$(VENV_BIN)/ruff check src tests

typecheck:  ## Run standard Pyright in strict mode
	$(VENV_BIN)/pyright

deps:  ## Validate dependency declarations
	$(VENV_BIN)/deptry .

test:  ## Run tests with branch coverage
	$(VENV_BIN)/pytest --cov --cov-branch

build:  ## Build and validate source and wheel distributions
	uv build
	$(VENV_BIN)/twine check dist/*

check:  ## Run every merge-blocking quality gate
	$(MAKE) format-check lint typecheck deps test build

# The check exits 1 when a level fails; the page is written regardless, so make goes on.
coverage:  ## Write docs/coverage_<level>.md, docs/coverage.tsv and the terms chart
	-$(VENV_BIN)/apb-catalog check anndata_spec_alpha --format md --output docs/coverage_required.md
	-$(VENV_BIN)/apb-catalog check anndata_spec_alpha --fail-on recommended --format md --output docs/coverage_recommended.md
	-$(VENV_BIN)/apb-catalog check anndata_spec_alpha --fail-on optional --format md --output docs/coverage_optional.md
	-$(VENV_BIN)/apb-catalog check anndata_spec_alpha --format tsv --output docs/coverage.tsv
	uv run --group plots python scripts/plot_terms.py docs/coverage.tsv src/apb_anndata_proteomics_spec/catalogue/key_locations.csv docs

clean:  ## Remove generated build and quality artifacts
	$(VENV_BIN)/python -c "import shutil; [shutil.rmtree(path, ignore_errors=True) for path in ('build', 'dist', '.pytest_cache', '.ruff_cache')]"
