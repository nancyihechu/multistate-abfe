PYTHON ?= python
FIGDIR := results/figures

.DEFAULT_GOAL := help

.PHONY: help
help:  ## Show this help
	@grep -hE '^[a-zA-Z_-]+:.*?## ' $(MAKEFILE_LIST) \
		| awk 'BEGIN{FS=":.*?## "}{printf "  \033[36m%-14s\033[0m %s\n", $$1, $$2}'

.PHONY: test
test:  ## Run the test suite and docstring examples (no GROMACS, no cluster, ~1 s)
	$(PYTHON) -m pytest tests/ -q
	$(PYTHON) -m pytest --doctest-modules analysis/ -q

.PHONY: lint
lint:  ## Static checks
	$(PYTHON) -m ruff check analysis setup run tests
	$(PYTHON) -m ruff format --check analysis setup run tests

.PHONY: figures
figures: $(FIGDIR)  ## Regenerate every figure whose data is bundled (seconds; per-window figs need cluster CSVs)
	$(PYTHON) -m analysis.figures --all --outdir $(FIGDIR)
	mkdir -p docs/img && cp $(FIGDIR)/fig*.png docs/img/

$(FIGDIR):
	mkdir -p $(FIGDIR)

.PHONY: decoupling-gif
decoupling-gif:  ## Assemble docs/img/decoupling_T4.gif from cluster-rendered frames: make decoupling-gif RENDER_DIR=...
	@test -n "$(RENDER_DIR)" || (echo "set RENDER_DIR to the run/decoupling_frames.py output dir"; exit 1)
	$(PYTHON) -m analysis.decoupling_gif $(RENDER_DIR) --out docs/img/decoupling_T4.gif

.PHONY: notebook
notebook:  ## Execute the walkthrough notebook end to end (also a test of the public API)
	$(PYTHON) -m nbconvert --to notebook --execute --inplace \
		notebooks/01_multistate_walkthrough.ipynb

.PHONY: clean
clean:  ## Remove generated figures and caches
	rm -rf $(FIGDIR) .pytest_cache **/__pycache__
