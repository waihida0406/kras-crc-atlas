.PHONY: help install demo validate fetch analyse poster test lint clean

help:
	@echo "install   install the package and dev dependencies"
	@echo "demo      run the whole pipeline on simulated data (no network)"
	@echo "validate  check the configured cBioPortal studies still exist"
	@echo "fetch     download and cache cohort payloads"
	@echo "analyse   run the analysis from cache or the live API"
	@echo "poster    build the one-page graphical abstract from results/"
	@echo "test      run the test suite"
	@echo "lint      run ruff"
	@echo "clean     remove generated results and caches"

install:
	pip install -r requirements-dev.txt && pip install -e .

demo:
	krascrc demo --n 480

validate:
	krascrc validate

fetch:
	krascrc fetch

analyse:
	krascrc analyse

poster:
	krascrc poster

test:
	pytest -q

lint:
	ruff check src tests

clean:
	rm -rf results/figures/*.png results/figures/*.pdf results/tables/*.csv \
	       results/tables/*.json results/LIMITATIONS.md \
	       data/raw/* data/interim/* data/processed/* \
	       .pytest_cache .coverage
	find . -name __pycache__ -type d -exec rm -rf {} + 2>/dev/null || true
