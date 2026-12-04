.PHONY: help install dev clean clean-build clean-pyc clean-test clean-docs \
	lint format typecheck test coverage check docs dist
.DEFAULT_GOAL := help

PYTHON ?= python

define PRINT_HELP_PYSCRIPT
import re, sys

for line in sys.stdin:
	match = re.match(r'^([a-zA-Z_-]+):.*?## (.*)$$', line)
	if match:
		target, help = match.groups()
		print("%-20s %s" % (target, help))
endef
export PRINT_HELP_PYSCRIPT

help:
	@$(PYTHON) -c "$$PRINT_HELP_PYSCRIPT" < $(MAKEFILE_LIST)

install: ## install the package into the active environment
	$(PYTHON) -m pip install .

dev: ## install in editable mode with the development tools and pre-commit hooks
	$(PYTHON) -m pip install -e ".[dev,docs]"
	pre-commit install

clean: clean-build clean-pyc clean-test clean-docs ## remove all build, test, coverage and Python artifacts

clean-build: ## remove build artifacts
	rm -fr build/ dist/ .eggs/
	find . -name '*.egg-info' -exec rm -fr {} +
	find . -name '*.egg' -exec rm -f {} +

clean-pyc: ## remove Python file artifacts
	find . -name '*.pyc' -exec rm -f {} +
	find . -name '*.pyo' -exec rm -f {} +
	find . -name '*~' -exec rm -f {} +
	find . -name '__pycache__' -exec rm -fr {} +

clean-test: ## remove test, coverage and linter cache artifacts
	rm -fr .tox/ .coverage coverage.xml htmlcov/
	rm -fr .pytest_cache .ruff_cache .mypy_cache

clean-docs: ## remove generated Sphinx documentation
	rm -fr docs/build/

lint: ## check style with ruff and black
	ruff check chimera tests
	black --check chimera tests

format: ## fix what ruff can fix and format with black
	ruff check --fix chimera tests
	black chimera tests

typecheck: ## type check with mypy
	mypy chimera

test: ## run the tests
	$(PYTHON) -m pytest

coverage: ## run the tests and write an HTML coverage report to htmlcov/
	$(PYTHON) -m pytest --cov=chimera --cov-report=term-missing --cov-report=html

check: lint typecheck test ## run everything CI runs

docs: ## build the Sphinx HTML documentation, failing on any warning
	rm -fr docs/build/
	sphinx-build -W --keep-going -b html docs/source docs/build/html

dist: clean-build ## build the source and wheel distributions and check them
	$(PYTHON) -m build
	$(PYTHON) -m twine check dist/*
	ls -l dist
