#!/bin/sh
# Lint and test in the Quicklook environment (see README, "Running the survey").
set -e
export VIRTUAL_ENV="${QUICKLOOK_VENV:-$(cd "$(dirname "$0")/../quicklook/.venv" && pwd)}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd "$(dirname "$0")"
run="nice -n 18 uv run --no-project --active --with pytest-cov --with ruff"
$run ruff check tdvsurvey tests
$run ruff format --check tdvsurvey tests
$run python -m pytest -q -p no:cacheprovider --cov --cov-report=term-missing "$@"
