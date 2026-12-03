"""Quicklook survey for transit duration variations."""

import os

THREAD_VARIABLES = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "NUMEXPR_MAX_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMBA_NUM_THREADS",
)

# One thread per process, set before numpy or numba are imported. Assigned, not
# defaulted: the login environment sets OMP_NUM_THREADS=100 (see AGENTS.md).
for _variable in THREAD_VARIABLES:
    os.environ[_variable] = "1"
