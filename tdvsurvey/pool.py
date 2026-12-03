"""Worker pool that respects the shared-server limits in AGENTS.md."""

import os
from collections.abc import Callable, Iterable
from concurrent.futures import ProcessPoolExecutor
from importlib.util import find_spec
from multiprocessing import get_context

# 30 per AGENTS.md; SURVEY_MAX_CORES raises it for one run on an idle server.
MAX_WORKERS = int(os.environ.get("SURVEY_MAX_CORES", "30"))
NICENESS = 18


def lower_priority() -> None:
    """Raise this process's niceness to ``NICENESS`` (never lowers it)."""
    os.nice(max(NICENESS - os.nice(0), 0))


def start_worker() -> None:
    """Low priority and one torch thread; the environment covers the rest."""
    lower_priority()
    if find_spec("torch"):
        import torch

        torch.set_num_threads(1)


def ceiling(workers: int) -> int:
    """No more workers than ``MAX_WORKERS`` or than the CPUs this job is pinned to."""
    return max(1, min(workers, MAX_WORKERS, len(os.sched_getaffinity(0))))


def run_all(function: Callable, jobs: Iterable, workers: int) -> list:
    """``function(job)`` for every job, in order, on capped, niced processes."""
    jobs = list(jobs)
    workers = min(ceiling(workers), len(jobs) or 1)
    if workers == 1:
        return [function(job) for job in jobs]
    with ProcessPoolExecutor(
        workers, mp_context=get_context("spawn"), initializer=start_worker
    ) as executor:
        return list(executor.map(function, jobs))
