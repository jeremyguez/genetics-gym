"""Independent tasks run side by side in worker processes that read large arrays from shared memory.

Model fits and per-gene statistics do not scale across threads inside one Python process (the GIL, and a
gradient-boosted fit stops scaling at 4-8 OpenMP threads), so throughput on a many-core machine comes from
running many narrow tasks at once. Workers are started by a forkserver: a plain fork of a parent that has
already used OpenMP can deadlock. ``OMP_NUM_THREADS`` is set in each worker before any numerical library
is imported, since limits applied afterwards do not reach libraries that are not loaded yet.

Task functions must be module-level (they are pickled by reference) and read their inputs from ``ARRAYS``.
"""

from __future__ import annotations

import multiprocessing as mp
import os
import sys
from collections.abc import Callable, Iterable, Iterator
from contextlib import contextmanager
from multiprocessing import shared_memory

import numpy as np

from geneticsgym import resources

ARRAYS: dict[str, np.ndarray] = {}
PARAMS: dict = {}
TASK_THREADS = 4
MAX_TASK_THREADS = 8
_HANDLES: list[shared_memory.SharedMemory] = []


def plan(n_tasks: int, bytes_per_task: int, threads_per_task: int = TASK_THREADS) -> tuple[int, int]:
    """(workers, threads per worker) within the thread and memory budget."""
    b = resources.budget()
    workers = min(n_tasks, max(1, b.threads // threads_per_task), b.workers_for(bytes_per_task))
    threads = min(MAX_TASK_THREADS, max(threads_per_task, b.threads // max(1, workers)))
    return max(1, workers), threads


def run(fn: Callable, tasks: Iterable, arrays: dict[str, np.ndarray], bytes_per_task: int,
        params: dict | None = None, threads_per_task: int = TASK_THREADS, ordered: bool = False,
        writeback: tuple[str, ...] = ()) -> Iterator:
    """Yield ``fn(task)`` for every task (completion order unless ``ordered``).

    Arrays named in ``writeback`` are outputs: tasks write disjoint parts of them in place, and the
    shared copy is copied back into the caller's array once every task is done.
    """
    tasks = list(tasks)
    workers, threads = plan(len(tasks), bytes_per_task, threads_per_task)
    if workers <= 1:
        ARRAYS.update(arrays)
        PARAMS.update(params or {})
        PARAMS["threads"] = threads
        try:
            for t in tasks:
                yield fn(t)
        finally:
            ARRAYS.clear()
            PARAMS.clear()
        return
    blocks, spec, views = [], {}, {}
    try:
        for key, a in arrays.items():
            if key in writeback and not (a.flags.c_contiguous or a.flags.f_contiguous):
                raise ValueError(f"writeback array {key!r} must be contiguous")
            a = np.ascontiguousarray(a) if not (a.flags.c_contiguous or a.flags.f_contiguous) else a
            shm = shared_memory.SharedMemory(create=True, size=max(1, a.nbytes))
            order = "F" if a.ndim > 1 and a.flags.f_contiguous and not a.flags.c_contiguous else "C"
            view = np.ndarray(a.shape, a.dtype, buffer=shm.buf, order=order)
            if key not in writeback:
                view[...] = a
            views[key] = view
            blocks.append(shm)
            spec[key] = (shm.name, a.shape, a.dtype.str, order)
        ctx = mp.get_context("forkserver")
        ctx.set_forkserver_preload(["geneticsgym.parallel"])
        with _main_hidden():
            pool = ctx.Pool(workers, initializer=_attach, initargs=(spec, params or {}, threads))
        with pool:
            it = pool.imap(fn, tasks) if ordered else pool.imap_unordered(fn, tasks)
            yield from it
        for key in writeback:
            arrays[key][...] = views[key]
    finally:
        views.clear()
        view = None  # noqa: F841 - the shared buffers cannot be closed while a view exists
        for shm in blocks:
            shm.close()
            shm.unlink()


@contextmanager
def _main_hidden():
    """Keep workers from re-importing the caller's script, which re-runs it when it has no
    ``if __name__ == "__main__"`` guard. Task functions live in geneticsgym, so workers never need it."""
    main = sys.modules["__main__"]
    saved = {k: getattr(main, k) for k in ("__file__", "__spec__") if hasattr(main, k)}
    try:
        if "__file__" in saved:
            del main.__file__
        main.__spec__ = None
        yield
    finally:
        for k, v in saved.items():
            setattr(main, k, v)
        if "__spec__" not in saved:
            del main.__spec__


def _attach(spec: dict, params: dict, threads: int) -> None:
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS",
                "POLARS_MAX_THREADS"):
        os.environ[var] = str(threads)
    for key, (name, shape, dtype, order) in spec.items():
        shm = shared_memory.SharedMemory(name=name)
        _HANDLES.append(shm)
        ARRAYS[key] = np.ndarray(shape, np.dtype(dtype), buffer=shm.buf, order=order)
    PARAMS.update(params)
    PARAMS["threads"] = threads
