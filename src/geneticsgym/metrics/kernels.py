"""Compiled sort kernels (numba, optional): the same permutations as their numpy counterparts, faster.

``gene_lexsort(values, gene)`` equals ``np.lexsort((values, gene))`` for non-negative gene codes and finite
values: a stable counting sort on the gene, then a stable sort of each gene's values, so rows with equal
(gene, value) keep their input order exactly as in ``np.lexsort``. Without numba, numpy is used. numba is
imported on first use, after the run budget has set its thread count.
"""

from __future__ import annotations

import numpy as np

MIN_ROWS = 100_000
_KERNEL: list = []


def _compile():
    try:
        from numba import njit
    except ImportError:  # pragma: no cover - numba is an optional dependency
        return None

    @njit(nogil=True, cache=True)
    def gene_lexsort_kernel(v, g):  # pragma: no cover - compiled
        n = v.size
        ng = 0
        for i in range(n):
            if g[i] + 1 > ng:
                ng = g[i] + 1
        pos = np.zeros(ng + 1, np.int64)
        for i in range(n):
            pos[g[i] + 1] += 1
        for k in range(ng):
            pos[k + 1] += pos[k]
        starts = pos.copy()
        order = np.empty(n, np.int64)
        for i in range(n):
            order[pos[g[i]]] = i
            pos[g[i]] += 1
        for k in range(ng):
            a, b = starts[k], starts[k + 1]
            if b - a > 1:
                idx = order[a:b].copy()
                sub = np.argsort(v[idx], kind="mergesort")
                for j in range(b - a):
                    order[a + j] = idx[sub[j]]
        return order

    return gene_lexsort_kernel


def _gene_lexsort():
    if not _KERNEL:
        _KERNEL.append(_compile())
    return _KERNEL[0]


def gene_lexsort(values: np.ndarray, gene: np.ndarray) -> np.ndarray:
    """``np.lexsort((values, gene))``: rows ordered by gene, then by value, ties in input order."""
    kernel = _gene_lexsort() if values.size >= MIN_ROWS else None
    if kernel is None:
        return np.lexsort((values, gene))
    return kernel(np.ascontiguousarray(values, dtype=np.float64), np.ascontiguousarray(gene, dtype=np.int64))
