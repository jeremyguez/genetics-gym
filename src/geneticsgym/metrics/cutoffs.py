"""Genome-wide top-q operating points.

A method selects a variant when its score is at or above the method's
genome-wide cutoff: the k-th largest non-null value, ``k = ceil((1 - q) * n)``,
over every (variant, gene) row the method scores. Heavily tied scores (SIFT,
PolyPhen-2) therefore select their whole boundary tie group. Values are computed
in float32 so that stored and recomputed cutoffs compare bit-identically.
"""

from __future__ import annotations

import math

import numpy as np

#: Quantiles stored in the data bundles and in user-method caches.
CUTOFF_GRID: tuple[float, ...] = (0.5, 0.75, 0.8, 0.85, 0.9, 0.95, 0.975, 0.99, 0.995, 0.999)


def cutoffs_from_values(values: np.ndarray, quantiles: list[float] | tuple[float, ...]) -> dict[float, float]:
    """Map each quantile ``q`` to the k-th largest finite value."""
    v = np.asarray(values, dtype=np.float32)
    v = v[np.isfinite(v)]
    n = int(v.size)
    qs = [float(q) for q in quantiles]
    if n == 0:
        return {q: math.inf for q in qs}
    idx = [max(0, min(n - 1, n - max(1, min(n, math.ceil((1.0 - q) * n))))) for q in qs]
    part = np.partition(v, sorted(set(idx)))
    return {q: float(part[i]) for q, i in zip(qs, idx)}
