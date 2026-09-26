"""Example custom statistics for ``--metrics my_stats.py:<function>``.

A statistic receives the scores and labels of the evaluated variants (numpy
arrays, higher score = more deleterious) and returns one number.
"""

import numpy as np


def precision_top1pct(score: np.ndarray, label: np.ndarray) -> float:
    """Share of positives among the 1% highest-scored evaluated variants."""
    label = np.asarray(label, dtype=bool)
    cutoff = np.quantile(score, 0.99)
    return float(label[score >= cutoff].mean())


def mean_score_gap(score: np.ndarray, label: np.ndarray) -> float:
    """Difference of mean percentile rank between positives and negatives."""
    label = np.asarray(label, dtype=bool)
    ranks = np.argsort(np.argsort(score)) / (score.size - 1)
    return float(ranks[label].mean() - ranks[~label].mean())
