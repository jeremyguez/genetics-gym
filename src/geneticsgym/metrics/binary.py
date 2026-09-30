"""Enrichment at an operating point and the head-to-head test on it."""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy.stats import fisher_exact

Z95 = 1.959963984540054


@dataclass(frozen=True)
class Contingency:
    tp: float
    fp: float
    fn: float
    tn: float

    @property
    def n_pos(self) -> float:
        return self.tp + self.fn

    @property
    def n_neg(self) -> float:
        return self.fp + self.tn


def contingency(y: np.ndarray, selected: np.ndarray) -> Contingency:
    y = np.asarray(y, dtype=bool)
    sel = np.asarray(selected, dtype=bool)
    tp = float(np.count_nonzero(sel & y))
    fp = float(np.count_nonzero(sel & ~y))
    n_pos = float(np.count_nonzero(y))
    n_neg = float(y.size) - n_pos
    return Contingency(tp=tp, fp=fp, fn=n_pos - tp, tn=n_neg - fp)


def enrichment_value(c: Contingency) -> float:
    """Positive likelihood ratio (TP / n_pos) / (FP / n_neg)."""
    if c.n_pos <= 0 or c.n_neg <= 0 or c.fp <= 0:
        return math.nan
    return (c.tp / c.n_pos) / (c.fp / c.n_neg)


def _lr_ci_cells(tp: float, fp: float, fn: float, tn: float) -> tuple[float, float]:
    pos, neg = tp + fn, fp + tn
    if tp <= 0 or fp <= 0 or pos <= 0 or neg <= 0:
        return math.nan, math.nan
    var = (1.0 / tp - 1.0 / pos) + (1.0 / fp - 1.0 / neg)
    if var < 0:
        return math.nan, math.nan
    lr = (tp / pos) / (fp / neg)
    se = math.sqrt(var)
    return math.exp(math.log(lr) - Z95 * se), math.exp(math.log(lr) + Z95 * se)


def enrichment_ci(c: Contingency) -> tuple[float, float]:
    """Analytic 95% CI on log LR+, with the Haldane-Anscombe correction as fallback."""
    lo, hi = _lr_ci_cells(c.tp, c.fp, c.fn, c.tn)
    if math.isnan(lo):
        lo, hi = _lr_ci_cells(c.tp + 0.5, c.fp + 0.5, c.fn + 0.5, c.tn + 0.5)
    return lo, hi


def rate_ratio(c: Contingency, n_cases: float, n_controls: float) -> tuple[float, float, float]:
    """(TP / case individuals) / (FP / control individuals) with a Wald CI on log RR (SE = sqrt(1/TP + 1/FP))."""
    if c.tp <= 0 or c.fp <= 0 or n_cases <= 0 or n_controls <= 0:
        return math.nan, math.nan, math.nan
    rr = (c.tp / n_cases) / (c.fp / n_controls)
    se = math.sqrt(1.0 / c.tp + 1.0 / c.fp)
    return rr, math.exp(math.log(rr) - Z95 * se), math.exp(math.log(rr) + Z95 * se)


def enrichment_p(c: Contingency) -> float:
    """One-sided Fisher test that the selected set is enriched for positives."""
    if (c.tp + c.fp) <= 0 or (c.fn + c.tn) <= 0:
        return math.nan
    _, p = fisher_exact([[int(c.tp), int(c.fp)], [int(c.fn), int(c.tn)]], alternative="greater")
    return float(p)


def h2h_fisher(a: Contingency, b: Contingency) -> tuple[float, float]:
    """One-sided p-values (a wins, b wins) on the 2x2 [[TP_a, TP_b], [FP_a, FP_b]].

    On a shared variant set, LR+_a > LR+_b iff TP_a * FP_b > TP_b * FP_a, so the
    odds direction of this table is the enrichment comparison.
    """
    tpa, tpb, fpa, fpb = int(a.tp), int(b.tp), int(a.fp), int(b.fp)
    if tpa + fpa == 0 or tpb + fpb == 0:
        return math.nan, math.nan
    table = [[tpa, tpb], [fpa, fpb]]
    _, p_a = fisher_exact(table, alternative="greater")
    _, p_b = fisher_exact(table, alternative="less")
    return float(p_a), float(p_b)
