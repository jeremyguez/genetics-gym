"""Rank-based metrics: AUROC (DeLong), AUPRC, partial AUROC, Spearman, bootstrap."""

from __future__ import annotations

import math

import numpy as np
from scipy.stats import norm, rankdata, spearmanr

from geneticsgym.metrics.binary import Z95

DEFAULT_BOOT = 200
BOOT_SEED = 12345


# ----------------------------------------------------------------------- AUROC
def _delong_components(y: np.ndarray, s: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
    pos, neg = s[y], s[~y]
    m, n = pos.size, neg.size
    tz = rankdata(np.concatenate([pos, neg]))
    tx, ty = rankdata(pos), rankdata(neg)
    auc = (tz[:m].sum() / m - (m + 1) / 2.0) / n
    v01 = (tz[:m] - tx) / n
    v10 = 1.0 - (tz[m:] - ty) / m
    return float(auc), v01, v10


def auroc(y: np.ndarray, s: np.ndarray) -> tuple[float, float, float]:
    """AUROC with its 95% DeLong confidence interval."""
    y = np.asarray(y, dtype=bool)
    s = np.asarray(s, dtype=np.float64)
    m, n = int(y.sum()), int((~y).sum())
    if m < 2 or n < 2:
        return math.nan, math.nan, math.nan
    auc, v01, v10 = _delong_components(y, s)
    var = np.var(v01, ddof=1) / m + np.var(v10, ddof=1) / n
    se = math.sqrt(max(var, 0.0))
    return auc, max(0.0, auc - Z95 * se), min(1.0, auc + Z95 * se)


def delong_paired(y: np.ndarray, a: np.ndarray, b: np.ndarray) -> tuple[float, float, float, float]:
    """(auc_a, auc_b, p_a_wins, p_b_wins), one-sided paired DeLong test."""
    y = np.asarray(y, dtype=bool)
    m, n = int(y.sum()), int((~y).sum())
    if m < 2 or n < 2:
        return math.nan, math.nan, math.nan, math.nan
    auc_a, v01a, v10a = _delong_components(y, np.asarray(a, dtype=np.float64))
    auc_b, v01b, v10b = _delong_components(y, np.asarray(b, dtype=np.float64))
    c01 = np.cov(np.vstack([v01a, v01b]))
    c10 = np.cov(np.vstack([v10a, v10b]))
    sig = c01 / m + c10 / n
    var = sig[0, 0] - 2 * sig[0, 1] + sig[1, 1]
    if not var > 0:
        return auc_a, auc_b, math.nan, math.nan
    z = (auc_a - auc_b) / math.sqrt(var)
    return auc_a, auc_b, float(norm.sf(z)), float(norm.cdf(z))


# ------------------------------------------------- sorted-group representation
class RankedLabels:
    """Labels grouped by tied score, sorted by decreasing score.

    Bootstrap replicates reuse this ordering: a resample only changes the
    per-row multiplicities, so every replicate is an O(n) weighted pass.
    """

    def __init__(self, y: np.ndarray, s: np.ndarray):
        s = np.asarray(s, dtype=np.float64)
        order = np.argsort(-s, kind="stable")
        self.order = order
        ss = s[order]
        brk = np.flatnonzero(np.diff(ss) != 0) + 1
        self.group = np.zeros(ss.size, dtype=np.int64)
        self.group[brk] = 1
        self.group = np.cumsum(self.group)
        self.n_groups = int(self.group[-1]) + 1 if ss.size else 0
        self.y = np.asarray(y, dtype=bool)[order]

    def curve(self, w: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray, float, float]:
        """Cumulative (TP, FP) at each tie-group boundary, and class totals."""
        if w is None:
            wp = self.y.astype(np.float64)
            wn = (~self.y).astype(np.float64)
        else:
            w = w[self.order]
            wp = np.where(self.y, w, 0.0)
            wn = np.where(self.y, 0.0, w)
        tp = np.cumsum(np.bincount(self.group, weights=wp, minlength=self.n_groups))
        fp = np.cumsum(np.bincount(self.group, weights=wn, minlength=self.n_groups))
        return tp, fp, float(tp[-1]) if tp.size else 0.0, float(fp[-1]) if fp.size else 0.0


def _ap_from_curve(tp: np.ndarray, fp: np.ndarray, P: float) -> float:
    if P <= 0:
        return math.nan
    dtp = np.diff(np.concatenate(([0.0], tp)))
    prec = np.divide(tp, tp + fp, out=np.zeros_like(tp), where=(tp + fp) > 0)
    return float((dtp * prec).sum() / P)


def _pauc_from_curve(tp: np.ndarray, fp: np.ndarray, P: float, N: float, x: float) -> float:
    """McClish-standardised partial AUROC over FPR in [0, x]."""
    if P <= 0 or N <= 0 or not (0 < x <= 1):
        return math.nan
    tpr = np.concatenate(([0.0], tp / P))
    fpr = np.concatenate(([0.0], fp / N))
    raw = 0.0
    for i in range(1, fpr.size):
        f0, f1 = fpr[i - 1], fpr[i]
        if f0 >= x:
            break
        t0, t1 = tpr[i - 1], tpr[i]
        if f1 > x:
            t1 = t0 + (t1 - t0) * (x - f0) / (f1 - f0)
            f1 = x
        raw += (f1 - f0) * (t0 + t1) / 2.0
    lo, hi = x * x / 2.0, x
    return 0.5 * (1.0 + (raw - lo) / (hi - lo))


def auprc_value(y: np.ndarray, s: np.ndarray) -> float:
    r = RankedLabels(y, s)
    tp, fp, P, _ = r.curve()
    return _ap_from_curve(tp, fp, P)


def pauc_value(y: np.ndarray, s: np.ndarray, x: float = 0.05) -> float:
    r = RankedLabels(y, s)
    tp, fp, P, N = r.curve()
    return _pauc_from_curve(tp, fp, P, N, x)


def _boot_weights(n: int, n_boot: int, seed: int):
    rng = np.random.default_rng(seed)
    for _ in range(n_boot):
        yield np.bincount(rng.integers(0, n, n), minlength=n).astype(np.float64)


def curve_metric_ci(y: np.ndarray, s: np.ndarray, which: str, x: float = 0.05,
                    n_boot: int = DEFAULT_BOOT, seed: int = BOOT_SEED) -> tuple[float, float, float]:
    """Point value and percentile-bootstrap 95% CI for ``auprc`` or ``pauc``."""
    r = RankedLabels(y, s)
    tp, fp, P, N = r.curve()
    fn = (lambda t, f, p, q: _ap_from_curve(t, f, p)) if which == "auprc" else \
        (lambda t, f, p, q: _pauc_from_curve(t, f, p, q, x))
    val = fn(tp, fp, P, N)
    if n_boot <= 0:
        return val, math.nan, math.nan
    reps = []
    for w in _boot_weights(len(r.y), n_boot, seed):
        reps.append(fn(*r.curve(w)))
    reps = np.asarray(reps)
    reps = reps[np.isfinite(reps)]
    if reps.size < 10:
        return val, math.nan, math.nan
    return val, float(np.quantile(reps, 0.025)), float(np.quantile(reps, 0.975))


def paired_boot_test(y: np.ndarray, a: np.ndarray, b: np.ndarray, stat, n_boot: int = DEFAULT_BOOT,
                     seed: int = BOOT_SEED) -> tuple[float, float, float, float]:
    """Paired bootstrap of ``stat(y, s, w)`` differences: (val_a, val_b, p_a_wins, p_b_wins).

    ``stat`` receives the labels, the scores and bootstrap multiplicities (or
    None for the point estimate). A p-value is the share of replicates in which
    the observed winner does not win, with the usual +1 correction.
    """
    va, vb = stat(y, a, None), stat(y, b, None)
    if not (math.isfinite(va) and math.isfinite(vb)):
        return va, vb, math.nan, math.nan
    diffs = []
    for w in _boot_weights(len(y), n_boot, seed):
        diffs.append(stat(y, a, w) - stat(y, b, w))
    d = np.asarray(diffs)
    d = d[np.isfinite(d)]
    if d.size == 0:
        return va, vb, math.nan, math.nan
    p_a = (np.count_nonzero(d <= 0) + 1) / (d.size + 1)
    p_b = (np.count_nonzero(d >= 0) + 1) / (d.size + 1)
    return va, vb, float(p_a), float(p_b)


def ranked_stat(which: str, x: float = 0.05):
    """A ``stat(y, s, w)`` callable for ``paired_boot_test`` on AUPRC / pAUC."""
    cache: dict[int, RankedLabels] = {}

    def _stat(y, s, w):
        key = id(s)
        r = cache.get(key)
        if r is None:
            r = cache[key] = RankedLabels(y, s)
        tp, fp, P, N = r.curve(w)
        return _ap_from_curve(tp, fp, P) if which == "auprc" else _pauc_from_curve(tp, fp, P, N, x)

    return _stat


# -------------------------------------------------------------------- Spearman
def spearman_ci(v: np.ndarray, s: np.ndarray) -> tuple[float, float, float]:
    """Spearman rho with a Fisher-z 95% CI (Bonett-Wright variance)."""
    n = int(np.isfinite(v).sum())
    if n < 4:
        return math.nan, math.nan, math.nan
    rho = float(spearmanr(v, s).statistic)
    if not math.isfinite(rho) or abs(rho) >= 1:
        return rho, math.nan, math.nan
    se = math.sqrt((1 + rho * rho / 2) / (n - 3))
    z = math.atanh(rho)
    return rho, math.tanh(z - Z95 * se), math.tanh(z + Z95 * se)
