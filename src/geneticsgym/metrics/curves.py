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
    per-group counts, so every replicate is an O(n) counting pass.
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
        self.row_group = np.empty_like(self.group)
        self.row_group[order] = self.group
        self.row_y = np.asarray(y, dtype=bool)

    def curve_idx(self, idx: np.ndarray) -> tuple[np.ndarray, np.ndarray, float, float]:
        """``curve`` for the resample drawing rows ``idx`` (with replacement)."""
        g = self.row_group[idx]
        pos = np.bincount(g[self.row_y[idx]], minlength=self.n_groups).astype(np.float64)
        tot = np.bincount(g, minlength=self.n_groups).astype(np.float64)
        tp, fp = np.cumsum(pos), np.cumsum(tot - pos)
        return tp, fp, float(tp[-1]) if tp.size else 0.0, float(fp[-1]) if fp.size else 0.0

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
    f0, f1, t0, t1 = fpr[:-1], fpr[1:], tpr[:-1], tpr[1:]
    keep = f0 < x
    f0, f1, t0, t1 = f0[keep], f1[keep], t0[keep], t1[keep]
    cut = f1 > x
    with np.errstate(divide="ignore", invalid="ignore"):
        t1 = np.where(cut, t0 + (t1 - t0) * (x - f0) / (f1 - f0), t1)
    f1 = np.where(cut, x, f1)
    raw = float(((f1 - f0) * (t0 + t1) / 2.0).sum())
    lo, hi = x * x / 2.0, x
    return 0.5 * (1.0 + (raw - lo) / (hi - lo))


def _spearman_from_curve(tp: np.ndarray, fp: np.ndarray, P: float, N: float) -> float:
    """Spearman rho between a binary label and the score (mid-ranks), from the tie-group curve."""
    W = P + N
    if P <= 0 or N <= 0:
        return math.nan
    pc = np.diff(np.concatenate(([0.0], tp)))
    nc = np.diff(np.concatenate(([0.0], fp)))
    wg = pc + nc
    above = np.cumsum(wg) - wg
    m = (W + 1) / 2.0
    dr = (W - above - (wg - 1) / 2.0) - m
    dpos, dneg = N + (P + 1) / 2.0 - m, (N + 1) / 2.0 - m
    cov = float((dr * (pc * dpos + nc * dneg)).sum())
    var_s = float((wg * dr * dr).sum())
    var_y = P * dpos * dpos + N * dneg * dneg
    if var_s <= 0 or var_y <= 0:
        return math.nan
    return cov / math.sqrt(var_s * var_y)


_FROM_CURVE = {
    "auprc": lambda tp, fp, P, N, x: _ap_from_curve(tp, fp, P),
    "pauc": lambda tp, fp, P, N, x: _pauc_from_curve(tp, fp, P, N, x),
    "spearman": lambda tp, fp, P, N, x: _spearman_from_curve(tp, fp, P, N),
}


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


def _boot_indices(n: int, n_boot: int, seed: int):
    """Same draws as ``_boot_weights``, as row indices."""
    rng = np.random.default_rng(seed)
    for _ in range(n_boot):
        yield rng.integers(0, n, n)


# ------------------------------------------- analytic (influence-function) SEs
# Validated against the B=2000 bootstrap (single and paired, ClinVar and gnomAD):
# SEs agree to ~1-2% above these minority-class effective counts.
ANALYTIC_MIN_AUPRC = 100   # min(n_pos, n_neg)
ANALYTIC_MIN_PAUC = 50     # n_neg * x


def analytic_ok(which: str, n_pos: int, n_neg: int, x: float = 0.05) -> bool:
    if which == "auprc":
        return min(n_pos, n_neg) >= ANALYTIC_MIN_AUPRC
    if which == "pauc":
        return math.floor(n_neg * x) >= ANALYTIC_MIN_PAUC
    return False


def _auprc_influence(y: np.ndarray) -> np.ndarray | None:
    """Per-row dAP/dw_i for labels sorted by decreasing score (ties by row order)."""
    y = y.astype(np.float64)
    n = y.size
    D = np.arange(1, n + 1, dtype=np.float64)
    C = np.cumsum(y)
    P = float(C[-1]) if n else 0.0
    if P < 1 or P >= n:
        return None
    prec = C / D
    ap = float((y * prec).sum() / P)
    a_rev = np.cumsum((y / D)[::-1])[::-1]
    b_rev = np.cumsum((y * C / (D * D))[::-1])[::-1]
    return (y * prec + y * a_rev - b_rev) / P - (ap / P) * y


def _pauc_influence(y: np.ndarray, x: float) -> np.ndarray | None:
    """Per-row influence of the McClish pAUC over FPR in [0, x], labels sorted by decreasing score."""
    if not (0 < x < 1):
        return None
    pos = y.astype(bool)
    n_pos = int(pos.sum())
    n_neg = pos.size - n_pos
    if n_pos == 0 or n_neg == 0:
        return None
    neg = ~pos
    pos_at, neg_at = np.flatnonzero(pos), np.flatnonzero(neg)
    u = (np.cumsum(neg) - neg)[pos_at] / n_neg
    v = np.clip(x - u, 0.0, None)
    raw = float(v.mean())
    active = u < x
    if not active.any() or raw <= 0:
        return None
    const = float(u[active].sum())
    below = int(active.sum()) - np.searchsorted(pos_at[active], neg_at, side="right")
    out = np.zeros(pos.size)
    out[pos_at] = (v - raw) / n_pos
    out[neg_at] = -(below - const) / (n_pos * n_neg)
    return out * (0.5 / (x - 0.5 * x * x))


def _influence(r: RankedLabels, which: str, x: float) -> np.ndarray | None:
    """Influence of each row, in the original row order."""
    f = _auprc_influence(r.y) if which == "auprc" else _pauc_influence(r.y, x)
    if f is None:
        return None
    out = np.empty_like(f)
    out[r.order] = f
    return out


def _logit_ci(v: float, se: float) -> tuple[float, float]:
    if not (0 < v < 1) or not (se > 0):
        return math.nan, math.nan
    sl = se / (v * (1 - v))
    lg = math.log(v / (1 - v))
    return 1 / (1 + math.exp(-(lg - Z95 * sl))), 1 / (1 + math.exp(-(lg + Z95 * sl)))


def curve_metric_ci(y: np.ndarray, s: np.ndarray, which: str, x: float = 0.05,
                    n_boot: int = DEFAULT_BOOT, seed: int = BOOT_SEED,
                    analytic: bool = True) -> tuple[float, float, float]:
    """Point value and 95% CI for ``auprc`` or ``pauc``.

    The CI is the logit-normal interval from the influence-function SE when the
    class counts clear ``analytic_ok`` (and ``analytic``), else a percentile bootstrap.
    """
    r = RankedLabels(y, s)
    tp, fp, P, N = r.curve()
    fn = _FROM_CURVE[which]
    val = fn(tp, fp, P, N, x)
    if n_boot <= 0 or not math.isfinite(val):
        return val, math.nan, math.nan
    if analytic and analytic_ok(which, int(P), int(N), x):
        f = _influence(r, which, x)
        if f is None:
            return val, math.nan, math.nan
        return (val, *_logit_ci(val, math.sqrt(float(f @ f))))
    reps = np.asarray([fn(*r.curve_idx(i), x) for i in _boot_indices(len(r.y), n_boot, seed)])
    reps = reps[np.isfinite(reps)]
    if reps.size < 10:
        return val, math.nan, math.nan
    return val, float(np.quantile(reps, 0.025)), float(np.quantile(reps, 0.975))


def paired_curve_test(y: np.ndarray, a: np.ndarray, b: np.ndarray, which: str, x: float = 0.05,
                      n_boot: int = DEFAULT_BOOT, seed: int = BOOT_SEED,
                      analytic: bool = True) -> tuple[float, float, float, float]:
    """(val_a, val_b, p_a_wins, p_b_wins) for ``auprc`` / ``pauc`` / binary ``spearman``.

    AUPRC and pAUC use the paired influence-function z-test,
    Var(A - B) = sum_i (IF_A,i - IF_B,i)^2, when the class counts clear
    ``analytic_ok`` (and ``analytic``); otherwise a paired bootstrap with shared
    resamples, the p-value being the share of replicates the observed winner does not win.
    """
    y = np.asarray(y, dtype=bool)
    ra, rb = RankedLabels(y, a), RankedLabels(y, b)
    fn = _FROM_CURVE[which]
    va, vb = fn(*ra.curve(), x), fn(*rb.curve(), x)
    if not (math.isfinite(va) and math.isfinite(vb)):
        return va, vb, math.nan, math.nan
    n_pos = int(y.sum())
    if analytic and analytic_ok(which, n_pos, y.size - n_pos, x):
        fa, fb = _influence(ra, which, x), _influence(rb, which, x)
        if fa is None or fb is None:
            return va, vb, math.nan, math.nan
        d = fa - fb
        se = math.sqrt(float(d @ d))
        if not se > 0:
            return va, vb, math.nan, math.nan
        z = (va - vb) / se
        return va, vb, float(norm.sf(z)), float(norm.cdf(z))
    if n_boot <= 0:
        return va, vb, math.nan, math.nan
    d = np.asarray([fn(*ra.curve_idx(i), x) - fn(*rb.curve_idx(i), x)
                    for i in _boot_indices(y.size, n_boot, seed)])
    d = d[np.isfinite(d)]
    if d.size == 0:
        return va, vb, math.nan, math.nan
    p_a = (np.count_nonzero(d <= 0) + 1) / (d.size + 1)
    p_b = (np.count_nonzero(d >= 0) + 1) / (d.size + 1)
    return va, vb, float(p_a), float(p_b)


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
