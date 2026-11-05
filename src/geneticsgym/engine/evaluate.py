"""One metric for one method on one set of rows."""

from __future__ import annotations

import math

import numpy as np

from geneticsgym.metrics import binary, curves
from geneticsgym.metrics.depletion import WITHIN_GENE, as_metric, depletion_ci, in_top_percentile, topq_weights
from geneticsgym.metrics.spec import Metric

MIN_GROUP_ROWS = 3


def empty_row() -> dict:
    return {"value": math.nan, "ci_low": math.nan, "ci_high": math.nan, "p_value": math.nan}


def evaluate(metric: Metric, y: np.ndarray, s: np.ndarray, cutoff: float | None = None,
             gene: np.ndarray | None = None, obs: np.ndarray | None = None, exp: np.ndarray | None = None,
             n_boot: int = curves.DEFAULT_BOOT, ci: bool = True, group: np.ndarray | None = None,
             totals: tuple[float | None, float | None] | None = None, wpct: np.ndarray | None = None,
             analytic: bool = True) -> dict:
    """``y`` are labels (binary), values (continuous) or None for count benchmarks.

    ``s`` must already be restricted to the evaluated rows (no NaN). ``group`` defines the
    groups of ``spearman_macro`` (default: ``gene``); ``totals`` are the numbers of case and
    control individuals used by ``rate_ratio``; ``wpct`` the within-gene percentiles used by
    ``enrichment_wg``. ``analytic`` allows influence-function CIs for AUPRC / pAUC
    when the class counts are large enough (see ``curves.analytic_ok``).
    """
    out = empty_row()
    if metric.is_custom:
        return _custom(metric, y, s, cutoff, n_boot if ci else 0)
    name = metric.name
    if name == "spearman":
        v, lo, hi = curves.spearman_ci(np.asarray(y, dtype=float), s)
        out.update(value=v, ci_low=lo, ci_high=hi, n=int(len(s)))
        return out
    if name == "spearman_macro":
        return _spearman_macro(np.asarray(y, dtype=float), s, group if group is not None else gene)
    if metric.kind == "binary":
        yb = np.asarray(y, dtype=bool)
        out.update(n=int(yb.size), n_pos=int(yb.sum()), n_neg=int((~yb).sum()))
        if out["n_pos"] == 0 or out["n_neg"] == 0:
            return out
        if name == "enrichment":
            c = binary.contingency(yb, s >= cutoff)
            lo, hi = binary.enrichment_ci(c)
            out.update(value=binary.enrichment_value(c), ci_low=lo, ci_high=hi, p_value=binary.enrichment_p(c),
                       tp=int(c.tp), fp=int(c.fp), tpr=c.tp / c.n_pos, fpr=c.fp / c.n_neg, cutoff=cutoff)
        elif name == "enrichment_wg":
            q = metric.param or 0.95
            c = binary.contingency(yb, in_top_percentile(wpct, q))
            lo, hi = binary.enrichment_ci(c)
            out.update(value=binary.enrichment_value(c), ci_low=lo, ci_high=hi, p_value=binary.enrichment_p(c),
                       tp=int(c.tp), fp=int(c.fp), tpr=c.tp / c.n_pos, fpr=c.fp / c.n_neg)
        elif name == "rate_ratio":
            c = binary.contingency(yb, s >= cutoff)
            n_cases, n_controls = totals or (None, None)
            out.update(tp=int(c.tp), fp=int(c.fp), cutoff=cutoff)
            if n_cases and n_controls:
                v, lo, hi = binary.rate_ratio(c, float(n_cases), float(n_controls))
                out.update(value=v, ci_low=lo, ci_high=hi, n_cases=n_cases, n_controls=n_controls)
        elif name == "auroc":
            v, lo, hi = curves.auroc(yb, s)
            out.update(value=v, ci_low=lo if ci else math.nan, ci_high=hi if ci else math.nan)
        elif name in ("auprc", "pauc"):
            v, lo, hi = curves.curve_metric_ci(yb, s, name, metric.param or 0.05, n_boot=n_boot if ci else 0,
                                              analytic=analytic)
            out.update(value=v, ci_low=lo, ci_high=hi)
            if name == "auprc":
                out["baseline"] = out["n_pos"] / out["n"]
        return out
    if metric.kind == "counts":
        q = metric.param or 0.95
        w = topq_weights(s, q, gene if name in WITHIN_GENE else None)
        rho = float(obs.sum() / exp.sum())
        d, lo, hi = as_metric(name, *depletion_ci(w, obs, exp, rho, gene))
        out.update(value=d, ci_low=lo, ci_high=hi, n=int(len(s)), selected=float(w.sum()), rho=rho)
        return out
    raise ValueError(metric.kind)


def spearman_by_group(y: np.ndarray, s: np.ndarray, group: np.ndarray) -> np.ndarray:
    """|Spearman rho| of each group with at least MIN_GROUP_ROWS rows and no constant side (NaN otherwise),
    in group order: average ranks within each group, one pass over all groups."""
    from geneticsgym.analyses.explain import _midranks

    ok = np.isfinite(y) & np.isfinite(s) & (group >= 0)
    y, s, g = np.asarray(y, dtype=np.float64)[ok], np.asarray(s, dtype=np.float64)[ok], np.asarray(group)[ok]
    if g.size == 0:
        return np.empty(0)
    _, g = np.unique(g, return_inverse=True)
    n = np.bincount(g).astype(np.float64)
    centre = ((n + 1) / 2)[g]
    ry, rs = _midranks(y, g) - centre, _midranks(s, g) - centre
    syy, sss, sys_ = np.bincount(g, ry * ry), np.bincount(g, rs * rs), np.bincount(g, ry * rs)
    keep = n >= MIN_GROUP_ROWS
    den = np.sqrt(syy[keep] * sss[keep])
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(den > 0, np.abs(sys_[keep]) / den, np.nan)


def _spearman_macro(y: np.ndarray, s: np.ndarray, group: np.ndarray | None) -> dict:
    out = empty_row()
    if group is None:
        return out
    r = spearman_by_group(y, s, np.asarray(group))
    r = r[np.isfinite(r)]
    out.update(n=int(len(s)), n_groups=int(r.size))
    if r.size:
        from scipy.stats import t as student_t

        m = float(r.mean())
        out["value"] = m
        if r.size > 1:
            # between-group interval of the mean of k values in [0, 1]: m +/- t_{k-1} * SEM, clamped
            half = float(student_t.ppf(0.975, df=r.size - 1)) * float(r.std(ddof=1) / math.sqrt(r.size))
            out.update(ci_low=max(0.0, m - half), ci_high=min(1.0, m + half))
    return out


def _custom(metric: Metric, y, s, cutoff, n_boot: int) -> dict:
    out = empty_row()
    f = metric.func
    call = (lambda yy, ss: f(ss, yy, cutoff)) if metric.needs_cutoffs else (lambda yy, ss: f(ss, yy))
    out["value"] = float(call(y, s))
    out["n"] = int(len(s))
    if n_boot > 0:
        rng = np.random.default_rng(curves.BOOT_SEED)
        reps = []
        for _ in range(n_boot):
            i = rng.integers(0, len(s), len(s))
            try:
                reps.append(float(call(y[i], s[i])))
            except Exception:
                continue
        reps = np.asarray([r for r in reps if math.isfinite(r)])
        if reps.size >= 10:
            out["ci_low"], out["ci_high"] = float(np.quantile(reps, 0.025)), float(np.quantile(reps, 0.975))
    return out
