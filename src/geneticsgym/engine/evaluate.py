"""One metric for one method on one set of rows."""

from __future__ import annotations

import math

import numpy as np

from geneticsgym.metrics import binary, curves
from geneticsgym.metrics.depletion import depletion_ci, topq_weights
from geneticsgym.metrics.spec import Metric


def empty_row() -> dict:
    return {"value": math.nan, "ci_low": math.nan, "ci_high": math.nan, "p_value": math.nan}


def evaluate(metric: Metric, y: np.ndarray, s: np.ndarray, cutoff: float | None = None,
             gene: np.ndarray | None = None, obs: np.ndarray | None = None, exp: np.ndarray | None = None,
             n_boot: int = curves.DEFAULT_BOOT, ci: bool = True) -> dict:
    """``y`` are labels (binary), values (continuous) or None for count benchmarks.

    ``s`` must already be restricted to the evaluated rows (no NaN).
    """
    out = empty_row()
    if metric.is_custom:
        return _custom(metric, y, s, cutoff, n_boot if ci else 0)
    name = metric.name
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
        elif name == "auroc":
            v, lo, hi = curves.auroc(yb, s)
            out.update(value=v, ci_low=lo if ci else math.nan, ci_high=hi if ci else math.nan)
        elif name in ("auprc", "pauc"):
            v, lo, hi = curves.curve_metric_ci(yb, s, name, metric.param or 0.05, n_boot=n_boot if ci else 0)
            out.update(value=v, ci_low=lo, ci_high=hi)
            if name == "auprc":
                out["baseline"] = out["n_pos"] / out["n"]
        return out
    if metric.kind == "continuous":
        v, lo, hi = curves.spearman_ci(np.asarray(y, dtype=float), s)
        out.update(value=v, ci_low=lo, ci_high=hi, n=int(len(s)))
        return out
    if metric.kind == "counts":
        q = metric.param or 0.95
        w = topq_weights(s, q, gene if name == "depletion_wg" else None)
        rho = float(obs.sum() / exp.sum())
        d, lo, hi = depletion_ci(w, obs, exp, rho, gene)
        out.update(value=d, ci_low=lo, ci_high=hi, n=int(len(s)), selected=float(w.sum()), rho=rho)
        return out
    raise ValueError(metric.kind)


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
