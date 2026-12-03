"""Paired bootstrap of genes of all_pairs.py, importable without running all_pairs.py."""

import math

import numpy as np
from scipy.stats import norm

N_BOOT = 10_000


def gene_boot(gene, y, ta, tb, seed=0):
    """Enrichments of the top sets ta and tb, two-sided bootstrap P of log(E_a / E_b), normal-approximation P from the
    bootstrap SE, z, and 95% CI of E_a / E_b."""
    ng = int(gene.max()) + 1

    def per_gene(x):
        return np.bincount(gene, x.astype(float), ng)

    P, N = per_gene(y), per_gene(~y)
    TPa, FPa, TPb, FPb = per_gene(ta & y), per_gene(ta & ~y), per_gene(tb & y), per_gene(tb & ~y)

    def enr(tp, fp, p, n):
        return (tp / p) / (fp / n)

    ea, eb = enr(TPa.sum(), FPa.sum(), P.sum(), N.sum()), enr(TPb.sum(), FPb.sum(), P.sum(), N.sum())
    rng = np.random.default_rng(seed)
    d = np.empty(N_BOOT)
    with np.errstate(divide="ignore", invalid="ignore"):
        for i in range(N_BOOT):
            w = np.bincount(rng.integers(0, ng, ng), minlength=ng)
            p, n = (w * P).sum(), (w * N).sum()
            d[i] = (np.log(enr((w * TPa).sum(), (w * FPa).sum(), p, n))
                    - np.log(enr((w * TPb).sum(), (w * FPb).sum(), p, n)))
    d = d[np.isfinite(d)]
    p = min(1.0, 2 * min((d <= 0).mean(), (d >= 0).mean()))
    lo, hi = np.exp(np.quantile(d, [0.025, 0.975]))
    z = math.log(ea / eb) / d.std(ddof=1) if ea > 0 and eb > 0 else math.nan
    return ea, eb, p, float(2 * norm.sf(abs(z))), z, lo, hi
