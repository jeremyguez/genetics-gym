"""Paired tests of CHIVES (featmodel_vsm of `ggym paper`) against CPT, when CPT is in the method set, and against
the best other method: within-gene top 5% enrichment on balanced ClinVar, on the rows scored by every method of
the set and CHIVES (inner merge, as in Fig. 5c). Generalises emily_note4/vm/run44/test_vs_cpt.py to the method
set of GGYM_PAPER_METHODS.

p-value and confidence interval from a bootstrap of genes (variants of a gene resampled together); the one-sided
Fisher test of `ggym compare` on [[TP_a, TP_b], [FP_a, FP_b]] is given for reference.

Usage: GGYM_DATA=<root> GGYM_PAPER_METHODS=<tokens> python test_chives.py PAPER_ROOT  (PAPER_ROOT = OUT/current)
"""

import os
import sys
from pathlib import Path

import numpy as np
from scipy.stats import fisher_exact

from geneticsgym.data.bundle import get_bundle
from geneticsgym.datasets import registry as dreg
from geneticsgym.engine.frame import arrays, inner_frame
from geneticsgym.methods import registry as mreg
from geneticsgym.methods.aligned import method_data
from geneticsgym.metrics.depletion import in_top_percentile

N_BOOT = 10_000
Q = float(os.environ.get("GGYM_Q", "0.95"))  # within-gene percentile cutoff: 0.95 = top 5%, 0.90 = top 10%
CHIVES = "featmodel_vsm"
root = Path(sys.argv[1])
bundle = get_bundle(None)
ds = dreg.resolve(["clinvar_balanced"], bundle)[0]
methods = mreg.resolve([f"{CHIVES}={root / 'fig5' / CHIVES / f'{CHIVES}_scores.parquet'}:score"], bundle) \
    + mreg.resolve(os.environ.get("GGYM_PAPER_METHODS", "all"), bundle)
mdatas = [method_data(m, bundle) for m in methods]
df = inner_frame(ds, mdatas, bundle, [m.name for m in methods], True)
y_all = df["y"].to_numpy().astype(bool)
_, gene_all = np.unique(df["gene"].to_numpy(), return_inverse=True)


def enrichment(name):
    w = arrays(df, name, "w")
    t = in_top_percentile(w, Q)
    tp, fp = (t & y_all).sum(), (t & ~y_all).sum()
    return (tp / y_all.sum()) / (fp / (~y_all).sum())


def test(ref):
    wa, wb = arrays(df, CHIVES, "w"), arrays(df, ref, "w")
    ok = np.isfinite(wa) & np.isfinite(wb)
    y, ta, tb = y_all[ok], in_top_percentile(wa[ok], Q), in_top_percentile(wb[ok], Q)
    gene = gene_all[ok]
    ng = gene.max() + 1

    def per_gene(x):
        return np.bincount(gene, x.astype(float), ng)

    P, N = per_gene(y), per_gene(~y)
    TPa, FPa, TPb, FPb = per_gene(ta & y), per_gene(ta & ~y), per_gene(tb & y), per_gene(tb & ~y)

    def enr(tp, fp, p, n):
        return (tp / p) / (fp / n)

    ea, eb = enr(TPa.sum(), FPa.sum(), P.sum(), N.sum()), enr(TPb.sum(), FPb.sum(), P.sum(), N.sum())
    rng = np.random.default_rng(0)
    diffs = np.empty(N_BOOT)
    for i in range(N_BOOT):
        w = np.bincount(rng.integers(0, ng, ng), minlength=ng)
        p, n = (w * P).sum(), (w * N).sum()
        diffs[i] = np.log(enr((w * TPa).sum(), (w * FPa).sum(), p, n)) - np.log(
            enr((w * TPb).sum(), (w * FPb).sum(), p, n))
    diffs = diffs[np.isfinite(diffs)]
    p_two = min(1.0, 2 * min((diffs <= 0).mean(), (diffs >= 0).mean()))
    lo, hi = np.exp(np.quantile(diffs, [0.025, 0.975]))
    table = [[int(TPa.sum()), int(TPb.sum())], [int(FPa.sum()), int(FPb.sum())]]
    p_fisher = fisher_exact(table, alternative="greater" if ea > eb else "less")[1]
    print(f"== CHIVES vs {ref} on {ok.sum():,} balanced ClinVar variants in {ng:,} genes")
    print(f"   enrichment: CHIVES {ea:.1f}, {ref} {eb:.1f}; ratio {ea / eb:.2f}, 95% CI {lo:.2f}-{hi:.2f}; "
          f"two-sided gene-bootstrap P = {p_two:.3f}; one-sided Fisher P = {p_fisher:.3g}")


others = {m.name: enrichment(m.name) for m in methods if m.name != CHIVES}
ranked = sorted(others, key=others.get, reverse=True)
print(f"top {1 - Q:.0%} within gene; CHIVES {enrichment(CHIVES):.1f}; methods: " + ", ".join(f"{m} {others[m]:.1f}" for m in ranked))
refs = (["cpt"] if "cpt" in others else []) + [m for m in ranked[:1] if m != "cpt"]
for ref in refs:
    test(ref)
