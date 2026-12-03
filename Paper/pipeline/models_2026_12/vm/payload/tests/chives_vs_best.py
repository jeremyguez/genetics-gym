"""Paired tests of CHIVES (featmodel_vsm) against AlphaMissense and popEVE on gnomAD depletion, within genes and
genome-wide at the top 5%, on the rows scored by all the methods and models of the Fig. 5 evaluation (inner merge):
delta method clustered on genes, two-sided, as in loeuf_v2/sigtests_loeuf.py.

Usage: GGYM_DATA=<bundles> GGYM_PAPER_METHODS=all python chives_vs_best.py CURRENT_FIG5 OUT_TSV
"""

import math
import sys
from pathlib import Path

import numpy as np
import polars as pl
from scipy.stats import norm

from geneticsgym.analyses.population import load_universe
from geneticsgym.data.bundle import get_bundle
from geneticsgym.methods import registry as mreg
from geneticsgym.methods.aligned import load_universes, method_data
from geneticsgym.metrics.depletion import depletion_paired, topq_weights
from geneticsgym.paper import paper_methods

CUR, OUT = Path(sys.argv[1]), Path(sys.argv[2])
Q = 0.95
CHIVES = "featmodel_vsm"
OTHERS = ["AM", "popEVE"]
bundle = get_bundle(None)
tokens = ([f"{n}={CUR / n / f'{n}_scores.parquet'}:score"
           for n in ("featmodel", "featmodel10", "vsmmodel", "featmodel_vsm")] + [paper_methods()])
methods = mreg.resolve(tokens, bundle)
mdatas = [method_data(m, bundle) for m in methods]
names = [m.name for m in methods]

uni = load_universe(bundle, "gnomad")
arr = load_universes(mdatas)
pool = np.logical_and.reduce([np.isfinite(arr[n]) for n in names])
rho = uni.rho(pool)
rows = []
for metric, g in (("depletion_wg", uni.gene), ("depletion", None)):
    wa = topq_weights(np.where(pool, arr[CHIVES], np.nan), Q, g)
    for b in OTHERS:
        wb = topq_weights(np.where(pool, arr[b], np.nan), Q, g)
        da, db, pa, pb = depletion_paired(wa, wb, uni.obs, uni.exp, rho, uni.gene)
        p = min(1.0, 2 * min(pa, pb)) if math.isfinite(pa) and math.isfinite(pb) else math.nan
        rows.append({"metric": f"{metric}@{Q:g}", "a": CHIVES, "b": b, "value_a": da, "value_b": db,
                     "z": float(norm.isf(pa)), "p_one_a_gt_b": pa, "p_one_b_gt_a": pb, "p_two_sided": p, "n": int(pool.sum())})
        print(rows[-1], flush=True)
pl.DataFrame(rows).write_csv(OUT, separator="\t")
print("done")
