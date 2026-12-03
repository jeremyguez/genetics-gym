"""Supplementary Note 5: within-gene depletion of the top 5% of each method, with the variants observed in the new
cohort split by whether they are also observed in the old cohort (shared) or not (new only).

Same rows as Fig. 4 (scored by all the published methods and CHIVES, with an expected count in the new cohort) and same
selection (top 5% within each gene); only the observed count changes, and each split has its own pooled ratio rho,
so D = 1 - (O_sel / E_sel) / rho. The "all" split reproduces the within-gene depletion of Fig. 4.

Usage: GGYM_DATA=<root> python note5_overlap.py chives_scores.parquet out.tsv
"""

import sys

import numpy as np
import polars as pl

from geneticsgym.analyses.population import load_universe
from geneticsgym.chives.train import target_columns
from geneticsgym.data.bundle import get_bundle
from geneticsgym.methods import registry as mreg
from geneticsgym.methods.aligned import method_data
from geneticsgym.metrics.depletion import topq_weights

bundle = get_bundle(None)
U = load_universe(bundle, "gnomad")
obs_old = bundle.universe_column(target_columns(bundle, "gnomad_old")[0])
methods = mreg.resolve("all", bundle) + mreg.resolve([f"CHIVES={sys.argv[1]}:score"], bundle)
mdatas = [method_data(m, bundle) for m in methods]

pool = U.has_exp & (U.gene >= 0)
for md in mdatas:
    pool &= np.isfinite(md.universe())
rows = np.flatnonzero(pool)
gene, exp, obs = U.gene[rows], U.exp[rows], U.obs[rows]
shared = np.nan_to_num(obs_old[rows]) > 0
split = {"all": obs, "shared": obs * shared, "new_only": obs * ~shared}
rho = {k: v.sum() / exp.sum() for k, v in split.items()}
print(f"{rows.size:,} rows; observed in the new cohort {obs.sum():,.0f}, also in the old cohort "
      f"{split['shared'].sum():,.0f} ({split['shared'].sum() / obs.sum():.1%})")

out = []
for md in mdatas:
    w = topq_weights(md.universe()[rows], 0.95, gene)
    e = (w * exp).sum()
    out.append({"method": md.name, "label": md.method.label,
                **{k: 1 - ((w * v).sum() / e) / rho[k] for k, v in split.items()}})
t = pl.DataFrame(out).sort("all", descending=True)
t.write_csv(sys.argv[2], separator="\t")
print(t)
pub = t.filter(pl.col("method") != "CHIVES")
print(f"{pub.height} methods, median: shared {pub['shared'].median():.3f}, new only {pub['new_only'].median():.3f}; "
      f"shared > new only for {(pub['shared'] > pub['new_only']).sum()} of {pub.height}")
