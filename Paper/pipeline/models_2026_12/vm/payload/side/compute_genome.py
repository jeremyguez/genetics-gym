"""Binary gnomAD benchmark on the whole genome versus gnomAD depletion, with the same selection for both.

Rows: every (variant, gene) row of the universe with an expected count in gnomAD new v2 (the rows of the
``gnomad`` depletion benchmark). Positive: no rare allele observed (gnomad_obs == 0), as ``gnomad_chr20``.
Each method selects its top 5% with ``topq_weights`` (genome-wide, or within each gene), exactly as the
depletion metric does, so binary enrichment and depletion differ only in the mutation-rate normalisation.
A mutation-rate-only predictor (-mu_snp) is added as a reference.

Usage: python compute_genome.py [BUNDLE [OUT_TSV]]   (default: the local 2026.11.0 bundle, data/genome.tsv)
Output: one row per method and scope.
"""

import sys
from pathlib import Path

import numpy as np
import polars as pl

from geneticsgym.metrics.depletion import topq_weights

HERE = Path(__file__).resolve().parent
BUNDLE = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("/home/jeremy/Documents/GG/ggym_data/2026.11.0")
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "data/genome.tsv"
UNIVERSE = BUNDLE / "full/universe"
METHODS = ["AM", "popEVE", "mpc", "MisFit_S", "MisFit_D", "gmvp", "mcap", "PAI3D", "cpt", "esm1b", "ESM_1v",
           "EVE", "gpn_msa", "cadd", "polyphen", "sift", "phylop", "REVEL"]
Q = 0.95

scan = pl.scan_parquet(sorted(UNIVERSE.glob("*.parquet"))).filter(pl.col("gnomad_exp").is_not_null())


def column(name: str) -> np.ndarray:
    return scan.select(pl.col(name).cast(pl.Float64)).collect()[name].fill_null(np.nan).to_numpy()


base = scan.select("gene", "gnomad_obs", "gnomad_exp", "mu_snp").collect()
gene = base["gene"].fill_null(-1).to_numpy()
obs = base["gnomad_obs"].cast(pl.Float64).fill_null(0).to_numpy()
exp = base["gnomad_exp"].cast(pl.Float64).to_numpy()
mu = base["mu_snp"].cast(pl.Float64).fill_null(np.nan).to_numpy()
y = obs == 0
del base
print(f"{y.size:,} rows, {y.mean():.1%} unobserved", flush=True)

rows = []
for name in METHODS + ["mu"]:
    s = -mu if name == "mu" else column(name)
    ok = np.isfinite(s)
    yo, oo, eo, mo, go = y[ok], obs[ok], exp[ok], mu[ok], gene[ok]
    rho = oo.sum() / eo.sum()
    for scope, g in (("gw", None), ("wg", go)):
        w = topq_weights(s[ok], Q, g)
        tp, fp = np.dot(w, yo), np.dot(w, ~yo)
        mu_ok = np.isfinite(mo)
        rows.append(dict(
            method=name, scope=scope, n=int(ok.sum()), coverage=float(ok.mean()),
            enrichment=(tp / yo.sum()) / (fp / (~yo).sum()),
            depletion=1 - (np.dot(w, oo) / np.dot(w, eo)) / rho,
            mu_ratio=np.dot(w[mu_ok], mo[mu_ok]) / w[mu_ok].sum() / mo[mu_ok].mean(),
        ))
        print(rows[-1], flush=True)
    del s, ok, yo, oo, eo, mo, go

OUT.parent.mkdir(parents=True, exist_ok=True)
pl.DataFrame(rows).write_csv(OUT, separator="\t")
