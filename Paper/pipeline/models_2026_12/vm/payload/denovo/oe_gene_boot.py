"""Paired gene bootstrap of DDD observed / expected at the top 5% (gnomAD-mu counts of build_denovo_oe.py), the
test of metrics_compare.py, so that O/E resolves pairs as enrichment, AUROC, AUPRC and partial AUROC do.

Each pair is compared on the universe rows both methods score, at the top 5% of each over that pool (as
``ggym compare --merge h2h`` on a counts dataset). The observed and expected counts of the selected rows are summed
per gene; one replicate draws the genes of the pool with replacement (N_BOOT replicates, seed per pair) and
recomputes log(O/E) of both methods. One-sided P = fraction of replicates whose difference has the other sign than
the observed one.

Usage: python oe_gene_boot.py <counts folder> <out pairs.tsv> [N_BOOT]   (GGYM_DATA pointing at the bundle folder)
"""

import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import polars as pl

from geneticsgym import api
from geneticsgym.data.bundle import get_bundle
from geneticsgym.methods.aligned import load_universes, method_data
from geneticsgym.metrics.depletion import topq_weights

sys.path.insert(0, str(Path(__file__).resolve().parent))
from h2h_denovo_oe import KEY, universe_counts  # noqa: E402

Q, WORKERS = 0.95, 12


def pair_test(a, b, arrays, uni, n_boot, seed):
    pool = np.isfinite(arrays[a]) & np.isfinite(arrays[b]) & uni.has_exp
    g = uni.gene[pool].astype(np.int64)
    ok = g >= 0
    genes, inv = np.unique(g[ok], return_inverse=True)
    sums = []
    for m in (a, b):
        w = topq_weights(np.where(pool, arrays[m], np.nan), Q)[pool][ok]
        sums += [np.bincount(inv, weights=w * uni.obs[pool][ok], minlength=genes.size),
                 np.bincount(inv, weights=w * uni.exp[pool][ok], minlength=genes.size)]
    S = np.vstack(sums)
    o = np.log(S[0].sum() / S[1].sum()) - np.log(S[2].sum() / S[3].sum())
    rng = np.random.default_rng(seed)
    gw = rng.multinomial(genes.size, np.full(genes.size, 1 / genes.size), size=n_boot).astype(float)
    R = gw @ S.T
    d = np.log(R[:, 0] / R[:, 1]) - np.log(R[:, 2] / R[:, 3])
    d = d[np.isfinite(d)]
    return {"dataset": "dd", "method_a": a, "method_b": b, "metric": "oe", "n": int(pool.sum()),
            "n_genes": int(genes.size), "value_a": float(S[0].sum() / S[1].sum()),
            "value_b": float(S[2].sum() / S[3].sum()), "diff": float(o), "se": float(d.std(ddof=1)),
            "p_one": float(np.mean(np.sign(d) != np.sign(o))), "p_two": float(min(1, 2 * np.mean(np.sign(d) != np.sign(o)))),
            "n_boot": n_boot}


def main() -> None:
    folder, out = Path(sys.argv[1]), sys.argv[2]
    n_boot = int(sys.argv[3]) if len(sys.argv) > 3 else 1000
    bundle = get_bundle()
    ms, _ = api._methods("all", None, bundle, "higher", None)
    mdatas = [method_data(m, bundle) for m in ms]
    keys = pl.concat([pl.read_parquet(p["path"], columns=KEY) for p in bundle.universe_files]).with_row_index("row")
    uni = universe_counts(bundle, keys, folder / "dd_oe_mu.parquet")
    del keys
    arrays = load_universes(mdatas)
    names = [md.name for md in mdatas]
    pairs = [(a, b) for i, a in enumerate(names) for b in names[i + 1:]]
    with ThreadPoolExecutor(max_workers=WORKERS) as ex:
        rows = list(ex.map(lambda kp: pair_test(*kp[1], arrays, uni, n_boot, 1000 + kp[0]), enumerate(pairs)))
    res = pl.DataFrame(rows)
    res.write_csv(out, separator="\t")
    print(f"dd O/E: {int((res['p_one'] < 0.05).sum())} / {res.height} pairs resolved (one-sided P < 0.05)", flush=True)


if __name__ == "__main__":
    main()
