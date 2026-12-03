"""Spearman between the 18 methods, CHIVES (Fig. 5 scores) and the 7 residue features of CHIVES, on the inner rows
of Fig. 5 where all of them are defined (the structural features miss ~2% of the inner rows): genome-wide (ranks
over a random sample of these rows) and within gene (ranks inside each gene over these rows, then sampled).

Usage: GGYM_DATA=... GGYM_PAPER_METHODS=all python corr_all.py CHIVES_SCORES OUT
"""

import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import polars as pl

from geneticsgym import resources
from geneticsgym.analyses.population import merge_pool
from geneticsgym.chives import train as T
from geneticsgym.data.bundle import get_bundle
from geneticsgym.methods import registry as mreg
from geneticsgym.methods.aligned import method_data, universe_genes
from geneticsgym.paper import paper_methods

N_SAMPLE = 3_000_000


def ranks(x: np.ndarray) -> np.ndarray:
    r = np.empty(x.size)
    r[np.argsort(x, kind="stable")] = np.arange(x.size)
    return r


def main(chives: str, out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    resources.configure()
    bundle = get_bundle(None)
    mds = [method_data(m, bundle) for m in mreg.resolve(paper_methods(), bundle)]
    pool = merge_pool("inner", mds)
    ch = method_data(mreg.resolve([f"CHIVES={chives}:score"], bundle)[0], bundle)
    gene = universe_genes(bundle)
    feats = T.resolve_features("chives_v1", bundle.full_manifest.get("features", []))
    cols = [(md.name, md.universe()) for md in mds] + [("CHIVES", ch.universe())]
    cols += T.build_columns(bundle, feats, [], False, False, gene, "raw", pool)
    names = [c for c, _ in cols]
    ok = pool & (gene >= 0)
    for _, x in cols:
        ok &= np.isfinite(x)
    rows = np.flatnonzero(ok)
    samp = np.sort(np.random.default_rng(0).choice(rows, min(N_SAMPLE, rows.size), replace=False))
    print(f"{int(pool.sum()):,} inner rows, {rows.size:,} with everything defined; sample {samp.size:,}", flush=True)

    def prep(j: int) -> tuple[np.ndarray, np.ndarray]:
        s = np.where(ok, cols[j][1], np.nan).astype(np.float64)
        return ranks(s[samp]), ranks(T.within_gene_rank(s, gene)[samp])

    with ThreadPoolExecutor(max_workers=len(cols)) as ex:
        res = list(ex.map(prep, range(len(cols))))
    for k, tag in enumerate(("gw", "wg")):
        c = np.corrcoef(np.column_stack([r[k] for r in res]), rowvar=False)
        pl.DataFrame({"name": names, **{n: c[:, j] for j, n in enumerate(names)}}).write_csv(
            out / f"spearman_all_{tag}.tsv", separator="\t")
    print("done", flush=True)


if __name__ == "__main__":
    main(sys.argv[1], Path(sys.argv[2]))
