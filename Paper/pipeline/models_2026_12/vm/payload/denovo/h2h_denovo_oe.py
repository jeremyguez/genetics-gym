"""Head-to-head paired tests (oe@0.95) on the gnomAD-mu de novo count benchmarks of build_denovo_oe.py.

``ggym compare`` runs the paired observed / expected test (delta method clustered on genes) only on the bundle's
count columns; here each counts file is put on the universe rows and handed to the same code as a full-bundle
dataset.

Usage: python h2h_denovo_oe.py <counts folder> <out pairs.tsv>   (GGYM_DATA pointing at the bundle folder)
"""

import sys
from pathlib import Path

import numpy as np
import polars as pl

from geneticsgym import api
from geneticsgym.analyses import compare, population
from geneticsgym.data.bundle import get_bundle
from geneticsgym.datasets.registry import Dataset
from geneticsgym.methods.aligned import method_data, universe_genes
from geneticsgym.metrics.spec import parse_metrics

KEY = ["chrom", "pos", "ref", "alt"]
LABELS = {"dd": "DDD O/E (gnomAD mu)", "asd": "ASD O/E (gnomAD mu)", "chd": "CHD O/E (gnomAD mu)"}


def universe_counts(bundle, keys: pl.DataFrame, path: Path) -> population.Universe:
    counts = pl.read_parquet(path).unique(subset=KEY, keep="first")
    j = keys.join(counts, on=KEY, how="left").sort("row")
    assert j.height == bundle.universe_rows
    exp = j["expected"].fill_null(np.nan).to_numpy()
    obs = j["observed"].fill_null(0).to_numpy()
    uni = population.Universe.__new__(population.Universe)
    uni.bundle = bundle
    uni.gene = universe_genes(bundle)
    uni.has_exp = np.isfinite(exp) & (exp > 0)
    uni.exp = np.where(uni.has_exp, exp, 0).astype(np.float64)
    uni.obs = np.where(uni.has_exp, obs, 0).astype(np.float64)
    return uni


def main() -> None:
    folder, out = Path(sys.argv[1]), sys.argv[2]
    bundle = get_bundle()
    ms, _ = api._methods("all", None, bundle, "higher", None)
    mdatas = [method_data(m, bundle) for m in ms]
    keys = pl.concat([pl.read_parquet(p["path"], columns=KEY) for p in bundle.universe_files]).with_row_index("row")
    metric = parse_metrics("oe@0.95")
    pairs = []
    for c, label in LABELS.items():
        name = f"{c}_oe_mu"
        population._CACHE.clear()
        population._CACHE[(bundle.identity, name)] = universe_counts(bundle, keys, folder / f"{name}.parquet")
        ds = Dataset(name=name, label=label, kind="counts", source="builtin", bundle="full")
        res = compare.run(mdatas, [ds], metric, bundle, merge="h2h")
        pairs.append(res.tables["pairs"])
        p = res.tables["pairs"]
        print(f"{name}: {p['significant'].sum()} / {p.height} significant pairs", flush=True)
    pl.concat(pairs, how="vertical_relaxed").write_csv(out, separator="\t")


if __name__ == "__main__":
    main()
