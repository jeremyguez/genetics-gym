"""CHIVES against the published methods on the benchmarks outside Fig. 5 (ASD, Epi25, ASC, Genebass, fine-mapped),
as Supplementary Note 7.5 (inner merge over CHIVES and the published methods, top 5% and 10%), then a paired
bootstrap of genes (10,000 replicates, as all_pairs.py) of genome-wide enrichment: CHIVES against the second-ranked
method when CHIVES ranks first, otherwise against the first.

Usage: GGYM_DATA=<root> GGYM_PAPER_METHODS=all python other_cohorts.py PAPER_ROOT OUT_DIR   (PAPER_ROOT = OUT/current)
"""

import sys
from pathlib import Path

import numpy as np
import polars as pl

import geneticsgym as gg
from geneticsgym.data.bundle import get_bundle
from geneticsgym.datasets import registry as dreg
from geneticsgym.engine.frame import arrays, build_frame, restrict_inner
from geneticsgym.methods import registry as mreg
from geneticsgym.methods.aligned import method_data
from geneticsgym.paper import paper_methods

sys.path.insert(0, str(Path(__file__).resolve().parent))
from all_pairs_boot import gene_boot  # noqa: E402

paper, out = Path(sys.argv[1]), Path(sys.argv[2])
DATASETS = ["asd", "epi25", "asc", "genebass", "fine_mapped"]
QS = [0.95, 0.9]
chives = f"CHIVES={paper / 'fig5' / 'featmodel_vsm' / 'featmodel_vsm_scores.parquet'}:score"
gg.bench([chives], datasets=DATASETS, vs="all", merge="inner", out=out / "bench", figures=False,
         metrics=[f"{m}@{q:g}" for m in ("enrichment", "enrichment_wg") for q in QS])

res = pl.read_csv(out / "bench" / "results.tsv", separator="\t", infer_schema_length=100_000)
ref = {(r["dataset"], r["metric"], r["method"]): r for r in res.iter_rows(named=True)}
bundle = get_bundle(None)
methods = mreg.resolve([chives, paper_methods()], bundle)
mdatas = [method_data(m, bundle) for m in methods]
names = [m.name for m in methods]

rows = []
for d in DATASETS:
    df = restrict_inner(build_frame(dreg.resolve([d], bundle)[0], mdatas, bundle, True), names)
    y = df["y"].to_numpy().astype(bool)
    _, gene = np.unique(df["gene"].to_numpy(), return_inverse=True)
    for q in QS:
        metric = f"enrichment@{q:g}"
        ranked = sorted(names, key=lambda n: -ref[(d, metric, n)]["value"])
        other = ranked[1] if ranked[0] == "CHIVES" else ranked[0]
        ta, tb = (arrays(df, n, "s") >= ref[(d, metric, n)]["cutoff"] for n in ("CHIVES", other))
        ea, eb, p, p_norm, z, lo, hi = gene_boot(gene, y, ta, tb)
        rows.append({"dataset": d, "metric": metric, "rank": ranked.index("CHIVES") + 1, "n_methods": len(names),
                     "other": other, "value_chives": ea, "value_other": eb, "ref_chives": ref[(d, metric, "CHIVES")]["value"],
                     "ref_other": ref[(d, metric, other)]["value"], "p_boot": p, "p_norm": p_norm, "z": z,
                     "ratio_lo": lo, "ratio_hi": hi, "n": int(y.size), "n_pos": int(y.sum()), "n_genes": int(gene.max()) + 1})
        print(rows[-1], flush=True)
pl.DataFrame(rows).write_csv(out / "tests.tsv", separator="\t")
print("done")
