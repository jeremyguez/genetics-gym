"""Summaries of metrics_compare.py: agreement between the rankings of the four metrics (18 methods, outer merge),
pairs resolved by each metric (paired gene bootstrap, one-sided P < 0.05), and CHIVES against the best other method.

Usage: python summarize.py FULL_DIR
"""

import sys
from itertools import combinations
from pathlib import Path

import polars as pl
from scipy.stats import spearmanr

full = Path(sys.argv[1])
KEYS = {"enrichment": "enrichment@0.95", "auroc": "auroc", "auprc": "auprc", "pauc": "pauc@0.05"}
ORDER = ["dd", "asd", "chd", "asc", "schema", "epi25", "clinvar", "genebass", "fine_mapped", "gnomad_chr20"]
pl.Config.set_tbl_rows(200).set_tbl_cols(30).set_tbl_width_chars(250).set_fmt_str_lengths(40)

bench = pl.read_csv(full / "bench_outer" / "results.tsv", separator="\t", infer_schema_length=100_000)
val = {(r["dataset"], r["metric"], r["method"]): r["value"] for r in bench.iter_rows(named=True)}
methods = sorted(bench["method"].unique())
datasets = [d for d in ORDER if d in set(bench["dataset"])]

print("== Spearman correlation between the rankings of the 18 methods (outer merge)")
rows = []
for d in datasets:
    r = {"dataset": d}
    for a, b in combinations(KEYS, 2):
        r[f"{a}~{b}"] = round(spearmanr([val[(d, KEYS[a], m)] for m in methods],
                                        [val[(d, KEYS[b], m)] for m in methods])[0], 2)
    for k, key in KEYS.items():
        r[f"top_{k}"] = max(methods, key=lambda m: val[(d, key, m)])
    rows.append(r)
corr = pl.DataFrame(rows)
print(corr)
print(corr.select([c for c in corr.columns if "~" in c]).median())

pairs_file = full / "pairs.tsv"
if pairs_file.exists():
    print("\n== Pairs resolved (paired gene bootstrap, one-sided P < 0.05)")
    pairs = pl.read_csv(pairs_file, separator="\t")
    rows = []
    for d in [d for d in ORDER if d in set(pairs["dataset"])]:
        r = {"dataset": d}
        for k, key in KEYS.items():
            p = pairs.filter((pl.col("dataset") == d) & (pl.col("metric") == k))
            top9 = set(sorted(methods, key=lambda m: -val[(d, key, m)])[:9])
            p9 = p.filter(pl.col("method_a").is_in(top9) & pl.col("method_b").is_in(top9))
            r[f"{k}_all"] = f"{int((p['p_one'] < 0.05).sum())}/{p.height}"
            r[f"{k}_top9"] = f"{int((p9['p_one'] < 0.05).sum())}/{p9.height}"
            r[f"{k}_med|z|"] = round((p["diff"] / p["se"]).abs().median(), 2)
        rows.append(r)
    print(pl.DataFrame(rows))

chives_file = full / "chives_tests.tsv"
if chives_file.exists():
    print("\n== CHIVES against the best other method (inner merge, 19 methods; two-sided P, 10,000 gene replicates)")
    ct = pl.read_csv(chives_file, separator="\t")
    ct = ct.with_columns(pl.col("dataset").replace_strict({d: i for i, d in enumerate(ORDER)}).alias("o"),
                         pl.col("metric").replace_strict({k: i for i, k in enumerate(KEYS)}).alias("mo"))
    print(ct.sort("o", "mo").select("dataset", "metric", "rank_chives", "n_methods", "other",
                                    pl.col("bench_chives").round(3), pl.col("bench_other").round(3),
                                    pl.col("value_chives").round(3), pl.col("value_other").round(3),
                                    pl.col("p_two").round(4)))
