"""Enrichment at the genome-wide top 5% (inner merge of the 18 methods and CHIVES) on the de novo and case-control
cohorts, on all variants and on the variants absent from gnomAD v2 exomes or from the old cohort (gnomAD v2 and
UK Biobank, the CHIVES training target). CHIVES is compared with the best published predictor by a paired bootstrap
of genes, and the log ratios are combined in fixed-effect (inverse-variance) meta-analyses."""
import json
import sys

import numpy as np
import polars as pl
from scipy.stats import norm

from geneticsgym.methods.registry import read_sidecar

# Usage: python cohorts_absent.py BUNDLE_DIR CHIVES_SCORES OUT_DIR   (BUNDLE_DIR holds core/ and full/)
BUNDLE, CHIVES, ROOT = sys.argv[1:4]
SIGN = -1 if read_sidecar(CHIVES).get("direction") == "lower" else 1  # higher = more deleterious
K = ["chrom", "pos", "ref", "alt"]
M = ["AM", "popEVE", "mpc", "MisFit_S", "MisFit_D", "gmvp", "mcap", "PAI3D", "cpt", "esm1b", "ESM_1v", "EVE",
     "gpn_msa", "cadd", "polyphen", "sift", "phylop", "REVEL"]
DATASETS = ["dd", "chd", "asd", "schema", "epi25", "asc"]
SUBSETS = {"all": pl.lit(True), "absent_v2": pl.col("ac") == 0, "absent_old": pl.col("train_obs") == 0}
N_BOOT = 10_000

manifest = json.load(open(f"{BUNDLE}/full/manifest.json"))
gmap = pl.read_parquet(f"{BUNDLE}/core/genes.parquet", columns=["gene", "ensg"])
chives_all = pl.scan_parquet(CHIVES)
inner_parts, chives_inner = [], []
for p in manifest["partitions"]:
    u = (pl.read_parquet(f"{BUNDLE}/full/{p['file']}", columns=K + ["gene"] + M + ["gnomad_v2_ac", "train_obs"])
         .with_row_index("uid", offset=p["offset"]).with_columns(pl.col("uid").cast(pl.UInt32))
         .join(gmap, on="gene", how="left"))
    c = (chives_all.filter(pl.col("chrom") == p["chrom"]).select(K + ["ensg", "score"])
         .with_columns(pl.col("score") * SIGN).collect())
    u = u.join(c.rename({"score": "CHIVES"}), on=K + ["ensg"], how="left")
    u = u.filter(pl.all_horizontal([pl.col(m).is_not_null() & pl.col(m).is_not_nan() for m in M + ["CHIVES"]]))
    chives_inner.append(u["CHIVES"].to_numpy())
    inner_parts.append(u.select("uid", "gnomad_v2_ac", "train_obs", "CHIVES"))
inner = pl.concat(inner_parts)
chives_cut = float(np.quantile(np.concatenate(chives_inner), 0.95))
print(f"inner universe: {inner.height:,} rows; CHIVES 95th percentile {chives_cut:.4f}")

cut = (pl.read_csv(f"{BUNDLE}/core/cutoffs.tsv", separator="\t", quote_char=None)
       .filter((pl.col("partner") == "__inner__") & (pl.col("quantile") == 0.95)))
cuts = dict(zip(cut["score"], cut["cutoff"])) | {"CHIVES": chives_cut}
methods = ["CHIVES"] + M

b = (pl.read_parquet(f"{BUNDLE}/core/benchmarks.parquet", columns=["uid", "gene"] + [f"y__{d}" for d in DATASETS] + M)
     .join(inner, on="uid", how="inner")
     .with_columns(pl.col("gnomad_v2_ac").fill_null(0).alias("ac")))


def enr(tp, fp, npos, nneg):
    return (tp / npos) / (fp / nneg)


rows, tests = [], []
for d in DATASETS:
    y_col = f"y__{d}"
    for subset, expr in SUBSETS.items():
        s = b.filter(pl.col(y_col).is_not_null() & expr)
        y = s[y_col].to_numpy()
        _, gi = np.unique(s["gene"].to_numpy(), return_inverse=True)
        ng = gi.max() + 1
        P, N = np.bincount(gi, y.astype(float), ng), np.bincount(gi, (~y).astype(float), ng)
        per = {}
        for m in methods:
            sel = s[m].to_numpy() >= cuts[m]
            tp, fp = (sel & y).sum(), (sel & ~y).sum()
            lr = enr(tp, fp, y.sum(), (~y).sum())
            se = np.sqrt(1 / tp - 1 / y.sum() + 1 / fp - 1 / (~y).sum())
            per[m] = (np.bincount(gi, (sel & y).astype(float), ng), np.bincount(gi, (sel & ~y).astype(float), ng))
            rows.append(dict(dataset=d, subset=subset, method=m, n_pos=int(y.sum()), n_neg=int((~y).sum()),
                             enrichment=lr, ci_low=lr * np.exp(-1.96 * se), ci_high=lr * np.exp(1.96 * se)))
        best = max((r for r in rows if r["dataset"] == d and r["subset"] == subset and r["method"] != "CHIVES"),
                   key=lambda r: r["enrichment"])["method"]
        (TPa, FPa), (TPb, FPb) = per["CHIVES"], per[best]
        rng = np.random.default_rng(0)
        diffs = np.empty(N_BOOT)
        for i in range(N_BOOT):
            w = np.bincount(rng.integers(0, ng, ng), minlength=ng)
            p, n = w @ P, w @ N
            diffs[i] = np.log(enr(w @ TPa, w @ FPa, p, n)) - np.log(enr(w @ TPb, w @ FPb, p, n))
        diffs = diffs[np.isfinite(diffs)]
        log_ratio = np.log(enr(TPa.sum(), FPa.sum(), P.sum(), N.sum()) / enr(TPb.sum(), FPb.sum(), P.sum(), N.sum()))
        tests.append(dict(dataset=d, subset=subset, best_published=best, log_ratio=log_ratio,
                          se=diffs.std(ddof=1), p=min(1.0, 2 * min((diffs <= 0).mean(), (diffs >= 0).mean()))))

res = pl.DataFrame(rows)
tests = pl.DataFrame(tests)
res.write_csv(f"{ROOT}/results.tsv", separator="\t")
tests.write_csv(f"{ROOT}/tests.tsv", separator="\t")

for d in DATASETS:
    for subset in SUBSETS:
        t = tests.filter((pl.col("dataset") == d) & (pl.col("subset") == subset)).row(0, named=True)
        r = res.filter((pl.col("dataset") == d) & (pl.col("subset") == subset))
        get = lambda m: r.filter(pl.col("method") == m).row(0, named=True)
        c, bp = get("CHIVES"), get(t["best_published"])
        print(f"{d:7s} {subset:10s} n={c['n_pos']:>7,}/{c['n_neg']:<9,} CHIVES {c['enrichment']:.2f} "
              f"({c['ci_low']:.2f}-{c['ci_high']:.2f})  best {t['best_published']:9s} {bp['enrichment']:.2f} "
              f"({bp['ci_low']:.2f}-{bp['ci_high']:.2f})  P = {t['p']:.4f}")


def meta(name, picks):
    x = pl.concat([tests.filter((pl.col("dataset") == d) & (pl.col("subset") == s)) for d, s in picks])
    w = 1 / x["se"].to_numpy() ** 2
    est = (w * x["log_ratio"].to_numpy()).sum() / w.sum()
    se = 1 / np.sqrt(w.sum())
    p = 2 * norm.sf(abs(est / se))
    shares = ", ".join(f"{d} {100 * wi / w.sum():.0f}%" for (d, _), wi in zip(picks, w))
    print(f"{name}: {100 * (np.exp(est) - 1):+.1f}% (95% CI {100 * (np.exp(est - 1.96 * se) - 1):+.1f} to "
          f"{100 * (np.exp(est + 1.96 * se) - 1):+.1f}%), P = {p:.2g}; weights {shares}")


print()
meta("six cohorts, unfiltered", [(d, "all") for d in DATASETS])
meta("six cohorts, SCHEMA and Epi25 absent from old cohort",
     [(d, "absent_old" if d in ("schema", "epi25") else "all") for d in DATASETS])
meta("six cohorts, SCHEMA and Epi25 absent from gnomAD v2",
     [(d, "absent_v2" if d in ("schema", "epi25") else "all") for d in DATASETS])
meta("six cohorts, all absent from old cohort", [(d, "absent_old") for d in DATASETS])
meta("three de novo cohorts", [(d, "all") for d in ("dd", "chd", "asd")])
