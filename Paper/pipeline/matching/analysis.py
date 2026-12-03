"""Does a method's balance of between- and within-gene ability predict where it ranks best?

Balance: ratio of the method's between-gene enrichment (gene-mean score) to its within-gene enrichment (within-gene
percentile) at the genome-wide top 5% on ClinVar (Extended Data Fig. 6a,b).
Rank gain: the method's rank on DDD minus its rank on ProteinGym, with the metrics of the figures (enrichment @ top 5%
for DDD and full ClinVar, within-gene enrichment for balanced ClinVar, macro Spearman for ProteinGym); positive =
ranks better on DDD. Ranks are recomputed among the methods of each subset.
Associations are given as Spearman rho and as Pearson r, the latter on the log of the ratio (raw for the share).
Writes data/matching.tsv (one row per method) and data/stats.tsv.
"""

from pathlib import Path

import numpy as np
import polars as pl
import yaml
from scipy.stats import pearsonr, rankdata, spearmanr

HERE = Path(__file__).resolve().parent
RUN = HERE.parents[1] / "current"
META = Path("/home/jeremy/Documents/GG/genetics-gym/src/geneticsgym/methods/builtin.yaml")
N_ITER = 10_000
CONTRASTS = [("dd", "proteingym"), ("dd", "clinvar_balanced")]


def levels(path: Path, ds: str) -> pl.DataFrame:
    lv = pl.read_csv(path, separator="\t").filter(pl.col("dataset") == ds)
    return lv.select("method", "label", (pl.col("between_gene") / pl.col("within_gene")).alias(f"ratio_{ds}"))


def share(path: Path, ds: str) -> pl.DataFrame:
    p = pl.read_csv(path, separator="\t").filter((pl.col("metric") == "TPR") & (pl.col("dataset") == ds))
    return p.select("method", (pl.col("gene_only") / pl.col("total")).alias(f"share_{ds}"))


def performance() -> pl.DataFrame:
    na = ["", "NaN"]
    bo = pl.read_csv(RUN / "fig2/benchmarks_outer/results.tsv", separator="\t", null_values=na)
    wg = pl.read_csv(RUN / "fig2/balanced_wg_outer/results.tsv", separator="\t", null_values=na)
    pg = pl.read_csv(RUN / "ed7/proteingym/results.tsv", separator="\t", null_values=na)
    p = pl.concat([
        bo.filter((pl.col("metric") == "enrichment@0.95") & pl.col("dataset").is_in(["dd", "clinvar"]))
          .select("dataset", "method", "value"),
        wg.filter(pl.col("metric") == "enrichment_wg@0.95")
          .select(pl.lit("clinvar_balanced").alias("dataset"), "method", "value"),
        pg.filter(pl.col("metric") == "spearman_macro")
          .select(pl.lit("proteingym").alias("dataset"), "method", pl.col("value").abs()),
    ])
    return p.pivot(on="dataset", index="method", values="value")


def gain(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return rankdata(-b) - rankdata(-a)


def test(x: np.ndarray, a: np.ndarray, b: np.ndarray, rng, log_x: bool) -> dict:
    y = gain(a, b)
    out = {"n": len(x)}
    for name, f, xx in (("rho", lambda u, v: spearmanr(u, v).statistic, x),
                        ("r", lambda u, v: pearsonr(u, v).statistic, np.log(x) if log_x else x)):
        est = f(xx, y)
        perm = np.array([f(xx, rng.permutation(y)) for _ in range(N_ITER)])
        boot = []
        for _ in range(N_ITER):
            i = rng.integers(0, len(x), len(x))
            if np.unique(x[i]).size > 2:
                boot.append(f(xx[i], gain(a[i], b[i])))
        lo, hi = np.nanpercentile(boot, [2.5, 97.5])
        pre = "" if name == "rho" else "r_"
        out |= {name: est, f"{pre}ci_low": lo, f"{pre}ci_high": hi,
                f"{pre}p_perm": max((np.abs(perm) >= abs(est) - 1e-12).mean(), 1 / N_ITER)}
    return out


def main() -> None:
    meta = yaml.safe_load(META.read_text())["methods"]
    flags = pl.DataFrame([{"method": k, "gene_constraint": bool(v.get("gene_constraint", False)),
                           "clinvar_trained": v.get("clinical_labels", "none") == "clinvar"} for k, v in meta.items()])
    t = (levels(RUN / "ed6/clinvar/levels.tsv", "clinvar")
         .join(levels(RUN / "fig3/ddd/levels.tsv", "dd").drop("label"), on="method")
         .join(share(RUN / "ed6/clinvar/partition.tsv", "clinvar"), on="method")
         .join(performance(), on="method").join(flags, on="method", how="left"))
    for a, b in CONTRASTS:
        t = t.with_columns(pl.Series(f"gain_{a}_vs_{b}", gain(t[a].to_numpy(), t[b].to_numpy())))
    (HERE / "data").mkdir(exist_ok=True)
    t.sort("ratio_clinvar").write_csv(HERE / "data/matching.tsv", separator="\t")

    subsets = {"all": pl.lit(True), "no SIFT": pl.col("method") != "sift",
               "no ClinVar-trained": ~pl.col("clinvar_trained"),
               "no gene-constraint": ~pl.col("gene_constraint"),
               "no MPC (DDD gene labels)": pl.col("method") != "mpc"}
    rows = []
    for a, b in CONTRASTS:
        for profile in ("ratio_clinvar", "share_clinvar"):
            for name, cond in subsets.items():
                s = t.filter(cond)
                r = test(s[profile].to_numpy(), s[a].to_numpy(), s[b].to_numpy(), np.random.default_rng(0),
                         log_x=profile == "ratio_clinvar")
                rows.append({"contrast": f"{a} vs {b}", "profile": profile, "subset": name, **r})
    st = pl.DataFrame(rows)
    st.write_csv(HERE / "data/stats.tsv", separator="\t")
    print("ratio, ClinVar vs DDD: Spearman", round(spearmanr(t["ratio_clinvar"], t["ratio_dd"]).statistic, 2))
    print("log ratio, ClinVar vs DDD: Pearson", round(pearsonr(np.log(t["ratio_clinvar"]), np.log(t["ratio_dd"])).statistic, 2))
    for ds in ("dd", "proteingym", "clinvar_balanced"):
        r = spearmanr(t["ratio_clinvar"], t[ds])
        perf = np.log(t[ds]) if ds != "proteingym" else t[ds]
        q = pearsonr(np.log(t["ratio_clinvar"]), perf)
        print(f"ratio vs {ds} performance alone: Spearman {r.statistic:.2f} (P = {r.pvalue:.3f}); "
              f"Pearson (log) {q.statistic:.2f} (P = {q.pvalue:.3f})")
    with pl.Config(tbl_rows=-1, float_precision=3, tbl_width_chars=200):
        print(st)
        print(t.select("label", "ratio_clinvar", "gain_dd_vs_proteingym", "gain_dd_vs_clinvar_balanced"))


if __name__ == "__main__":
    main()
