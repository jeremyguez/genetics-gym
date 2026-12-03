"""Enrichment at the top 5%, AUROC, AUPRC and partial AUROC (FPR <= 0.05, McClish) compared as benchmark metrics.

1. Values: gg.bench of the 18 published methods (outer merge, as Fig. 2) and of CHIVES with them (inner merge, as
   Supplementary Note 7.5) on the nine established datasets and the binary gnomAD chr20 dataset.
2. Separation: every pair of the 18 methods on each established dataset, on the head-to-head shared variants and
   cutoffs of ``ggym compare`` (as ../side/sep_auroc_vs_enrich/paired.py). One paired bootstrap of genes per pair
   (N_PAIR_BOOT replicates), shared by the four metrics; one-sided P = fraction of replicates whose difference has
   the other sign than the observed one.
3. CHIVES: on the inner frame, CHIVES against the best other method for each metric (the second when CHIVES is
   first), paired bootstrap of genes (N_CHIVES_BOOT replicates), two-sided P.

Enrichment is compared through log(TP/FP), which orders methods as LR+ on a shared variant set. AUROC counts ties
one half; AUPRC is the average precision over tie groups, as geneticsgym.metrics.curves.

Usage: GGYM_DATA=<root> GGYM_PAPER_METHODS=all python metrics_compare.py PAPER_ROOT OUT_DIR [N_PAIR_BOOT] [N_CHIVES_BOOT]
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import multiprocessing as mp  # noqa: E402
import sys  # noqa: E402
import threading  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import polars as pl  # noqa: E402
import scipy.sparse as sp  # noqa: E402

import geneticsgym as gg  # noqa: E402
from geneticsgym import api  # noqa: E402
from geneticsgym.analyses import compare as C  # noqa: E402
from geneticsgym.data.bundle import get_bundle  # noqa: E402
from geneticsgym.datasets import registry as dreg  # noqa: E402
from geneticsgym.engine.frame import arrays, build_frame, restrict_inner  # noqa: E402
from geneticsgym.methods import registry as mreg  # noqa: E402
from geneticsgym.methods.aligned import method_data  # noqa: E402
from geneticsgym.paper import paper_methods  # noqa: E402

CORE9 = os.environ.get("DATASETS", "dd,asd,chd,asc,schema,epi25,clinvar,genebass,fine_mapped").split(",")
CHR20 = os.environ.get("CHR20", "gnomad_chr20")
ALL = CORE9 + ([CHR20] if CHR20 else [])
METRICS = {"enrichment": "enrichment@0.95", "auroc": "auroc", "auprc": "auprc", "pauc": "pauc@0.05"}
X, CHUNK = 0.05, 100
CELLS = int(os.environ.get("CELLS", "30000000"))  # replicates x tie groups per batch (about 12 float64 arrays)
WORKERS = int(os.environ.get("WORKERS", "150"))
PARTS = os.environ.get("PARTS", "1,2,3").split(",")


def pauc_2d(tpr, fpr, x=X):
    """McClish-standardised partial AUROC over FPR in [0, x], one row per replicate."""
    z = np.zeros((tpr.shape[0], 1))
    tpr, fpr = np.hstack([z, tpr]), np.hstack([z, fpr])
    f0, f1, t0, t1 = fpr[:, :-1], fpr[:, 1:], tpr[:, :-1], tpr[:, 1:]
    cut = f1 > x
    with np.errstate(divide="ignore", invalid="ignore"):
        t1 = np.where(cut, t0 + (t1 - t0) * (x - f0) / (f1 - f0), t1)
    f1 = np.where(cut, x, f1)
    raw = np.where(f0 < x, (f1 - f0) * (t0 + t1) / 2, 0.0).sum(1)
    lo, hi = x * x / 2, x
    return 0.5 * (1 + (raw - lo) / (hi - lo))


class Ranked:
    """One score on a variant set: tie groups in decreasing order as gene-by-group counts of positives and
    negatives, and the per-gene counts of selected positives and negatives (score >= cutoff)."""

    def __init__(self, y, s, gene, n_genes, cutoff):
        _, grp = np.unique(-s, return_inverse=True)
        shape = (n_genes, int(grp.max()) + 1)
        self.pos = sp.csr_matrix((y.astype(float), (gene, grp)), shape=shape).T.tocsr()
        self.neg = sp.csr_matrix(((~y).astype(float), (gene, grp)), shape=shape).T.tocsr()
        sel = s >= cutoff
        self.sel_pos = np.bincount(gene[y & sel], minlength=n_genes).astype(float)
        self.sel_neg = np.bincount(gene[~y & sel], minlength=n_genes).astype(float)

    def stats(self, gw):
        """Metrics for each row of gene weights gw (B x n_genes); enrichment as log(TP/FP)."""
        pos, neg = np.asarray(self.pos @ gw.T).T, np.asarray(self.neg @ gw.T).T
        tp, fp = np.cumsum(pos, 1), np.cumsum(neg, 1)
        P, N = tp[:, -1], fp[:, -1]
        auroc = (pos * (N[:, None] - fp + 0.5 * neg)).sum(1) / (P * N)
        with np.errstate(divide="ignore", invalid="ignore"):
            prec = np.where(tp + fp > 0, tp / (tp + fp), 0.0)
            enr = np.log(gw @ self.sel_pos) - np.log(gw @ self.sel_neg)
        return {"enrichment": enr, "auroc": auroc, "auprc": (pos * prec).sum(1) / P,
                "pauc": pauc_2d(tp / P[:, None], fp / N[:, None])}


def paired_boot(y, sa, sb, gene, ca, cb, n_boot, seed):
    """Observed values of a and b and bootstrap differences (a - b) of the four metrics."""
    _, gene = np.unique(gene, return_inverse=True)
    n_genes = int(gene.max()) + 1
    ra, rb = Ranked(y, sa, gene, n_genes, ca), Ranked(y, sb, gene, n_genes, cb)
    one = np.ones((1, n_genes))
    oa, ob = ra.stats(one), rb.stats(one)
    rng, diffs = np.random.default_rng(seed), {m: [] for m in METRICS}
    chunk = int(np.clip(CELLS // max(ra.pos.shape[0], rb.pos.shape[0]), 5, CHUNK))
    for start in range(0, n_boot, chunk):
        gw = rng.multinomial(n_genes, np.full(n_genes, 1 / n_genes), size=min(chunk, n_boot - start)).astype(float)
        a, b = ra.stats(gw), rb.stats(gw)
        for m in METRICS:
            diffs[m].append(a[m] - b[m])
    n_pos, n_neg = int(y.sum()), int((~y).sum())
    out = {}
    for m in METRICS:
        d = np.concatenate(diffs[m])
        d = d[np.isfinite(d)]
        o = oa[m][0] - ob[m][0]
        va, vb = oa[m][0], ob[m][0]
        if m == "enrichment":
            va, vb = np.exp(va) * n_neg / n_pos, np.exp(vb) * n_neg / n_pos
        out[m] = {"value_a": va, "value_b": vb, "diff": o, "se": float(d.std(ddof=1)),
                  "p_one": float(np.mean(np.sign(d) != np.sign(o))),
                  "p_two": float(min(1.0, 2 * min(np.mean(d <= 0), np.mean(d >= 0)))),
                  "lo": float(np.quantile(d, 0.025)), "hi": float(np.quantile(d, 0.975)), "n_boot": int(d.size)}
    return out, n_pos, n_neg, n_genes


# ------------------------------------------------------------------ part 2: pairs of the 18 methods
CAPTURED, LOCK = [], threading.Lock()
_original = C._pair_metric


def _capture(metric, y, sa, sb, a, b, resolver, n_boot, seed, group=None, totals=None, analytic=True,
             binary_labels=False, cuts=None):
    if metric.name == "enrichment":
        ca, cb = cuts or resolver.pair(a, b, metric.param)
        with LOCK:
            CAPTURED.append((a, b, np.asarray(y, bool), np.asarray(sa, float).copy(), np.asarray(sb, float).copy(),
                             ca, cb, np.asarray(group).copy()))
    return _original(metric, y, sa, sb, a, b, resolver, n_boot, seed, group=group, totals=totals,
                     analytic=analytic, binary_labels=binary_labels, cuts=cuts)


def _pair_job(args):
    k, n_boot = args
    a, b, y, sa, sb, ca, cb, group = CAPTURED[k]
    res, n_pos, n_neg, n_genes = paired_boot(y, sa, sb, group, ca, cb, n_boot, 1000 + k)
    return [{"method_a": a, "method_b": b, "metric": m, "n_pos": n_pos, "n_neg": n_neg, "n_genes": n_genes, **r}
            for m, r in res.items()]


# ------------------------------------------------------------------ part 3: CHIVES against the best other method
FRAMES = {}


def _chives_job(args):
    d, m, other, cuts, n_boot, seed = args
    y, gene, sc, so = FRAMES[d][0], FRAMES[d][1], FRAMES[d][2]["CHIVES"], FRAMES[d][2][other]
    res, n_pos, n_neg, n_genes = paired_boot(y, sc, so, gene, cuts[0], cuts[1], n_boot, seed)
    return {"dataset": d, "metric": m, "other": other, "n_pos": n_pos, "n_neg": n_neg, "n_genes": n_genes,
            **{{"value_a": "value_chives", "value_b": "value_other"}.get(k, k): v for k, v in res[m].items()}}


def main():
    paper, out = Path(sys.argv[1]), Path(sys.argv[2])
    n_pair_boot = int(sys.argv[3]) if len(sys.argv) > 3 else 1000
    n_chives_boot = int(sys.argv[4]) if len(sys.argv) > 4 else 10_000
    out.mkdir(parents=True, exist_ok=True)
    metrics = list(METRICS.values())
    chives = f"CHIVES={paper / 'fig5' / 'featmodel_vsm' / 'featmodel_vsm_scores.parquet'}:score"
    ms = paper_methods()

    if "1" in PARTS:
        gg.bench(ms, datasets=ALL, metrics=metrics, vs="none", merge="outer", out=out / "bench_outer",
                 figures=False)
        gg.bench([chives], datasets=ALL, metrics=metrics, vs="all", merge="inner", out=out / "bench_inner",
                 figures=False)
        print("part 1 done", flush=True)

    bundle = get_bundle(None)
    ctx = mp.get_context("fork")

    if "3" in PARTS:
        # part 3 first (fewer, longer jobs)
        res = pl.read_csv(out / "bench_inner" / "results.tsv", separator="\t", infer_schema_length=100_000)
        ref = {(r["dataset"], r["metric"], r["method"]): r for r in res.iter_rows(named=True)}
        methods = mreg.resolve([chives, ms], bundle)
        mdatas = [method_data(m, bundle) for m in methods]
        names = [m.name for m in methods]
        jobs = []
        for d in ALL:
            df = restrict_inner(build_frame(dreg.resolve([d], bundle)[0], mdatas, bundle, True), names)
            FRAMES[d] = (df["y"].to_numpy().astype(bool), df["gene"].to_numpy(),
                         {n: np.asarray(arrays(df, n, "s"), float) for n in names})
            for i, (m, key) in enumerate(METRICS.items()):
                ranked = sorted(names, key=lambda n: -ref[(d, key, n)]["value"])
                other = ranked[1] if ranked[0] == "CHIVES" else ranked[0]
                cut = ref.get((d, "enrichment@0.95", "CHIVES"))["cutoff"], ref[(d, "enrichment@0.95", other)]["cutoff"]
                jobs.append((d, m, other, cut, n_chives_boot, 7 + i))
            print(f"frame {d}: {FRAMES[d][0].size} variants", flush=True)
        with ctx.Pool(min(WORKERS, len(jobs))) as pool:
            rows = pool.map(_chives_job, jobs)
        for r in rows:
            key = METRICS[r["metric"]]
            r["bench_chives"] = ref[(r["dataset"], key, "CHIVES")]["value"]
            r["bench_other"] = ref[(r["dataset"], key, r["other"])]["value"]
            r["rank_chives"] = 1 + sum(ref[(r["dataset"], key, n)]["value"] > r["bench_chives"] for n in names)
            r["n_methods"] = len(names)
        pl.DataFrame(rows).write_csv(out / "chives_tests.tsv", separator="\t")
        FRAMES.clear()
        print("part 3 done", flush=True)

    if "2" in PARTS:
        # part 2
        C._pair_metric = _capture
        ms_list, _ = api._methods(ms, None, bundle)
        pmdatas = [api.method_data(m, bundle) for m in ms_list]
        all_rows = []
        for d in CORE9:
            CAPTURED.clear()
            C.run(pmdatas, api.dreg.resolve(d, bundle), api.parse_metrics("enrichment@0.95"), bundle, merge="h2h")
            CAPTURED.sort(key=lambda t: (t[0], t[1]))
            with ctx.Pool(min(WORKERS, len(CAPTURED))) as pool:
                for rows in pool.imap_unordered(_pair_job, [(k, n_pair_boot) for k in range(len(CAPTURED))]):
                    all_rows += [{"dataset": d, **r} for r in rows]
            print(f"part 2 {d}: {len(CAPTURED)} pairs", flush=True)
            pl.DataFrame(all_rows).write_csv(out / "pairs.tsv", separator="\t")
    print("done", flush=True)


if __name__ == "__main__":
    main()
