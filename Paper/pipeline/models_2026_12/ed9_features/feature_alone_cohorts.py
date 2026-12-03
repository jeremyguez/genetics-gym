"""Within-gene top-5% enrichment of each feature used alone, and of each method, on DDD and SCHEMA (Extended Data
Fig. 9b of manuscript v3).

Same definitions as gdoc_scripts/fig4_alt/t3_labels.py (DDD and balanced ClinVar, Fig. 4c): rows of the bundle
scored by all 18 methods; top 5% taken within each gene over these rows, ties sharing a fractional weight; features
oriented as the methods use them (sign of their mean tracking); enrichment = (cases in top / cases) / (controls in
top / controls). Only the reading is rewritten to use less memory (one float32 column at a time, labels joined on an
integer key). Balanced ClinVar is counted again so that the DDD and balanced ClinVar counts can be compared with
t3_counts.parquet (--check). These counts do not depend on the model of the expected counts. Run on a VM: one
chromosome needs several GB.

Output: OUT/feature_alone_counts.parquet (chrom, label, score, pos_top, neg_top, n_pos, n_neg), one row per
chromosome, and OUT/feature_alone_enrichment.tsv.

Usage: python feature_alone_cohorts.py --bundle BUNDLE --tracking tracking.tsv --check t3_counts.parquet -o OUT
"""

import argparse
import json
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.dataset as ds

VEPS = ["AM", "popEVE", "mpc", "MisFit_S", "MisFit_D", "gmvp", "mcap", "PAI3D", "cpt", "esm1b", "ESM_1v", "EVE",
        "gpn_msa", "cadd", "polyphen", "sift", "REVEL", "phylop"]
EXCLUDED = {"mu_snp", "blosum45", "blosum62", "blosum80", "initiator_methionine"}
LABELS = ["y__dd", "y__clinvar_balanced", "y__schema"]
BASES = ["A", "C", "G", "T"]
Q = 0.95
BENCH, FEATS, SIGN = None, None, None  # set by setup()


def setup(bundle: str, tracking: str):
    global BENCH, FEATS, SIGN
    b = Path(bundle)
    BENCH = b / "core/benchmarks.parquet"
    FEATS = [f for f in sorted(json.loads((b / "full/manifest.json").read_text())["features"]) if f not in EXCLUDED]
    assert len(FEATS) == 44, len(FEATS)
    tr = pd.read_csv(tracking, sep="\t")
    SIGN = {f: (-1.0 if v < 0 else 1.0) for f, v in tr.groupby("feature").tracking_signed.mean().items()}
    return sorted((b / "full/universe").glob("*.parquet"))


def topq_weights(s, q, gene):
    """Within-gene top-(1 - q) selection weights, the straddling tie group sharing a fractional weight (as
    geneticsgym.metrics.depletion.topq_weights, whose sort kernel fails on some chromosomes here)."""
    w = np.zeros(s.size)
    ok = np.flatnonzero(np.isfinite(s))
    if ok.size == 0:
        return w
    g, neg = gene[ok], -s[ok]
    order = np.lexsort((neg, g))
    gs, ss = g[order], neg[order]
    gstart = np.ones(gs.size, bool)
    gstart[1:] = gs[1:] != gs[:-1]
    gidx = np.cumsum(gstart) - 1
    gfirst = np.flatnonzero(gstart)
    gcount = np.diff(np.append(gfirst, gs.size))
    tstart = gstart.copy()
    tstart[1:] |= ss[1:] != ss[:-1]
    tidx = np.cumsum(tstart) - 1
    tfirst = np.flatnonzero(tstart)
    tsize = np.diff(np.append(tfirst, gs.size))
    seen = (tfirst - gfirst[gidx[tfirst]])[tidx]
    w[ok[order]] = np.clip(((1 - q) * gcount[gidx] - seen) / tsize[tidx], 0.0, 1.0)
    return w


def keys(tbl) -> np.ndarray:
    """One integer per (gene, pos, ref, alt)."""
    code = lambda name: pc.fill_null(pc.index_in(tbl[name], value_set=pa.array(BASES, tbl[name].type)),  # noqa: E731
                                     -1).to_numpy().astype(np.int64)
    ref, alt = code("ref"), code("alt")
    assert ref.min() >= 0 and alt.min() >= 0, "allele not in ACGT"
    gene = tbl["gene"].to_numpy().astype(np.int64)
    pos = tbl["pos"].to_numpy().astype(np.int64)
    assert gene.min() >= 0 and pos.max() < 2 ** 28
    return (gene << 32) | (pos << 4) | (ref << 2) | alt


def one_chrom(path):
    flt = pc.field(VEPS[0]).is_valid()
    for v in VEPS[1:]:
        flt &= pc.field(v).is_valid()
    tbl = ds.dataset(path).to_table(columns=["chrom", "pos", "ref", "alt", "gene"] + VEPS + FEATS, filter=flt)
    col = lambda name: tbl[name].to_numpy().astype(np.float64)  # noqa: E731
    keep = np.ones(tbl.num_rows, bool)
    for v in VEPS:
        keep &= np.isfinite(col(v))
    if not keep.all():
        tbl = tbl.filter(keep)
    if tbl.num_rows == 0:
        return None
    c = tbl["chrom"][0].as_py()
    uk = keys(tbl)
    assert np.unique(uk).size == uk.size, "duplicated variant-gene rows"
    lab = ds.dataset(BENCH).to_table(columns=["pos", "ref", "alt", "gene"] + LABELS, filter=pc.field("chrom") == c)
    lk = keys(lab)
    order = np.argsort(lk, kind="stable")
    lk = lk[order]
    assert np.unique(lk).size == lk.size, "duplicated benchmark rows"
    at = np.searchsorted(lk, uk).clip(max=lk.size - 1)
    hit = lk[at] == uk
    ys = {}
    for L in LABELS:
        v = lab[L].to_pandas().to_numpy(dtype=object)[order][at]
        ys[L] = ((hit & (v == True)).astype(float), (hit & (v == False)).astype(float))  # noqa: E712
    g = pd.factorize(tbl["gene"].to_numpy())[0].astype(np.int64)
    rows = []
    for name, sign in [(m, 1.0) for m in VEPS] + [(f, SIGN.get(f, 1.0)) for f in FEATS]:
        v = sign * col(name)
        w = topq_weights(v, Q, g)
        ok = np.isfinite(v)
        for L, (pos, neg) in ys.items():
            rows.append({"chrom": c, "label": L, "score": name if name in VEPS else f"feat:{name}",
                         "pos_top": float((w * pos).sum()), "neg_top": float((w * neg).sum()),
                         "n_pos": float((ok * pos).sum()), "n_neg": float((ok * neg).sum())})
    print(f"{c}: {tbl.num_rows:,} rows, " + ", ".join(f"{L} {int(p.sum())}/{int(n.sum())}" for L, (p, n) in ys.items()),
          flush=True)
    return pd.DataFrame(rows)


def check(out: Path, t3: str):
    new = pd.read_parquet(out / "feature_alone_counts.parquet")
    old = pd.read_parquet(t3)
    both = old.merge(new, on=["chrom", "label", "score"], suffixes=("_old", ""))
    assert len(both) == len(old), (len(both), len(old))
    worst = max(float((both[k] - both[k + "_old"]).abs().max()) for k in ("pos_top", "neg_top", "n_pos", "n_neg"))
    print(f"DDD and balanced ClinVar counts against {t3}: {len(both)} rows, largest difference {worst:.2e}")
    c = new.groupby(["label", "score"])[["pos_top", "neg_top", "n_pos", "n_neg"]].sum()
    c["enrichment"] = (c.pos_top / c.n_pos) / (c.neg_top / c.n_neg)
    se = np.sqrt(1 / c.pos_top - 1 / c.n_pos + 1 / c.neg_top - 1 / c.n_neg)
    c["ci_low"], c["ci_high"] = np.exp(np.log(c.enrichment) - 1.96 * se), np.exp(np.log(c.enrichment) + 1.96 * se)
    c.reset_index().to_csv(out / "feature_alone_enrichment.tsv", sep="\t", index=False)
    print(c.groupby(level=0)[["n_pos", "n_neg"]].max())
    assert worst < 1e-6, worst


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--bundle", required=True)
    ap.add_argument("--tracking", required=True)
    ap.add_argument("--check", required=True)
    ap.add_argument("--workers", type=int, default=23)
    ap.add_argument("-o", "--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    files = setup(a.bundle, a.tracking)
    with Pool(a.workers, initializer=setup, initargs=(a.bundle, a.tracking)) as pool:
        res = [r for r in pool.imap_unordered(one_chrom, files) if r is not None]
    pd.concat(res, ignore_index=True).to_parquet(out / "feature_alone_counts.parquet")
    check(out, a.check)
