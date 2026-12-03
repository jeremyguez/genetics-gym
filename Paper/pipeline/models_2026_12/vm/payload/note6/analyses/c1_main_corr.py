"""Per-gene within-gene Spearman correlations with the main text's definitions (Fig. 4, Supp. Table 1).

Data: the GeneticsGym 2026.10.2 bundle (full universe + core benchmarks), as used by the main figures.
Universe: rows scored by all 18 methods with a gnomAD new-cohort expectation (sample-level split, Supplementary
Note 5); ClinVar labels are those of balanced ClinVar. Features: the 44
annotations of Fig. 4 (all mechanistic features except mu_snp, the BLOSUM scores and initiator methionine).
A correlation is defined in a gene with >= 10 complete rows and both columns varying,
as in geneticsgym.analyses.explain; we also keep, per gene and feature, the number of complete rows and
whether the feature is constant, so that the gene matrix can tell "no contrast" from "no data".

A uniform random score is added as a 19th column (the null), and the same pass stores, per gene, the
within-gene top-5% gnomAD observed/expected counts of every score and of every feature used alone.

Outputs (results/):
  c1_corr.parquet        gene, vsm, 44 features  (NaN where undefined)
  c1_status.parquet      gene, feature, n_complete, constant
  c1_counts.parquet      gene, score, obs, exp, obs_top, exp_top, obs_cov, exp_cov, n_pos, n_neg, pos_top, neg_top
  c1_gene_props.parquet  gene, n, plddt_sd, rsasa_sd, plddt_mean, frac_disordered (plddt < 50), reference
                         amino-acid class fractions
"""

from __future__ import annotations

import json
import os
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.compute as pc
import pyarrow.dataset as ds

from common import OUT

GG = OUT.parents[3]
sys.path.insert(0, os.environ.get("GGYM_SRC", str(GG / "genetics-gym" / "src")))
from geneticsgym.metrics.depletion import topq_weights  # noqa: E402

# same values as geneticsgym.analyses.explain (not imported: it pulls the bundle machinery)
FIG4_EXCLUDED = {"mu_snp", "blosum45", "blosum62", "blosum80", "initiator_methionine"}
MIN_GENE_ROWS = 10


def _midranks(x: np.ndarray, g: np.ndarray) -> np.ndarray:
    """Within-gene average ranks (1-based), ties sharing their mean rank."""
    order = np.lexsort((x, g))
    xs, gs = x[order], g[order]
    n = xs.size
    gstart = np.ones(n, dtype=bool)
    gstart[1:] = gs[1:] != gs[:-1]
    gfirst = np.flatnonzero(gstart)
    gidx = np.cumsum(gstart) - 1
    tstart = gstart.copy()
    tstart[1:] |= xs[1:] != xs[:-1]
    tfirst = np.flatnonzero(tstart)
    tlast = np.append(tfirst[1:], n) - 1
    tid = np.cumsum(tstart) - 1
    out = np.empty(n)
    out[order] = (tfirst[tid] + tlast[tid]) / 2.0 - gfirst[gidx] + 1.0
    return out

BUNDLE = Path(os.environ.get("GGYM_BUNDLE", GG / "ggym_data/2026.10.2"))
UNIVERSE = sorted((BUNDLE / "full/universe").glob("*.parquet"))
BENCH = BUNDLE / "core/benchmarks.parquet"
GENE_ID = pd.read_parquet(BUNDLE / "core/genes.parquet").set_index("gene").ensg
TRACKING = Path(os.environ.get("FIG4_TRACKING",
                               GG / "genetics-gym-paper/Paper/revision_figures/run/current/fig4/features/tracking.tsv"))
KEY = ["chrom", "pos", "ref", "alt", "gene"]
VEPS = ["AM", "popEVE", "mpc", "MisFit_S", "MisFit_D", "gmvp", "mcap", "PAI3D", "cpt", "esm1b", "ESM_1v", "EVE",
        "gpn_msa", "cadd", "polyphen", "sift", "REVEL", "phylop"]
SCORE_COLS = VEPS + ["Random"]
FEATS = sorted(json.loads((BUNDLE / "full/manifest.json").read_text())["features"])
FEATS = [f for f in FEATS if f not in FIG4_EXCLUDED]
assert len(FEATS) == 44, len(FEATS)
tr = pd.read_csv(TRACKING, sep="\t")
SIGN = {f: (-1.0 if v < 0 else 1.0) for f, v in tr.groupby("feature").tracking_signed.mean().items()}
Q = 0.95

def centred_ranks(x, g, ng):
    r = _midranks(x, g)
    cnt = np.maximum(np.bincount(g, minlength=ng), 1)
    d = r - (np.bincount(g, r, ng) / cnt)[g]
    return d, np.bincount(g, d * d, ng)


def one_chrom(path):
    flt = pc.field("gnomad_exp").is_valid()
    for v in VEPS:
        flt &= pc.field(v).is_valid()
    d = ds.dataset(path).to_table(columns=KEY + VEPS + ["gnomad_obs", "gnomad_exp"] + FEATS, filter=flt).to_pandas()
    d = d[np.isfinite(d[VEPS + ["gnomad_exp"]].to_numpy(np.float64)).all(axis=1)].reset_index(drop=True)
    if d.empty:
        return None
    c = d.chrom.iloc[0]
    cv = ds.dataset(BENCH).to_table(columns=["pos", "ref", "alt", "gene", "y__clinvar_balanced"],
                                    filter=(pc.field("chrom") == c) & pc.field("y__clinvar_balanced").is_valid()
                                    ).to_pandas().drop_duplicates(["pos", "ref", "alt", "gene"])
    d = d.merge(cv, on=["pos", "ref", "alt", "gene"], how="left")
    d["ensg"] = GENE_ID.reindex(d.gene.to_numpy()).to_numpy()
    d = d.rename(columns={"gnomad_obs": "observed_gnomad_new", "gnomad_exp": "expected_gnomad_new",
                          "y__clinvar_balanced": "is_pos_clinvar"})
    d["Random"] = np.random.default_rng(int.from_bytes(c.encode(), "little") % 2**32).random(len(d))
    code, uniq = pd.factorize(d.ensg)
    g = code.astype(np.int64)
    ng = len(uniq)
    cnt = np.bincount(g, minlength=ng)

    S = d[SCORE_COLS].to_numpy(np.float64)
    F = d[FEATS].to_numpy(np.float64)
    corr = np.full((len(SCORE_COLS), ng, len(FEATS)), np.nan)
    ncomp = np.zeros((ng, len(FEATS)), np.int64)
    const = np.zeros((ng, len(FEATS)), bool)
    patterns = {}
    for j in range(len(FEATS)):
        patterns.setdefault(np.isfinite(F[:, j]).tobytes(), []).append(j)
    for key, cols in patterns.items():
        ok = np.frombuffer(key, dtype=bool)
        rows = np.flatnonzero(ok)
        if rows.size == 0:
            continue
        gg = g[rows]
        n = np.bincount(gg, minlength=ng)
        Ds, Vs = zip(*(centred_ranks(S[rows, i], gg, ng) for i in range(len(SCORE_COLS))))
        for j in cols:
            df_, vf = centred_ranks(F[rows, j], gg, ng)
            ncomp[:, j] = n
            const[:, j] = (n >= MIN_GENE_ROWS) & (vf <= 0)
            for i in range(len(SCORE_COLS)):
                cov = np.bincount(gg, Ds[i] * df_, ng)
                good = (n >= MIN_GENE_ROWS) & (Vs[i] > 0) & (vf > 0)
                corr[i, good, j] = cov[good] / np.sqrt(Vs[i][good] * vf[good])

    corr_df = pd.concat([pd.DataFrame(corr[i], columns=FEATS).assign(gene=uniq, vsm=v)
                         for i, v in enumerate(SCORE_COLS)], ignore_index=True)
    status = pd.DataFrame({"gene": np.repeat(uniq, len(FEATS)), "feature": np.tile(FEATS, ng),
                           "n_complete": ncomp.ravel(), "constant": const.ravel()})

    obs = d.observed_gnomad_new.fillna(0).to_numpy(float)
    exp = d.expected_gnomad_new.to_numpy(float)
    pos = d.is_pos_clinvar.eq(True).to_numpy(float)
    neg = d.is_pos_clinvar.eq(False).to_numpy(float)
    base = {"gene": uniq, "obs": np.bincount(g, obs, ng), "exp": np.bincount(g, exp, ng),
            "n_pos": np.bincount(g, pos, ng), "n_neg": np.bincount(g, neg, ng)}
    counts = []
    for name, v in [(c_, S[:, i]) for i, c_ in enumerate(SCORE_COLS)] + \
                   [(f"feat:{f}", SIGN.get(f, 1.0) * F[:, j]) for j, f in enumerate(FEATS)]:
        w = topq_weights(v, Q, g)
        ok = np.isfinite(v)
        counts.append(pd.DataFrame({**base, "score": name,
                                    "obs_top": np.bincount(g, w * obs, ng), "exp_top": np.bincount(g, w * exp, ng),
                                    "obs_cov": np.bincount(g, ok * obs, ng), "exp_cov": np.bincount(g, ok * exp, ng),
                                    "pos_top": np.bincount(g, w * pos, ng), "neg_top": np.bincount(g, w * neg, ng)}))

    pl_ = d.plddt.to_numpy(float)
    rs = d.rsasa.to_numpy(float)

    def gstd(x):
        ok = np.isfinite(x)
        n = np.bincount(g[ok], minlength=ng)
        s1 = np.bincount(g[ok], x[ok], ng)
        s2 = np.bincount(g[ok], x[ok] ** 2, ng)
        mean = s1 / np.maximum(n, 1)
        var = s2 / np.maximum(n, 1) - mean ** 2
        return np.where(n >= MIN_GENE_ROWS, np.sqrt(np.clip(var, 0, None)), np.nan), np.where(n > 0, mean, np.nan), n

    psd, pmean, pn = gstd(pl_)
    rsd, _, _ = gstd(rs)
    okp = np.isfinite(pl_)
    props = pd.DataFrame({"gene": uniq, "n": cnt, "plddt_sd": psd, "rsasa_sd": rsd, "plddt_mean": pmean,
                          "frac_disordered": np.bincount(g[okp], (pl_[okp] < 50).astype(float), ng)
                          / np.maximum(pn, 1)})
    for k in ["nonpolar_neutral", "polar_neutral", "charged", "aromatic"]:
        x = d[k].to_numpy(float)
        ok = np.isfinite(x)
        props[f"frac_{k}"] = np.bincount(g[ok], x[ok], ng) / np.maximum(np.bincount(g[ok], minlength=ng), 1)
    print(f"{c}: {len(d):,} rows, {ng:,} genes, {len(patterns)} feature patterns", flush=True)
    return corr_df, status, pd.concat(counts, ignore_index=True), props


if __name__ == "__main__":
    print("orientation of features used alone (-1 = lower is predicted deleterious):",
          {f: int(s) for f, s in SIGN.items() if s < 0}, flush=True)
    with Pool(int(os.environ.get("C1_WORKERS", "1"))) as pool:
        res = [r for r in pool.map(one_chrom, UNIVERSE, chunksize=1) if r is not None]
    names = ["c1_corr", "c1_status", "c1_counts", "c1_gene_props"]
    for k, name in enumerate(names):
        df = pd.concat([r[k] for r in res], ignore_index=True)
        df.to_parquet(OUT / f"{name}.parquet")
        print(f"{name}: {df.shape}", flush=True)
