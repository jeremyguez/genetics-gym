"""Shared helpers for the Supplementary Note 4 robustness analyses.

Reproduces the gene-level pipeline of Emily's final_pca.ipynb (zero-fill, PhyloP dropped,
mean over VEPs, standardise, PCA) and adds comparison utilities.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.stats import rankdata
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parent.parent
DROPBOX = ROOT / "dropbox"
CORR = DROPBOX / "vsm_mech_correlations" / "mech_vsm_gene_corr.tsv"
OUT = Path(__file__).resolve().parent / "results"
OUT.mkdir(exist_ok=True)

N_PCS = 5
GO_MIN_GENES = 100

VSM_NAMES = {'AM_score': 'AlphaMissense', 'ESM_1v': 'ESM-1v', 'EVE': 'EVE', 'MisFit_D_score': 'MisFit-D',
             'MisFit_S_score': 'MisFit-S', 'cadd_score': 'CADD', 'cpt_score': 'CPT', 'esm1b': 'ESM-1b',
             'gmvp_score': 'gMVP', 'gpn_msa_score': 'GPN-MSA', 'mcap_score': 'M-CAP', 'mpc_score': 'MPC',
             'phylop': 'PhyloP', 'polyphen_score': 'PolyPhen', 'popEVE': 'popEVE', 'score_PAI3D': 'PAI3D',
             'sift_score': 'SIFT'}


def load_raw() -> pd.DataFrame:
    """(gene, vsm) x feature within-gene correlations, NaN where missing."""
    raw = pd.read_csv(CORR, sep="\t").set_index(["gene", "vsm"])
    return raw.rename(index=VSM_NAMES, level="vsm")


def gene_matrix(raw: pd.DataFrame, drop_vsms=("PhyloP",), fill: str = "zero") -> pd.DataFrame:
    """Gene x feature matrix averaged over VEPs. fill: zero (Emily), mean, or none."""
    sub = raw.drop(index=list(drop_vsms), level="vsm") if drop_vsms else raw
    if fill == "zero":
        return sub.fillna(0.0).groupby(level="gene").mean()
    avg = sub.groupby(level="gene").mean()
    if fill == "mean":
        return avg.fillna(avg.mean())
    return avg


def pca(frame: pd.DataFrame, n: int | None = None):
    """Standardised PCA; returns (loadings features x PCs, scores genes x PCs, explained ratio)."""
    X = StandardScaler().fit_transform(frame.to_numpy(float))
    p = PCA(n_components=n).fit(X)
    names = [f"PC{i + 1}" for i in range(p.n_components_)]
    load = pd.DataFrame(p.components_.T, index=frame.columns, columns=names)
    scores = pd.DataFrame(p.transform(X), index=frame.index, columns=names)
    return load, scores, pd.Series(p.explained_variance_ratio_, index=names)


def match(ref: pd.DataFrame, alt: pd.DataFrame, n: int = N_PCS, window: int = 10) -> pd.DataFrame:
    """Hungarian match of the first n reference PCs onto the first `window` alternative PCs
    (shared features only); |cosine| per reference PC and the matched alternative PC."""
    feats = ref.index.intersection(alt.index)
    R = ref.loc[feats].iloc[:, :n].to_numpy()
    A = alt.loc[feats].iloc[:, :window].to_numpy()
    R = R / np.linalg.norm(R, axis=0)
    A = A / np.linalg.norm(A, axis=0)
    sim = R.T @ A
    rows, cols = linear_sum_assignment(-np.abs(sim))
    return pd.DataFrame({"matched": [alt.columns[c] for c in cols], "abs_cos": np.abs(sim[rows, cols]),
                         "sign": np.sign(sim[rows, cols])}, index=ref.columns[:n])


def subspace_similarity(ref: pd.DataFrame, alt: pd.DataFrame, n: int = N_PCS) -> float:
    """Mean squared canonical correlation between the two n-dimensional loading subspaces (1 = same)."""
    feats = ref.index.intersection(alt.index)
    Q1, _ = np.linalg.qr(ref.loc[feats].iloc[:, :n].to_numpy())
    Q2, _ = np.linalg.qr(alt.loc[feats].iloc[:, :n].to_numpy())
    return float((np.linalg.svd(Q1.T @ Q2, compute_uv=False) ** 2).mean())


def load_go(genes: pd.Index, min_genes: int = GO_MIN_GENES) -> dict[str, np.ndarray]:
    """BP + MF GO terms with >= min_genes genes in `genes`; values are integer positions in `genes`."""
    go = pd.read_csv(DROPBOX / "reference_data" / "uniprot_go_ensg.tsv", sep="\t")
    go = go[go.aspect.isin(["BP", "MF"])][["ensg", "go_id"]].drop_duplicates()
    pos = pd.Series(np.arange(len(genes)), index=genes)
    go = go[go.ensg.isin(genes)]
    out = {}
    for go_id, s in go.groupby("go_id")["ensg"]:
        idx = pos.reindex(s.unique()).dropna().astype(int).to_numpy()
        if idx.size >= min_genes:
            out[go_id] = idx
    return out


def go_names() -> pd.Series:
    go = pd.read_csv(DROPBOX / "reference_data" / "uniprot_go_ensg.tsv", sep="\t")
    go = go.drop_duplicates("go_id")
    return go.set_index("go_id")["go"].str.replace(r"\s*\[GO:\d+\]$", "", regex=True)


def go_z(values: pd.DataFrame, terms: dict[str, np.ndarray]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Closed-form rank-sum z (as in the note) and AUC for every term x column of `values`
    (rows aligned with the gene index used to build `terms`)."""
    N = len(values)
    z, auc = {}, {}
    for c in values.columns:
        r = rankdata(values[c].to_numpy())
        zc, ac = {}, {}
        for t, idx in terms.items():
            n = idx.size
            R = r[idx].sum()
            zc[t] = (R - n * (N + 1) / 2) / np.sqrt(n * (N - n) * (N + 1) / 12)
            ac[t] = (R - n * (n + 1) / 2) / (n * (N - n))
        z[c], auc[c] = pd.Series(zc), pd.Series(ac)
    return pd.DataFrame(z), pd.DataFrame(auc)


def gene_properties(genes: pd.Index) -> pd.DataFrame:
    """Gene-level covariates from Emily's ensg_filters.tsv and disorder proportions."""
    gf = pd.read_csv(DROPBOX / "filter_files" / "ensg_filters.tsv", sep="\t", low_memory=False)
    dis = pd.read_csv(DROPBOX / "reference_data" / "disorder_proportions.tsv", sep="\t")
    gf = gf.merge(dis, how="left", on="uniprot_id")

    def quart(prefix):
        cols = [c for c in gf.columns if c.startswith(prefix)]
        cols = sorted(cols, key=lambda c: int(c.split("_q")[1][0]))
        q = gf[cols].notna().to_numpy() @ np.arange(1, len(cols) + 1)
        return np.where(q == 0, np.nan, q)

    out = pd.DataFrame({
        "ensg": gf.ensg,
        "disorder_prop": gf.get("proportion_disordered"),
        "disorder_q": quart("proportion_disordered_q"),
        "length_q": quart("protein_length_q"),
        "neff_q": quart("neff_q"),
        "constraint_top10": gf.constraint_top_10.eq(True),
        "constraint_top20": gf.constraint_top_20.eq(True),
        "surface": gf.surface_protein.eq(True),
        "kinase": gf.kinase.eq(True),
        "gpcr": gf.gcpr.eq(True),
        "enzyme": gf.enzyme.eq(True),
        "dominant": gf.dominant.eq(True),
        "recessive": gf.recessive.eq(True),
        "repeat_gt10": gf.gt_10_percent_repeat.eq(True),
        **{f"cath_{k}": gf[f"CATH_class_{k}"].eq(True) for k in ["1", "2", "3", "4", "6", "None"]},
    })
    num = out.drop(columns="ensg").astype(float)
    num["ensg"] = out.ensg
    return num.groupby("ensg").mean().reindex(genes)
