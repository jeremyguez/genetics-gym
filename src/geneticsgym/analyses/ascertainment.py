"""``ascertainment``: gene-level ascertainment of a benchmark (Extended Data Fig. 3 of the manuscript).

* gene_table        per gene: universe missense rows, cases / controls of each dataset, PubMed articles
                    linked to the gene (all, and ``focused``: articles linking at most ten human genes;
                    NCBI gene2pubmed snapshot of the manuscript), LOEUF and s_het
* concentration     cumulative share of cases across genes ranked by their number of cases
* heatmap           mean cases per gene by LOEUF quintile x publication quintile, relative to the mean
* gene_baselines    enrichment at the top 5% of variants of scores that only know the gene
                    (publications, LOEUF), the selection spread over the gene's universe rows, with a 95% CI
                    from 10,000 resamplings of the genes
* gene_baselines_paired  per dataset, publication-count over LOEUF enrichment, paired on the same resamplings
                    (95% CI, two-sided P)
* method_attention  per method: Spearman and partial Spearman across genes between its gene-mean score and
                    the publication count (given LOEUF) and LOEUF (given the publication count), and its
                    enrichment on ClinVar divided by its within-gene enrichment on balanced ClinVar
"""

from __future__ import annotations

import gzip
from importlib import resources as ir

import numpy as np
import polars as pl
from scipy.stats import rankdata, spearmanr

from geneticsgym.analyses.common import Result, text_table
from geneticsgym.data.bundle import Bundle
from geneticsgym.log import info
from geneticsgym.methods.aligned import MethodData, load_universes, universe_genes

DATASETS = {"clinvar": "ClinVar", "dd": "DDD", "asd": "ASD", "chd": "CHD", "asc": "ASC", "schema": "SCHEMA",
            "epi25": "Epi25", "genebass": "Genebass"}
BALANCED_LABEL = "ClinVar balanced"
FOCUSED_MAX_GENES = 10


def publications() -> pl.DataFrame:
    """PubMed articles per gene (ensg, pubs_all, pubs_focused), as used in the manuscript."""
    raw = ir.files("geneticsgym.data").joinpath("resources/gene_publications.tsv.gz").read_bytes()
    return pl.read_csv(gzip.decompress(raw), separator="\t")


def gene_table(bundle: Bundle, datasets: dict[str, str]) -> pl.DataFrame:
    genes = bundle.genes.select("gene", "ensg", pl.col("loeuf").alias("LOEUF"), pl.col("shet").alias("SHET"))
    n_var = np.bincount(universe_genes(bundle)[universe_genes(bundle) >= 0], minlength=genes.height)
    cols = [f"y__{d}" for d in datasets]
    lab = bundle.scan_benchmarks().select("gene", *cols).filter(pl.col("gene").is_not_null()).collect()
    counts = lab.group_by("gene").agg(
        [c for d, y in zip(datasets, cols)
         for c in (pl.col(y).cast(pl.Int64).sum().alias(f"{d}_case"),
                   (pl.col(y).is_not_null() & ~pl.col(y).fill_null(True)).cast(pl.Int64).sum().alias(f"{d}_ctrl"))])
    return (genes.with_columns(pl.Series("n_var", n_var[genes["gene"].to_numpy()]))
            .join(counts, on="gene", how="left")
            .join(publications(), on="ensg", how="left")
            .with_columns(pl.col("pubs_all", "pubs_focused").fill_null(0),
                          *[pl.col(f"{d}_{k}").fill_null(0) for d in datasets for k in ("case", "ctrl")])
            .filter(pl.col("n_var") > 0))


def concentration(g: pl.DataFrame, labels: dict[str, str]) -> pl.DataFrame:
    out = []
    for ds, lab in labels.items():
        x = np.sort(g[f"{ds}_case"].to_numpy())[::-1]
        x = x[x > 0]
        out.append(pl.DataFrame({"dataset": lab, "n_genes": np.arange(1, len(x) + 1),
                                 "cum_share": np.cumsum(x) / x.sum()}))
    return pl.concat(out)


def heatmap(g: pl.DataFrame, labels: dict[str, str]) -> pl.DataFrame:
    s = g.drop_nulls("LOEUF").with_columns(
        loeuf_q=(pl.col("LOEUF").rank("ordinal") * 5 / pl.len()).ceil().cast(pl.Int64),
        pub_q=(pl.col("pubs_focused").rank("ordinal") * 5 / pl.len()).ceil().cast(pl.Int64))
    out = []
    for ds, lab in labels.items():
        overall = s[f"{ds}_case"].mean()
        out.append(s.group_by("loeuf_q", "pub_q").agg(rel=pl.col(f"{ds}_case").mean() / overall, n_genes=pl.len())
                   .with_columns(dataset=pl.lit(lab)))
    return pl.concat(out)


GENE_SCORES = (("pubs_focused", True, "Publications"), ("LOEUF", False, "Constraint (LOEUF)"))
N_BOOT = 10_000


def top_fraction(g: pl.DataFrame, score: str, descending: bool, q: float = 0.05) -> np.ndarray:
    """Share of each gene's rows in the top q of variants ranked by a gene-level score (the boundary gene taken in
    part; 0 for genes without the score)."""
    d = g.with_row_index("_i").filter(pl.col(score).is_not_null()).sort(score, descending=descending,
                                                                        maintain_order=True)
    nv = d["n_var"].to_numpy().astype(float)
    cum = np.cumsum(nv)
    frac = np.zeros(g.height)
    frac[d["_i"].to_numpy()] = np.clip((q * nv.sum() - (cum - nv)) / nv, 0, 1)
    return frac


def gene_score_enrichment(g: pl.DataFrame, score: str, ds: str, descending: bool, q: float = 0.05) -> float:
    """Enrichment of the top q of variants ranked by a gene-level score (the boundary gene taken in part)."""
    frac, has = top_fraction(g, score, descending, q), g[score].is_not_null().to_numpy()
    case, ctrl = g[f"{ds}_case"].to_numpy() * has, g[f"{ds}_ctrl"].to_numpy() * has
    return float(((frac * case).sum() / case.sum()) / ((frac * ctrl).sum() / ctrl.sum()))


def baselines(g: pl.DataFrame, labels: dict[str, str], n_boot: int = N_BOOT, seed: int = 0) -> pl.DataFrame:
    """Enrichment of the gene-level scores, with a 95% CI from ``n_boot`` resamplings of the genes (the scores
    select whole genes, so variants of a gene do not vary independently); the ranking is kept fixed."""
    return bootstrap_baselines(g, labels, n_boot, seed)[0]


def bootstrap_baselines(g: pl.DataFrame, labels: dict[str, str], n_boot: int = N_BOOT,
                        seed: int = 0) -> tuple[pl.DataFrame, pl.DataFrame]:
    """``baselines`` and, on the same resamplings, the paired comparison of the two gene-level scores on each
    dataset: the ratio of the publication-count enrichment to the LOEUF one, its 95% CI and a two-sided P value
    (twice the share of resamplings on the other side of 1)."""
    keys, cols = [], []
    for ds, lab in labels.items():
        for score, desc, slab in GENE_SCORES:
            frac, has = top_fraction(g, score, desc), g[score].is_not_null().to_numpy()
            case, ctrl = g[f"{ds}_case"].to_numpy() * has, g[f"{ds}_ctrl"].to_numpy() * has
            keys.append((lab, slab))
            cols += [frac * case, case, frac * ctrl, ctrl]
    v = np.column_stack(cols).astype(float)

    def enrichment(sums: np.ndarray) -> np.ndarray:
        """NaN when undefined in a resampling (no case or no control), which leaves the CI undefined."""
        tp, pos, fp, neg = (sums[..., k::4] for k in range(4))
        with np.errstate(divide="ignore", invalid="ignore"):
            return (tp / pos) / (fp / neg)

    rng, n, reps = np.random.default_rng(seed), g.height, []
    for k in np.diff(np.r_[0:n_boot:1000, n_boot]):
        reps.append(enrichment(rng.multinomial(n, np.full(n, 1 / n), size=k).astype(float) @ v))
    reps = np.vstack(reps)
    lo, hi = np.quantile(reps, [0.025, 0.975], axis=0)
    est = enrichment(v.sum(0))
    single = pl.DataFrame([{"dataset": lab, "score": slab, "enrichment": float(e), "ci_low": float(a),
                            "ci_high": float(b)} for (lab, slab), e, a, b in zip(keys, est, lo, hi)])
    k = len(GENE_SCORES)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio, r = est[0::k] / est[1::k], reps[:, 0::k] / reps[:, 1::k]
    rlo, rhi = np.quantile(r, [0.025, 0.975], axis=0)
    p = np.minimum(1.0, 2 * np.minimum((r <= 1).mean(0), (r >= 1).mean(0)))
    paired = pl.DataFrame({"dataset": [lab for lab, _ in keys[0::k]], "ratio": ratio, "ci_low": rlo,
                           "ci_high": rhi, "p_value": p})
    return single, paired


def partial_spearman(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> float:
    rx, ry, rz = (rankdata(v) for v in (x, y, z))
    A = np.c_[np.ones_like(rz), rz]

    def res(v):
        return v - A @ np.linalg.lstsq(A, v, rcond=None)[0]

    return float(np.corrcoef(res(rx), res(ry))[0, 1])


def method_attention(mdatas: list[MethodData], bundle: Bundle, g: pl.DataFrame, gain: dict[str, float]) -> pl.DataFrame:
    gene = universe_genes(bundle)
    ng = int(bundle.genes["gene"].max()) + 1
    arrays = load_universes(mdatas)
    base = g.select("gene", "pubs_focused", "LOEUF")
    rows = []
    for md in mdatas:
        s = arrays[md.name]
        ok = np.isfinite(s) & (gene >= 0)
        cnt = np.bincount(gene[ok], minlength=ng)
        mean = np.divide(np.bincount(gene[ok], s[ok], ng), cnt, out=np.full(ng, np.nan), where=cnt > 0)
        d = base.with_columns(pl.Series("m", mean[base["gene"].to_numpy()])).drop_nulls(["LOEUF"]).filter(
            pl.col("m").is_not_nan())
        x = d["m"].to_numpy()
        pubs, loeuf = d["pubs_focused"].to_numpy().astype(float), d["LOEUF"].to_numpy().astype(float)
        rows.append({"method": md.name, "model": md.method.label,
                     "rho_pubs": float(spearmanr(x, pubs).statistic),
                     "partial_rho_pubs_given_loeuf": partial_spearman(x, pubs, loeuf),
                     "rho_loeuf": float(spearmanr(x, loeuf).statistic),
                     "partial_rho_loeuf_given_pubs": partial_spearman(x, loeuf, pubs),
                     "gain": gain.get(md.name, np.nan)})
    return pl.DataFrame(rows).sort("partial_rho_pubs_given_loeuf")


def run(mdatas: list[MethodData], bundle: Bundle, clinvar: str = "clinvar", balanced: str = "clinvar_balanced",
        q: float = 0.95) -> Result:
    from geneticsgym.analyses import bench
    from geneticsgym.datasets.registry import resolve
    from geneticsgym.metrics.spec import parse_metrics

    bundle.require_full("The ascertainment analysis")
    datasets = {clinvar if k == "clinvar" else k: v for k, v in DATASETS.items()}
    present = set(bundle.scan_benchmarks().collect_schema().names())
    datasets = {d: lab for d, lab in datasets.items() if f"y__{d}" in present}
    info(f"ascertainment: gene table over {len(datasets)} datasets")
    g = gene_table(bundle, datasets)
    g = g.with_columns(pl.min_horizontal(f"{clinvar}_case", f"{clinvar}_ctrl").alias("clinvar_balanced_case"),
                       pl.min_horizontal(f"{clinvar}_case", f"{clinvar}_ctrl").alias("clinvar_balanced_ctrl"))
    labels = {clinvar: DATASETS["clinvar"], "clinvar_balanced": BALANCED_LABEL,
              **{d: lab for d, lab in datasets.items() if d != clinvar}}
    res = Result(kind="ascertainment", params={"methods": [m.name for m in mdatas], "clinvar": clinvar,
                                               "balanced": balanced, "q": q, "datasets": list(labels)})
    res.tables["gene_table"] = g
    res.tables["concentration"] = concentration(g, labels)
    res.tables["heatmap"] = heatmap(g, {d: labels[d] for d in (clinvar, "dd") if d in labels})
    res.tables["gene_baselines"], res.tables["gene_baselines_paired"] = bootstrap_baselines(g, labels)
    info("ascertainment: ClinVar / balanced ClinVar (within-gene) enrichment of each method")
    enr = pl.concat([bench.run(mdatas, resolve(ds, bundle), parse_metrics([metric]), bundle, merge="outer",
                               n_boot=0).tables["results"].select("dataset", "method", "value")
                     for ds, metric in ((clinvar, f"enrichment@{q}"), (balanced, f"enrichment_wg@{q}"))])
    by = {(r["dataset"], r["method"]): r["value"] for r in enr.iter_rows(named=True)}
    gain = {md.name: by[(clinvar, md.name)] / by[(balanced, md.name)] for md in mdatas
            if (clinvar, md.name) in by and (balanced, md.name) in by}
    info("ascertainment: gene-mean scores vs publications")
    res.tables["method_attention"] = method_attention(mdatas, bundle, g, gain)
    half = res.tables["concentration"].filter(pl.col("cum_share") >= 0.5).group_by("dataset").agg(
        pl.col("n_genes").min().alias("genes_for_half_of_cases")).sort("genes_for_half_of_cases")
    res.summary = ("== Genes holding half of the cases\n" + text_table(half)
                   + "\n\n== Enrichment at the top 5% of gene-level scores\n"
                   + text_table(res.tables["gene_baselines"].pivot(on="score", index="dataset", values="enrichment"))
                   + "\n\n== Publications over LOEUF (paired gene bootstrap)\n"
                   + text_table(res.tables["gene_baselines_paired"])
                   + "\n\n== Gene attention of each method\n"
                   + text_table(res.tables["method_attention"].select("model", "partial_rho_pubs_given_loeuf",
                                                                       "partial_rho_loeuf_given_pubs", "gain")))
    return res
