"""Small synthetic source tables with the layout expected by ``ggym data build``.

A latent deleteriousness ``d = gene constraint + variant effect`` drives the 17
built-in scores (with method-specific noise and missingness), the benchmark
labels, the observed / expected counts (depleted where ``d`` is high) and the
residue features. Everything fits in a few MB and builds in seconds.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import polars as pl

from geneticsgym.chives.train import PRESETS
from geneticsgym.data.build import BUILTIN, LABELS

CHROMS = ["1", "2", "X"]
NUC = np.array(list("ACGT"))


def make_sources(out: Path, n_genes: int = 120, seed: int = 0, n_shared: int = 60,
                 shared_labels: bool = False) -> dict[str, Path]:
    """``n_shared`` variants are mapped to two genes, with gene-specific scores and counts; ``shared_labels``
    gives both rows of such a variant the same benchmark labels (as in the real bundles)."""
    rng = np.random.default_rng(seed)
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for gi in range(n_genes):
        chrom = CHROMS[gi % len(CHROMS)]
        start = 1_000_000 + gi * 50_000
        n = int(rng.integers(40, 200))
        pos = start + np.sort(rng.choice(20_000, size=n, replace=False))
        ref_i = rng.integers(0, 4, n)
        alt_i = (ref_i + rng.integers(1, 4, n)) % 4
        rows.append(pl.DataFrame({"chrom": chrom, "pos": pos.astype(np.int64), "ref": NUC[ref_i],
                                  "alt": NUC[alt_i], "ensg": f"ENSG{gi:011d}", "_g": gi}))
    df = pl.concat(rows).with_row_index("_src")
    # a few variants shared by two overlapping genes
    nxt = pl.col("_g") + 1
    shared = df.filter(pl.col("_g") % 10 == 0).head(n_shared).with_columns(
        nxt.alias("_g"), pl.format("ENSG{}", nxt.cast(pl.Utf8).str.zfill(11)).alias("ensg"))
    n_base = df.height
    df = pl.concat([df, shared])
    src = df["_src"].to_numpy()[n_base:]
    df = df.drop("_src")
    n = df.height
    g = df["_g"].to_numpy()
    gene_c = rng.normal(size=n_genes)
    d = 0.8 * gene_c[g] + rng.normal(size=n)

    cols: dict[str, np.ndarray] = {}
    for i, m in enumerate(BUILTIN):
        noise = 0.4 + 0.1 * i
        s = d + rng.normal(scale=noise, size=n)
        missing = rng.random(n) < (0.4 if m == "EVE" else 0.05)
        s[missing] = np.nan
        if m in ("sift", "polyphen"):
            s = np.round(s, 1)          # heavy ties
        cols[m] = s.astype(np.float32)
    df = df.with_columns([pl.Series(m, v) for m, v in cols.items()])
    df = df.with_columns([pl.col(m).fill_nan(None) for m in BUILTIN])
    df = df.with_columns([pl.col(m).mean().over("ensg").alias(f"{m}_mean") for m in BUILTIN])

    prob = 1 / (1 + np.exp(-(1.5 * d - 1.0)))
    for name, col in LABELS.items():
        frac = 0.35 if name.startswith("clinvar") else 0.12
        labelled = rng.random(n) < frac
        y = rng.random(n) < prob
        if shared_labels:
            labelled[n_base:], y[n_base:] = labelled[src], y[src]
        lab = pl.Series(col, y, dtype=pl.Boolean)
        df = df.with_columns(pl.when(pl.Series(labelled)).then(lab).otherwise(None).alias(col))

    # the source tables carry MPC v2 as mpc_liftover* and MPC v4 as mpc*
    df = df.with_columns(pl.col("mpc").alias("mpc_liftover"), pl.col("mpc_mean").alias("mpc_liftover_mean"),
                         (pl.col("mpc") + pl.Series(rng.normal(scale=0.3, size=n).astype(np.float32)))
                         .alias("mpc_v4_tmp"))
    df = df.with_columns(pl.col("mpc_v4_tmp").alias("mpc"),
                         pl.col("mpc_v4_tmp").mean().over("ensg").alias("mpc_mean")).drop("mpc_v4_tmp")

    # de novo counts in the cases of each cohort: excess where d is high, no expectation for ~10% of rows
    excess = np.exp(0.6 * np.clip(d, 0, None))
    for c in ("dd", "asd", "chd"):
        exp_c = rng.uniform(0.001, 0.01, n)
        exp_c[rng.random(n) < 0.1] = np.nan
        obs_c = rng.poisson(np.nan_to_num(exp_c) * excess * 20).astype(np.float64)
        df = df.with_columns(pl.Series(f"expected_{c}", exp_c).fill_nan(None),
                             pl.Series(f"observed_{c}", obs_c))

    scores = out / "scores.parquet"
    df.drop("_g").write_parquet(scores, row_group_size=4000)

    exp_new = rng.uniform(0.05, 1.0, n)
    exp_tr = rng.uniform(0.05, 1.0, n)
    keep = np.exp(-0.6 * np.clip(d, 0, None))
    oe = df.select("chrom", "pos", "ref", "alt", "ensg").with_columns(
        observed_gnomad_new=rng.poisson(exp_new * keep).astype(np.float64),
        expected_gnomad_new=exp_new,
        observed_gnomad_v2_ukb=rng.poisson(exp_tr * keep).astype(np.float64),
        expected_gnomad_v2_ukb=exp_tr,
    )
    oe_path = out / "oe.parquet"
    oe.write_parquet(oe_path, row_group_size=4000)

    exp_v2 = rng.uniform(0.05, 1.0, n)
    exp_old = rng.uniform(0.05, 1.0, n)
    v2 = df.select("chrom", "pos", "ref", "alt", "ensg").with_columns(
        observed_gnomad_new_v2=rng.poisson(exp_v2 * keep).astype(np.float64),
        expected_gnomad_new_v2=exp_v2,
        observed_gnomad_old_v2=rng.poisson(exp_old * keep).astype(np.float64),
        expected_gnomad_old_v2=exp_old,
    ).with_columns(pl.when(pl.Series(rng.random(n) < 0.02)).then(None).otherwise(pl.col("ensg")).alias("ensg"))
    v2 = v2.with_columns(pl.concat_str(pl.lit("chr"), pl.col("chrom")).alias("chrom"))
    v2_path = out / "gnomad_v2_targets.parquet"
    v2.write_parquet(v2_path, row_group_size=4000)

    lab = rng.random(n) < 0.4
    y_new = rng.random(n) < prob
    if shared_labels:
        lab[n_base:], y_new[n_base:] = lab[src], y_new[src]
    clin = (df.select("chrom", "pos", "ref", "alt", "ensg")
            .with_columns(pl.Series("y_new", y_new))
            .filter(pl.Series(lab))
            .with_columns(pl.concat_str(pl.lit("chr"), pl.col("chrom")).alias("chrom")))
    clin_path = out / "clinvar_release.parquet"
    clin.write_parquet(clin_path)

    # ProteinGym-like assays: a few genes, one fitness value per (variant, assay), some unmapped rows
    in_assay = pl.Series(np.isin(g, np.arange(0, n_genes, 12)))
    dms = df.select("chrom", "pos", "ref", "alt", "ensg", "_g").with_columns(pl.Series("_d", d)).filter(in_assay)
    dms = pl.concat([dms.with_columns(pl.format("ASSAY{}", "_g").alias("assay_id")),
                     dms.filter(pl.col("_g") % 24 == 0).with_columns(pl.format("ASSAY{}b", "_g").alias("assay_id"))])
    dms = dms.with_columns((-pl.col("_d") + pl.Series(rng.normal(size=dms.height))).alias("DMS_score")).drop("_g", "_d")
    unmapped = dms.head(20).with_columns([pl.lit(None, pl.Utf8).alias(c) for c in ("chrom", "ref", "alt", "ensg")]
                                         + [pl.lit(None, pl.Int64).alias("pos")])
    dms = pl.concat([dms, unmapped])
    pg_path = out / "proteingym.parquet"
    dms.write_parquet(pg_path)

    feats = {}
    for j, f in enumerate(PRESETS["chives_v1"] + ["mu_snp"]):
        feats[f] = (0.5 * d * (-1) ** j + rng.normal(size=n)).astype(np.float32)
    feat = df.select("chrom", "pos", "ref", "alt", "ensg").with_columns([pl.Series(k, v) for k, v in feats.items()])
    feat_path = out / "features.parquet"
    feat.write_parquet(feat_path, row_group_size=4000)

    genes = pl.DataFrame({"ensg": [f"ENSG{i:011d}" for i in range(n_genes)],
                          "LOEUF": 1.0 - 0.3 * gene_c, "LOEUF_V2": 1.1 - 0.25 * gene_c,
                          "SHET": 1 / (1 + np.exp(-gene_c))})
    genes_path = out / "genes.tsv"
    genes.write_csv(genes_path, separator="\t")
    return {"scores": scores, "oe": oe_path, "features": feat_path, "genes": genes_path,
            "gnomad_v2": v2_path, "clinvar": clin_path, "proteingym": pg_path}


def user_method(bundle_root: Path, out: Path, seed: int = 1) -> Path:
    """An ad-hoc user method: mean of AM and popEVE ranks, written as gzipped TSV with a `variant` column."""
    from geneticsgym.data.bundle import Bundle

    b = Bundle(bundle_root)
    uni = b.scan_universe().select("chrom", "pos", "ref", "alt", "gene", "AM", "popEVE").collect()
    uni = uni.join(b.genes.select("gene", "ensg"), on="gene", how="left")
    df = uni.with_columns(
        ((pl.col("AM").rank() / pl.col("AM").count() + pl.col("popEVE").rank() / pl.col("popEVE").count()) / 2)
        .alias("avg_am_popeve"))
    df = df.filter(pl.col("avg_am_popeve").is_not_null())
    df = df.select(pl.format("{}:{}:{}:{}", "chrom", "pos", "ref", "alt").alias("variant"), "ensg", "avg_am_popeve")
    path = out / "avg_am_popeve.tsv.gz"
    df.write_csv(path, separator="\t", compression="gzip")
    return path
