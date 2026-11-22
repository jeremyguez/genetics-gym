"""Evaluation frame: one row per labelled (variant, gene), one column per method.

Columns: ``uid`` (universe row, may be null for user rows outside the
universe), ``gene`` (integer code, -1 if unknown), the label (``y`` or
``obs`` / ``exp``), and per method ``s:<name>`` (score), ``g:<name>`` (gene
mean) and ``w:<name>`` (within-gene percentile).
"""

from __future__ import annotations

import numpy as np
import polars as pl

from geneticsgym.data.bundle import KEYS, Bundle
from geneticsgym.datasets.registry import Dataset, load_user_labels
from geneticsgym.engine.pervariant import vkey
from geneticsgym.log import info, warn
from geneticsgym.methods.aligned import BuiltinData, MethodData, UserData, gene_codes, lookup, universe_genes
from geneticsgym.methods.userfile import gene_key, load_scores, variant_key
from geneticsgym.metrics.depletion import gene_mean, within_gene_percentile


def s_col(name: str) -> str:
    return f"s:{name}"


def g_col(name: str) -> str:
    return f"g:{name}"


def w_col(name: str) -> str:
    return f"w:{name}"


def label_columns(kind: str) -> list[str]:
    return ["obs", "exp"] if kind == "counts" else ["y"]


def build_frame(ds: Dataset, mdatas: list[MethodData], bundle: Bundle, need_gene: bool = False,
                keys: bool = False) -> pl.DataFrame:
    """``keys`` adds the variant id ``v`` (see ``engine.pervariant``)."""
    if ds.is_builtin:
        if ds.bundle != "core":
            raise ValueError(f"{ds.label} is evaluated on the whole universe; use the population analyses.")
        return _builtin_frame(ds, mdatas, bundle, need_gene, keys)
    return _user_frame(ds, mdatas, bundle, need_gene, keys)


def _builtin_frame(ds: Dataset, mdatas: list[MethodData], bundle: Bundle, need_gene: bool,
                   keys: bool = False) -> pl.DataFrame:
    table = ds.meta.get("table")
    label = f"y__{ds.name}"
    derived = (not table and ds.meta.get("unseen_of")
               and label not in bundle.scan_benchmarks().collect_schema().names())
    if derived:
        label = f"y__{ds.meta['unseen_of']}"
    cols = [] if table else [pl.col("uid"), pl.col("gene").fill_null(-1), pl.col(label).alias("y")]
    if keys and not table:
        cols.append(vkey())
    for md in mdatas:
        if isinstance(md, BuiltinData):
            cols.append(pl.col(md.name).alias(s_col(md.name)))
            if need_gene:
                cols += [pl.col(f"{md.name}__gmean").alias(g_col(md.name)),
                         pl.col(f"{md.name}__wpct").alias(w_col(md.name))]
    if table:
        # one row per measurement (a variant can be measured by several assays); scores come by uid
        cols_t = ["uid", "gene", "value", "group"] + (KEYS if keys else [])
        t = (pl.read_parquet(bundle.core_dir / table, columns=cols_t)
             .with_columns(pl.col("gene").fill_null(-1),
                           pl.col("group").cast(pl.Categorical).to_physical().cast(pl.Int64))
             .rename({"value": "y"}))
        if keys:
            t = t.with_columns(vkey()).drop(KEYS)
        s = bundle.scan_benchmarks().select([pl.col("uid")] + cols).collect()
        df = t.join(s, on="uid", how="left")
    else:
        df = bundle.scan_benchmarks().filter(pl.col(label).is_not_null()).select(cols).collect()
        if derived:
            df = df.filter(pl.Series(bundle.unseen_old[df["uid"].to_numpy()]))
    for md in mdatas:
        if isinstance(md, UserData):
            b = md.bench().rename({"s": s_col(md.name), "g": g_col(md.name), "w": w_col(md.name)})
            if not need_gene:
                b = b.drop(g_col(md.name), w_col(md.name))
            df = df.join(b, on="uid", how="left")
    return df


def _locate_rows(labels: pl.DataFrame, has_ensg: bool, bundle: Bundle) -> pl.DataFrame:
    """Attach ``uid`` and ``gene`` to user label rows."""
    labels = labels.with_row_index("_i")
    if has_ensg:
        labels = labels.join(bundle.genes.select("ensg", "gene"), on="ensg", how="left")
    else:
        labels = labels.with_columns(pl.lit(None, pl.Int32).alias("gene"))
    if bundle.has_full:
        found = []
        by_chrom = labels.partition_by("chrom", as_dict=True)
        for p in bundle.universe_files:
            part = by_chrom.get((p["chrom"],))
            if part is None:
                continue
            u = (pl.read_parquet(p["path"], columns=KEYS + ["gene"]).with_columns(pl.col("chrom").cast(pl.Utf8))
                 .with_row_index("_r").with_columns((pl.col("_r") + p["offset"]).alias("uid")))
            on = KEYS + (["gene"] if has_ensg else [])
            j = part.drop([] if has_ensg else ["gene"]).join(u.select(on + ["uid"] + ([] if has_ensg else ["gene"])),
                                                           on=on, how="inner")
            found.append(j)
        hit = pl.concat(found, how="diagonal_relaxed") if found else labels.head(0).with_columns(
            pl.lit(None, pl.UInt32).alias("uid"))
        miss = labels.join(hit.select("_i").unique(), on="_i", how="anti").with_columns(
            pl.lit(None, pl.UInt32).alias("uid"))
        out = pl.concat([hit, miss], how="diagonal_relaxed")
    else:
        bk = bundle.scan_benchmarks().select(KEYS + ["ensg", "gene", "uid"]).collect()
        on = KEYS + (["ensg"] if has_ensg else [])
        right = bk.select(on + ["uid"] + ([] if has_ensg else ["gene"]))
        out = labels.drop([] if has_ensg else ["gene"]).join(right, on=on, how="left")
    n_miss = out.filter(pl.col("uid").is_null()).select("_i").n_unique()
    if n_miss:
        where = "the missense universe" if bundle.has_full else "the core bundle"
        warn(f"{n_miss:,} of {labels.height:,} benchmark variants are not in {where}; published predictors "
             "have no score there" + ("" if bundle.has_full else " (install the full bundle for complete coverage)"))
    return out.with_columns(pl.col("gene").fill_null(-1).cast(pl.Int32))


def _take(arr: np.ndarray, uid: np.ndarray) -> np.ndarray:
    out = np.full(uid.size, np.nan, dtype=np.float32)
    ok = uid >= 0
    out[ok] = arr[uid[ok]]
    return out


def _user_frame(ds: Dataset, mdatas: list[MethodData], bundle: Bundle, need_gene: bool,
                keys: bool = False) -> pl.DataFrame:
    labels, kind, has_ensg = load_user_labels(ds.path, ds.meta.get("genes"))
    info(f"{ds.name}: {labels.height:,} labelled variants ({kind})")
    df = _locate_rows(labels, has_ensg, bundle)
    if keys:
        df = df.with_columns(vkey())
    uid = df["uid"].cast(pl.Int64).fill_null(-1).to_numpy()
    new_cols = []
    bench = None
    for md in mdatas:
        s = g = w = None
        if bundle.has_full and (isinstance(md, BuiltinData) or md.meta["basis"] == "universe"):
            s = _take(md.universe(), uid)
            if need_gene:
                g = _take(md.universe_gene_mean(), uid)
                w = _take(md.universe_wpct(), uid)
        elif isinstance(md, BuiltinData):
            if bench is None:
                bench = bundle.scan_benchmarks().collect()
            b = df.select("uid").join(
                bench.select("uid", pl.col(md.name).alias("s"), pl.col(f"{md.name}__gmean").alias("g"),
                             pl.col(f"{md.name}__wpct").alias("w")), on="uid", how="left")
            s, g, w = (b[c].cast(pl.Float32).fill_null(np.nan).to_numpy() for c in ("s", "g", "w"))
        else:
            vals = _file_values_at(md, df, has_ensg)
            s, g, w = vals
        new_cols.append(pl.Series(s_col(md.name), s))
        if need_gene:
            new_cols += [pl.Series(g_col(md.name), g), pl.Series(w_col(md.name), w)]
    keep = ["uid", "gene"] + label_columns(kind) + (["v"] if keys else [])
    if "group" in df.columns:
        df = df.with_columns(pl.col("group").cast(pl.Categorical).to_physical().cast(pl.Int64).fill_null(-1))
        keep.append("group")
    return df.select(keep).with_columns(new_cols)


def _file_values_at(md: UserData, rows: pl.DataFrame, rows_have_ensg: bool):
    """Scores of a file-basis user method at user benchmark rows (``s, g, w`` arrays)."""
    pool, stats = load_scores(md.method.path, md.method.column, md.method.direction)
    s = pool["s"].to_numpy()
    keys = pool["k"].to_numpy()
    rk = rows.select(variant_key())["k"].fill_null(0).to_numpy()
    if stats["has_ensg"]:
        gcode = gene_codes(pool, md.bundle)
        s64 = s.astype(np.float64)
        g = gene_mean(s64, gcode).astype(np.float32)
        w = within_gene_percentile(s64, gcode).astype(np.float32)
        if rows_have_ensg:
            keys = gene_key(keys, gcode)
            rk = gene_key(rk, rows["gene"].fill_null(-1).to_numpy())
        else:
            first = np.unique(keys, return_index=True)[1]
            keys, s, g, w = keys[first], s[first], g[first], w[first]
    else:
        g = w = np.full(s.size, np.nan, dtype=np.float32)
    order = np.argsort(keys, kind="stable")
    pos, hit = lookup(keys[order], rk)
    take = order[pos]
    return tuple(np.where(hit, v[take], np.nan).astype(np.float32) for v in (s, g, w))


def restrict_inner(df: pl.DataFrame, names: list[str]) -> pl.DataFrame:
    """Rows scored by every method in ``names``."""
    cond = pl.all_horizontal([pl.col(s_col(n)).is_not_null() & pl.col(s_col(n)).is_not_nan() for n in names])
    return df.filter(cond)


def balance_parent(ds: Dataset) -> str | None:
    """The dataset a gene-balanced benchmark was drawn from (``balance_of``; bundles built before that key:
    the name without its ``_balanced`` suffix)."""
    if not ds.is_builtin:
        return None
    return ds.meta.get("balance_of") or (ds.name.removesuffix("_balanced") if ds.name.endswith("_balanced")
                                         else None)


def rebalance(df: pl.DataFrame) -> pl.DataFrame:
    """Per gene, the majority class reduced to the minority size (genes with both classes), rows ordered by a
    seeded hash of their universe row: the balanced benchmark re-drawn on the rows left by a restriction."""
    n_min = pl.min_horizontal(pl.col("y").cast(pl.Int64).sum().over("gene"),
                              (~pl.col("y")).cast(pl.Int64).sum().over("gene"))
    return (df.filter(pl.col("gene") >= 0)
            .with_columns(pl.col("uid").hash(seed=1).rank("ordinal").over("gene", "y").alias("_r"),
                          n_min.alias("_n"))
            .filter(pl.col("_r") <= pl.col("_n")).drop("_r", "_n"))


def inner_frame(ds: Dataset, mdatas: list[MethodData], bundle: Bundle, names: list[str],
                need_gene: bool = False) -> pl.DataFrame:
    """Rows scored by every method in ``names``. A gene-balanced benchmark is re-balanced on those rows (from
    the benchmark it was drawn from), so that it stays balanced in the inner merge."""
    parent = balance_parent(ds)
    if parent:
        from geneticsgym.datasets.registry import resolve

        return rebalance(restrict_inner(build_frame(resolve(parent, bundle)[0], mdatas, bundle, need_gene), names))
    return restrict_inner(build_frame(ds, mdatas, bundle, need_gene), names)


def arrays(df: pl.DataFrame, name: str, kind: str = "s") -> np.ndarray:
    col = {"s": s_col, "g": g_col, "w": w_col}[kind](name)
    return df[col].cast(pl.Float64).fill_null(np.nan).to_numpy()


__all__ = ["build_frame", "inner_frame", "rebalance", "restrict_inner", "arrays", "s_col", "g_col", "w_col",
           "universe_genes"]
