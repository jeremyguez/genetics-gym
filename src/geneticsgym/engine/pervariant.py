"""``per_variant``: count each variant once in the variant-level metrics.

The bundles hold one row per (variant, gene), so a variant mapped to k genes counts k times in a variant-level
metric. ``per_variant="max"`` collapses the rows of a variant (chrom, pos, ref, alt) into one; each method's
score is its maximum over the variant's rows (scores are oriented higher = more deleterious), missing when no row
has one, so a variant is scored by a method when any of its rows is.

* labelled benchmarks: one row per variant (per variant and group for grouped benchmarks, e.g. one per assay
  for ProteinGym); a label or value is its maximum over the rows (positive if any row is); a count benchmark
  keeps, for each method, the observed / expected counts of the method's max-score row.
* universe (gnomAD depletion, genome-wide cutoffs): every row of a variant but the method's max-score row
  (the first one on ties) is set to NaN, so each method keeps one row, with its counts, per variant.
* gene-level metrics (within-gene enrichment / depletion, |Spearman| averaged over genes) are defined on
  (variant, gene) rows: they are computed as with ``none``.
"""

from __future__ import annotations

import numpy as np
import polars as pl

from geneticsgym import config
from geneticsgym.data.bundle import KEYS, Bundle
from geneticsgym.log import info, warn
from geneticsgym.methods.userfile import variant_key

MODES = ("none", "max")
ROW_METRICS = ("enrichment_wg", "depletion_wg", "oe_wg")
NOTE = ("per_variant=max: variant-level metrics count each variant once (each method's maximum over the "
        "variant's gene rows; genome-wide cutoffs on one value per variant); gene-level metrics (within-gene "
        "enrichment / depletion, spearman_macro over genes) on (variant, gene) rows.")


def check(per_variant: str | None) -> str:
    pv = per_variant or "none"
    if pv not in MODES:
        raise ValueError(f"per_variant must be one of {', '.join(MODES)}, not {per_variant!r}")
    return pv


def require_none(per_variant: str | None, what: str) -> None:
    """Gene-level analyses are defined on (variant, gene) rows."""
    if check(per_variant) != "none":
        raise ValueError(f"per_variant={per_variant!r} does not apply to {what}, which works on (variant, gene) "
                         "rows (gene means, within-gene ranks); it is available in bench, compare, multiverse "
                         "and the gnomAD depletion benchmark.")


def row_level(metric, grouped: bool) -> bool:
    """Metrics computed on (variant, gene) rows whatever ``per_variant``."""
    return metric.name in ROW_METRICS or (metric.name == "spearman_macro" and not grouped)


def vkey() -> pl.Expr:
    """Variant id of a frame row: the packed (chrom, pos, ref, alt), or a unique negative id when unknown."""
    return pl.coalesce(variant_key().cast(pl.Int64), -1 - pl.int_range(pl.len(), dtype=pl.Int64)).alias("v")


# ------------------------------------------------------------------ labelled frames
def restrict_inner(df: pl.DataFrame, names: list[str]) -> pl.DataFrame:
    """Rows of the variants scored by every method in ``names`` on at least one of their rows."""
    from geneticsgym.engine.frame import s_col

    return df.filter(pl.all_horizontal([(pl.col(s_col(n)).is_not_null() & pl.col(s_col(n)).is_not_nan())
                                        .any().over("v") for n in names]))


def collapse_frame(df: pl.DataFrame, names: list[str], kind: str, label: str) -> pl.DataFrame:
    """One row per variant (and group) of a frame with a variant id ``v``."""
    from geneticsgym.engine.frame import s_col

    by = ["v"] + (["group"] if "group" in df.columns else [])
    s = [s_col(n) for n in names]
    df = df.with_columns([pl.col(c).fill_nan(None) for c in s])
    aggs = [pl.col("uid").min(), pl.col("gene").min()] + [pl.col(c).max() for c in s]
    if kind == "counts":
        aggs += [pl.col(x).sort_by(c, descending=True, nulls_last=True, maintain_order=True).first()
                 .alias(f"{x}:{n}") for n, c in zip(names, s) for x in ("obs", "exp", "gene")]
        aggs += [pl.col("obs").first(), pl.col("exp").first()]
    else:
        aggs += [pl.col("y").max(), (pl.col("y").n_unique() > 1).alias("_conflict")]
    out = df.group_by(by, maintain_order=True).agg(aggs)
    if "_conflict" in out.columns:
        n_bad = int(out["_conflict"].sum())
        if n_bad:
            what = "labels" if kind == "binary" else "values"
            warn(f"{label}: {n_bad:,} variants have different {what} on their gene rows; per_variant=max keeps "
                 "the maximum" + (" (positive if any row is)" if kind == "binary" else ""))
        out = out.drop("_conflict")
    info(f"  {label}: {df.height:,} (variant, gene) rows -> {out.height:,} variants (per_variant=max)")
    return out.drop("v")


def variant_frame(ds, mdatas, bundle: Bundle, names: list[str], merge: str) -> pl.DataFrame:
    """The benchmark with one row per variant. Inner merge: the variants every method scores; a gene-balanced
    benchmark is re-balanced on their rows first, as with ``none``."""
    from geneticsgym.engine.frame import balance_parent, build_frame, rebalance

    parent = balance_parent(ds) if merge == "inner" else None
    if parent:
        from geneticsgym.datasets.registry import resolve

        df = rebalance(restrict_inner(build_frame(resolve(parent, bundle)[0], mdatas, bundle, keys=True), names))
    else:
        df = build_frame(ds, mdatas, bundle, keys=True)
        if merge == "inner":
            df = restrict_inner(df, names)
    return collapse_frame(df, [md.name for md in mdatas], ds.kind, ds.label)


# ------------------------------------------------------------------ universe
class Groups:
    """Universe rows of the variants mapped to several genes: ``rows`` holds the rows of each such variant
    together, ``starts`` the position of each variant's first row in ``rows``."""

    def __init__(self, rows: np.ndarray, starts: np.ndarray, n_variants: int):
        self.rows, self.starts, self.n_variants = rows, starts, int(n_variants)
        self.gid = np.repeat(np.arange(starts.size), np.diff(np.append(starts, rows.size)))


_GROUPS: dict[str, Groups] = {}


def universe_groups(bundle: Bundle) -> Groups:
    """Multi-gene variants of the universe, computed once per bundle and cached on disk."""
    key = bundle.identity
    if key in _GROUPS:
        return _GROUPS[key]
    path = config.cache_root() / "universe" / f"{config.DATA_VERSION}-{bundle.identity}" / "variant_groups.npz"
    if path.exists():
        z = np.load(path)
        g = Groups(z["rows"], z["starts"], int(z["n_variants"]))
    else:
        rows, keys, n_var = [], [], 0
        for p in bundle.universe_files:
            k = pl.read_parquet(p["path"], columns=KEYS).select(variant_key())["k"]
            n_var += k.n_unique()
            r = np.flatnonzero(k.is_duplicated().to_numpy())
            kk = k.fill_null(0).to_numpy()[r]
            o = np.argsort(kk, kind="stable")
            rows.append(r[o].astype(np.int64) + p["offset"])
            keys.append(kk[o])
            del k
        rows_a = np.concatenate(rows) if rows else np.empty(0, np.int64)
        keys_a = np.concatenate(keys) if keys else np.empty(0, np.uint64)
        starts = np.flatnonzero(np.append(True, keys_a[1:] != keys_a[:-1])) if keys_a.size else np.empty(0, np.int64)
        g = Groups(rows_a, starts.astype(np.int64), n_var)
        path.parent.mkdir(parents=True, exist_ok=True)
        np.savez(path, rows=g.rows, starts=g.starts, n_variants=g.n_variants)
        info(f"  universe: {g.n_variants:,} variants, {g.starts.size:,} of them on several genes "
             f"({g.rows.size:,} rows)")
    _GROUPS[key] = g
    return g


def collapse_universe(score: np.ndarray, groups: Groups) -> np.ndarray:
    """``score`` with every row of a multi-gene variant set to NaN but its max-score row (first on ties)."""
    out = np.array(score, dtype=np.float32, copy=True)
    if groups.rows.size == 0:
        return out
    v = out[groups.rows]
    best = np.fmax.reduceat(v, groups.starts)
    hit = np.flatnonzero(v == best[groups.gid])
    first = hit[np.append(True, groups.gid[hit[1:]] != groups.gid[hit[:-1]])] if hit.size else hit
    drop = np.ones(v.size, dtype=bool)
    drop[first] = False
    out[groups.rows[drop]] = np.nan
    return out


def scored_rows(collapsed: np.ndarray, groups: Groups) -> np.ndarray:
    """Every row of the variants a collapsed score covers."""
    ok = np.isfinite(collapsed)
    if groups.rows.size:
        ok[groups.rows] = np.logical_or.reduceat(ok[groups.rows], groups.starts)[groups.gid]
    return ok


def collapsed_universe(md) -> np.ndarray:
    from geneticsgym.methods.aligned import _memo

    key = (md.bundle.identity, str(getattr(md, "dir", md.name)), "max")
    return _memo(key, lambda: collapse_universe(md.universe(), universe_groups(md.bundle)))


def variant_cutoffs(md, qs) -> dict[float, float]:
    """Genome-wide cutoffs of a method on one value per variant; those of ``CUTOFF_GRID`` are cached on disk."""
    import json

    from geneticsgym.metrics.cutoffs import CUTOFF_GRID, cutoffs_from_values

    tag = getattr(md, "dir", None)
    path = (config.cache_root() / "universe" / f"{config.DATA_VERSION}-{md.bundle.identity}" / "variant_cutoffs"
            / f"{tag.name if tag is not None else md.name}.json")
    grid = {float(k): v for k, v in json.loads(path.read_text()).items()} if path.exists() else {}
    missing = [q for q in qs if round(float(q), 6) not in grid]
    if missing:
        new = cutoffs_from_values(collapsed_universe(md), sorted(set(CUTOFF_GRID) | set(missing)))
        if not grid:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps({f"{q:g}": new[q] for q in CUTOFF_GRID}))
        grid.update({round(float(q), 6): v for q, v in new.items()})
    return {q: grid[round(float(q), 6)] for q in qs}


def collapsed_universes(mdatas) -> dict[str, np.ndarray]:
    """Collapsed universe scores of every method, computed side by side."""
    from concurrent.futures import ThreadPoolExecutor

    from geneticsgym import resources

    if not mdatas:
        return {}
    universe_groups(mdatas[0].bundle)
    n = mdatas[0].bundle.universe_rows
    workers = resources.budget().workers_for(n * 12, cap=min(len(mdatas), 16))
    with ThreadPoolExecutor(max_workers=workers) as ex:
        return dict(zip([md.name for md in mdatas], ex.map(collapsed_universe, mdatas)))
