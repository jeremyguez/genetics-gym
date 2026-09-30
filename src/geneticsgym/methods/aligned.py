"""Scores of one method aligned to the benchmark rows and to the missense universe.

``MethodData`` gives the same interface for a published predictor (read from
the bundles) and for a user file (aligned once, then cached on disk):

* ``bench()``      scores at the labelled benchmark rows: ``uid, s, g, w``
                   (raw score, gene mean, within-gene percentile)
* ``cutoff()``     genome-wide top-q cutoffs of the score or of the gene mean
* ``universe()``   the score over every universe row (needs the ``full`` bundle)

User files are aligned on the universe when the ``full`` bundle is installed,
so their cutoffs, gene means and within-gene ranks use the same row basis as
the published predictors. Without it, the file itself is the pool.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import polars as pl

from geneticsgym import config
from geneticsgym.data.bundle import KEYS, Bundle
from geneticsgym.log import info, warn
from geneticsgym.methods.registry import Method
from geneticsgym.methods.userfile import gene_key, load_scores, variant_key
from geneticsgym.metrics.cutoffs import CUTOFF_GRID, cutoffs_from_values
from geneticsgym.metrics.depletion import gene_mean, within_gene_percentile

ALIGN_VERSION = 1


class MethodData:
    def __init__(self, method: Method, bundle: Bundle):
        self.method = method
        self.bundle = bundle

    @property
    def name(self) -> str:
        return self.method.name

    # overridden
    def bench(self) -> pl.DataFrame:
        raise NotImplementedError

    def cutoff(self, q: float, kind: str = "s") -> float:
        raise NotImplementedError

    def universe(self) -> np.ndarray:
        raise NotImplementedError

    @property
    def has_gene_stats(self) -> bool:
        return True

    def coverage_note(self) -> str:
        return ""


class BuiltinData(MethodData):
    def bench(self) -> pl.DataFrame:
        m = self.name
        return (self.bundle.scan_benchmarks()
                .select("uid", pl.col(m).alias("s"), pl.col(f"{m}__gmean").alias("g"),
                        pl.col(f"{m}__wpct").alias("w"))
                .collect())

    def cutoff(self, q: float, kind: str = "s") -> float:
        col = self.name if kind == "s" else f"{self.name}__gmean"
        key = (col, "", round(float(q), 6))
        if key in self.bundle.cutoffs:
            return self.bundle.cutoffs[key]
        if not self.bundle.has_full:
            raise ValueError(f"No stored cutoff for {self.name} at q={q}; install the full bundle "
                             f"or use one of {CUTOFF_GRID}.")
        arr = self.universe() if kind == "s" else self.universe_gene_mean()
        return cutoffs_from_values(arr, [q])[q]

    def stored_pair_cutoff(self, partner: str, q: float) -> float | None:
        return self.bundle.cutoffs.get((self.name, partner, round(float(q), 6)))

    def stored_inner_cutoff(self, q: float) -> float | None:
        return self.bundle.cutoffs.get((self.name, "__inner__", round(float(q), 6)))

    def universe(self) -> np.ndarray:
        self.bundle.require_full(f"Genome-wide scores of {self.name}")
        return _memo((self.bundle.identity, self.name), lambda: self.bundle.universe_column(self.name))

    def universe_gene_mean(self) -> np.ndarray:
        return _cached_universe_array(self.bundle, f"{self.name}__gmean",
                                      lambda: gene_mean(self.universe(), universe_genes(self.bundle)))

    def universe_wpct(self) -> np.ndarray:
        return _cached_universe_array(self.bundle, f"{self.name}__wpct",
                                      lambda: within_gene_percentile(self.universe(), universe_genes(self.bundle)))


class UserData(MethodData):
    """A user score file aligned to the bundles, cached under ``$GGYM_CACHE/methods``."""

    def __init__(self, method: Method, bundle: Bundle):
        super().__init__(method, bundle)
        basis = "universe" if bundle.has_full else "file"
        self.dir = _cache_dir(method, bundle, basis)
        if not (self.dir / "meta.json").exists():
            self._align(basis)
        self.meta = json.loads((self.dir / "meta.json").read_text())

    # ---------------------------------------------------------------- building
    def _align(self, basis: str) -> None:
        t0 = time.time()
        m = self.method
        info(f"Aligning {m.name} from {m.path} (first use; cached afterwards)")
        df, stats = load_scores(m.path, m.column, m.direction)
        if basis == "universe":
            s_u, matched = _align_to_universe(df, stats["has_ensg"], self.bundle)
            del df
            if stats["unique_keys"] and matched / stats["unique_keys"] < 0.5:
                warn(f"{m.name}: only {matched / stats['unique_keys']:.0%} of the file's variants are missense "
                     "variants of the GeneticsGym universe. Check the genome build (GRCh38) and allele encoding.")
            _write_universe_cache(self.dir, self.bundle, s_u, dict(stats, file_rows_matched=int(matched)), t0, m.name)
            return
        bench_keys = self.bundle.scan_benchmarks().select("uid", variant_key(), "gene").collect()
        tmp = self.dir.with_name(self.dir.name + ".tmp")
        tmp.mkdir(parents=True, exist_ok=True)
        s = df["s"].to_numpy()
        bk = bench_keys["k"].fill_null(0).to_numpy()
        if stats["has_ensg"]:
            gcode = gene_codes(df, self.bundle)
            s64 = s.astype(np.float64)
            g_all = gene_mean(s64, gcode).astype(np.float32)
            w_all = within_gene_percentile(s64, gcode).astype(np.float32)
            keys = gene_key(df["k"].to_numpy(), gcode)
            bk = gene_key(bk, bench_keys["gene"].fill_null(-1).to_numpy())
        else:
            g_all = w_all = np.full(s.size, np.nan, dtype=np.float32)
            keys = df["k"].to_numpy()
            warn(f"{m.name}: the file has no `ensg` column and the full bundle is not installed; "
                 "gene-level decompositions will not be available for this method.")
        order = np.argsort(keys, kind="stable")
        pos, hit = lookup(keys[order], bk)
        take = order[pos]

        def at(v: np.ndarray) -> np.ndarray:
            return np.where(hit, v[take], np.nan).astype(np.float32)

        bench = pl.DataFrame({"uid": bench_keys["uid"], "s": at(s), "g": at(g_all), "w": at(w_all)}).with_columns(
            [pl.col(c).fill_nan(None) for c in ("s", "g", "w")])
        cut_s = cutoffs_from_values(s, CUTOFF_GRID)
        g_ok = np.isfinite(g_all)
        cut_g = cutoffs_from_values(g_all[g_ok], CUTOFF_GRID) if g_ok.any() else {}
        stats.update({"basis": "file", "file_rows_matched": int(bench["s"].is_not_null().sum())})
        _finish_cache(tmp, self.dir, bench, stats, cut_s, cut_g, t0, m.name)

    # ----------------------------------------------------------------- access
    @property
    def has_gene_stats(self) -> bool:
        return self.meta["basis"] == "universe" or self.meta.get("has_ensg", False)

    def bench(self) -> pl.DataFrame:
        return pl.read_parquet(self.dir / "bench.parquet")

    def cutoff(self, q: float, kind: str = "s") -> float:
        table = self.meta["cutoffs"]["s" if kind == "s" else "g"]
        key = f"{float(q):g}"
        if key in table:
            return table[key]
        if kind == "s":
            if self.meta["basis"] == "universe":
                return cutoffs_from_values(self.universe(), [q])[q]
            df, _ = load_scores(self.method.path, self.method.column, self.method.direction)
            return cutoffs_from_values(df["s"].to_numpy(), [q])[q]
        if self.meta["basis"] == "universe":
            g = gene_mean(self.universe(), universe_genes(self.bundle))
            return cutoffs_from_values(g, [q])[q]
        raise ValueError(f"No gene-mean cutoff for {self.name} at q={q}; use one of {CUTOFF_GRID}.")

    def universe(self) -> np.ndarray:
        p = self.dir / "universe.npy"
        if not p.exists():
            self.bundle.require_full(f"Genome-wide scores of {self.name}")
        return np.load(p)

    def universe_gene_mean(self) -> np.ndarray:
        return gene_mean(self.universe(), universe_genes(self.bundle))

    def universe_wpct(self) -> np.ndarray:
        return within_gene_percentile(self.universe(), universe_genes(self.bundle))

    def coverage_note(self) -> str:
        m = self.meta
        if m["basis"] == "universe":
            return (f"{m['file_rows_matched']:,}/{m['unique_keys']:,} file variants in the universe; "
                    f"{m['universe_rows_scored']:,} universe rows scored")
        return f"{m['bench_rows_scored']:,} benchmark rows scored (file basis)"


def _cache_dir(method: Method, bundle: Bundle, basis: str) -> Path:
    tag = f"{method.name}-{method.fingerprint()}-{config.DATA_VERSION}-{bundle.identity}-{basis}-v{ALIGN_VERSION}"
    return config.cache_root() / "methods" / tag


def _write_universe_cache(d: Path, bundle: Bundle, s_u: np.ndarray, stats: dict, t0: float, name: str) -> None:
    """Aligned cache of a score known over the universe rows (NaN where unscored)."""
    tmp = d.with_name(d.name + ".tmp")
    tmp.mkdir(parents=True, exist_ok=True)
    genes_u = universe_genes(bundle)
    g_u = gene_mean(s_u, genes_u).astype(np.float32)
    w_u = within_gene_percentile(s_u, genes_u).astype(np.float32)
    np.save(tmp / "universe.npy", s_u)
    uid = bundle.scan_benchmarks().select("uid").collect()["uid"].to_numpy()
    bench = pl.DataFrame({"uid": uid, "s": s_u[uid], "g": g_u[uid], "w": w_u[uid]})
    finite = np.isfinite(s_u)
    cut_s = cutoffs_from_values(s_u[finite], CUTOFF_GRID)
    cut_g = cutoffs_from_values(g_u[np.isfinite(g_u)], CUTOFF_GRID)
    stats = dict(stats, basis="universe", universe_rows_scored=int(finite.sum()), universe_rows=int(s_u.size))
    _finish_cache(tmp, d, bench, stats, cut_s, cut_g, t0, name)


def _finish_cache(tmp: Path, d: Path, bench: pl.DataFrame, stats: dict, cut_s: dict, cut_g: dict, t0: float,
                  name: str) -> None:
    bench.write_parquet(tmp / "bench.parquet")
    stats["bench_rows_scored"] = int(bench["s"].is_not_null().sum())
    stats["cutoffs"] = {"s": {f"{q:g}": v for q, v in cut_s.items()},
                        "g": {f"{q:g}": v for q, v in cut_g.items()}}
    stats["aligned_in_s"] = round(time.time() - t0, 1)
    (tmp / "meta.json").write_text(json.dumps(stats, indent=2))
    if d.exists():
        import shutil

        shutil.rmtree(d)
    tmp.rename(d)
    info(f"  {name}: {stats['bench_rows_scored']:,} benchmark rows scored ({stats['aligned_in_s']}s)")


def prealign(method: Method, bundle: Bundle, s_u: np.ndarray) -> None:
    """Cache a score file written in universe order (with its ensg column) as if it had been aligned, so the
    first command that uses it skips the alignment; the values are the ones an alignment would give."""
    if not bundle.has_full:
        return
    n = int(np.isfinite(s_u).sum())
    stats = {"file": method.path, "column": method.column, "rows_in_file": n, "rows_with_score": n,
             "rows_not_snv": 0, "unique_keys": n, "duplicates_merged": 0, "has_ensg": True,
             "direction": method.direction, "file_rows_matched": n}
    _write_universe_cache(_cache_dir(method, bundle, "universe"), bundle, s_u.astype(np.float32), stats, time.time(),
                          method.name)


def method_data(method: Method, bundle: Bundle) -> MethodData:
    return BuiltinData(method, bundle) if method.is_builtin else UserData(method, bundle)


# ---------------------------------------------------------------------- helpers
_GENES_CACHE: dict[str, np.ndarray] = {}
_MEMO: dict[tuple, np.ndarray] = {}
MEMO_SHARE = 0.1


def _memo(key: tuple, load) -> np.ndarray:
    """Universe scores kept in memory (read-only), up to a tenth of the memory budget, oldest dropped first."""
    from geneticsgym import resources

    if key in _MEMO:
        _MEMO[key] = _MEMO.pop(key)
        return _MEMO[key]
    arr = load()
    arr.setflags(write=False)
    cap = resources.budget().max_memory * MEMO_SHARE
    if arr.nbytes <= cap:
        while _MEMO and sum(a.nbytes for a in _MEMO.values()) + arr.nbytes > cap:
            _MEMO.pop(next(iter(_MEMO)))
        _MEMO[key] = arr
    return arr


def load_universes(mdatas: list[MethodData]) -> dict[str, np.ndarray]:
    """Universe scores of every method, read side by side."""
    from concurrent.futures import ThreadPoolExecutor

    from geneticsgym import resources

    if not mdatas:
        return {}
    n = mdatas[0].bundle.universe_rows
    workers = resources.budget().workers_for(n * 8, cap=min(len(mdatas), 16))
    with ThreadPoolExecutor(max_workers=workers) as ex:
        return dict(zip([md.name for md in mdatas], ex.map(lambda md: md.universe(), mdatas)))


def universe_genes(bundle: Bundle) -> np.ndarray:
    key = str(bundle.root)
    if key not in _GENES_CACHE:
        _GENES_CACHE[key] = bundle.universe_column("gene", dtype=np.int32)
    return _GENES_CACHE[key]


def _cached_universe_array(bundle: Bundle, name: str, compute) -> np.ndarray:
    d = config.cache_root() / "universe" / f"{config.DATA_VERSION}-{bundle.identity}"
    p = d / f"{name}.npy"
    if p.exists():
        return np.load(p)
    arr = np.asarray(compute(), dtype=np.float32)
    d.mkdir(parents=True, exist_ok=True)
    np.save(p, arr)
    return arr


def gene_codes(df: pl.DataFrame, bundle: Bundle) -> np.ndarray:
    """Bundle gene code of each row of a frame with an ``ensg`` column (-1 when unknown)."""
    col = df["ensg"]
    code = dict(zip(bundle.genes["ensg"].to_list(), bundle.genes["gene"].to_list()))
    if isinstance(col.dtype, pl.Enum):
        lut = np.array([code.get(x, -1) for x in col.dtype.categories.to_list()] + [-1], dtype=np.int32)
        phys = col.to_physical().fill_null(len(lut) - 1).to_numpy().astype(np.int64)
        return lut[phys]
    return col.cast(pl.Utf8).replace_strict(code, default=-1, return_dtype=pl.Int32).to_numpy()


def _sorted_keys(df: pl.DataFrame, has_ensg: bool, bundle: Bundle) -> tuple[np.ndarray, np.ndarray]:
    k = df["k"].to_numpy()
    if has_ensg:
        g = gene_codes(df, bundle)
        keep = g >= 0
        k = gene_key(k[keep], g[keep])
        s = df["s"].to_numpy()[keep]
    else:
        s = df["s"].to_numpy()
    order = np.argsort(k, kind="stable")
    return k[order], s[order]


def lookup(sorted_keys: np.ndarray, keys: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Positions of ``keys`` in ``sorted_keys`` and the mask of keys found."""
    if sorted_keys.size == 0:
        return np.zeros(keys.size, dtype=np.int64), np.zeros(keys.size, dtype=bool)
    pos = np.searchsorted(sorted_keys, keys)
    pos_c = np.minimum(pos, sorted_keys.size - 1)
    return pos_c, sorted_keys[pos_c] == keys


def _align_to_universe(df: pl.DataFrame, has_ensg: bool, bundle: Bundle) -> tuple[np.ndarray, int]:
    """Scatter user scores onto the universe rows, chromosome by chromosome, by sorted-key lookup."""
    out = np.full(bundle.universe_rows, np.nan, dtype=np.float32)
    sk, sv = _sorted_keys(df, has_ensg, bundle)
    found = np.zeros(sk.size, dtype=bool)
    for p in bundle.universe_files:
        u = pl.read_parquet(p["path"], columns=KEYS + ["gene"]).select(variant_key(), pl.col("gene").fill_null(-1))
        uk = u["k"].fill_null(0).to_numpy()
        if has_ensg:
            uk = gene_key(uk, u["gene"].to_numpy())
        pos, hit = lookup(sk, uk)
        out[p["offset"] + np.flatnonzero(hit)] = sv[pos[hit]]
        found[pos[hit]] = True
    return out, int(found.sum())
