"""Train a CHIVES-style constraint model on observed / expected missense counts.

Model: scikit-learn ``HistGradientBoostingRegressor`` with Poisson loss, target
O/E weighted by E, on every universe row with an expected count (subsampled to
``fit_cap`` rows per fit). The score file holds the predicted O/E (lower = more
deleterious) with a sidecar declaring ``direction: lower``; analyses use minus the
predicted O/E, so that higher means more deleterious like every other method.

Modes:
  insample  one fit on all genes, scores every row (what one would ship)
  oof       one fit per gene fold, each fold scored by the fit that never saw
            its genes; use it for evaluation on clinical benchmarks

Targets:
  gnomad_old     gnomAD old v2 (default): the v4 samples of UK Biobank and gnomAD v2,
                 disjoint samples from the gnomAD new v2 benchmark, so
                 ``bench -d gnomad`` stays out of sample
  gnomad_v2_ukb  the v1 site-level gnomAD v2 + UK Biobank counts
  gnomad         the benchmark counts themselves (gnomAD new v2; ``gnomad_v1`` for the
                 v1 new-variant counts); gnomAD results are then in sample
"""

from __future__ import annotations

import json
import pickle
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import polars as pl
import pyarrow as pa
import pyarrow.parquet as pq
import yaml

from geneticsgym import parallel, resources
from geneticsgym.analyses.common import Result, text_table
from geneticsgym.chives import gbm
from geneticsgym.data.bundle import Bundle
from geneticsgym.data.split import require_counts
from geneticsgym.log import info, warn
from geneticsgym.methods.aligned import MethodData, prealign, universe_genes
from geneticsgym.methods.registry import Method
from geneticsgym.metrics.depletion import depletion, topq_weights

PRESETS = {
    "chives_v1": ["rsasa", "foldx_ddg", "plddt", "delta_hydropathy", "delta_molar_mass", "hydropathy",
                  "molar_mass"],
    "none": [],
}
TARGETS = {"gnomad_old": ("train_obs", "train_exp"), "gnomad_v2_ukb": ("train_v1_obs", "train_v1_exp"),
           "gnomad": ("gnomad_obs", "gnomad_exp"), "gnomad_v1": ("gnomad_v1_obs", "gnomad_v1_exp")}
IN_SAMPLE_TARGETS = ("gnomad", "gnomad_v1")


def resolve_features(features: str | list[str] | None, available: list[str]) -> list[str]:
    if features is None:
        return []
    if isinstance(features, str):
        out: list[str] = []
        for tok in features.split(","):
            tok = tok.strip()
            if tok in PRESETS:
                absent = [f for f in PRESETS[tok] if f not in available]
                if absent:
                    warn(f"{tok}: {', '.join(absent)} not in the installed data, left out")
                out += [f for f in PRESETS[tok] if f in available]
            elif tok:
                out.append(tok)
        features = out
    missing = [f for f in features if f not in available]
    if missing:
        raise ValueError(f"Unknown feature(s): {', '.join(missing)}. Available: {', '.join(sorted(available))}")
    return list(dict.fromkeys(features))


FEATURE_TRANSFORMS = ("raw", "within_gene_rank")


def within_gene_rank(x: np.ndarray, gene: np.ndarray) -> np.ndarray:
    """Average rank of each value inside its gene divided by the gene's non-null count (nulls stay null)."""
    from geneticsgym.analyses.explain import _midranks

    out = np.full(x.size, np.nan, dtype=np.float32)
    ok = np.flatnonzero(np.isfinite(x) & (gene >= 0))
    if ok.size == 0:
        return out
    g = gene[ok].astype(np.int64)
    cnt = np.bincount(g)
    out[ok] = (_midranks(x[ok].astype(np.float64), g) / cnt[g]).astype(np.float32)
    return out


LOEUF_COLUMNS = {"v4": "loeuf", "v2": "loeuf_v2"}


def loeuf_column(loeuf: bool | str) -> str | None:
    """Gene-table column of a LOEUF option: ``True`` / ``"v4"`` the gnomAD v4 LOEUF, ``"v2"`` the gnomAD v2.1.1 one
    (no individual of the gnomAD v4 benchmark), ``False`` none."""
    if not loeuf:
        return None
    key = "v4" if loeuf is True else str(loeuf)
    if key not in LOEUF_COLUMNS:
        raise ValueError(f"loeuf must be one of {', '.join(LOEUF_COLUMNS)} (or true for v4)")
    return LOEUF_COLUMNS[key]


def build_columns(bundle: Bundle, feats: list[str], methods: list[MethodData], loeuf: bool | str, shet: bool,
                  gene: np.ndarray, feature_transform: str = "raw",
                  pool: np.ndarray | None = None) -> list[tuple[str, np.ndarray]]:
    """``pool`` (inner merge): within-gene ranks are taken over these rows only."""
    if feature_transform not in FEATURE_TRANSFORMS:
        raise ValueError(f"feature transform must be one of {', '.join(FEATURE_TRANSFORMS)}")
    def feature(f: str) -> tuple[str, np.ndarray]:
        col = bundle.universe_column(f)
        if feature_transform == "within_gene_rank":
            col = within_gene_rank(col if pool is None else np.where(pool, col, np.nan), gene)
        return f, col

    ranked = feature_transform == "within_gene_rank"
    workers = resources.budget().workers_for(gene.size * 64, cap=max(1, len(feats))) if ranked else 1
    with ThreadPoolExecutor(max_workers=workers) as ex:
        columns: list[tuple[str, np.ndarray]] = list(ex.map(feature, feats))
    for md in methods:
        columns.append((md.name, md.universe()))
    gcols = [(c, src) for c, src in (("loeuf", loeuf_column(loeuf)), ("shet", "shet" if shet else None)) if src]
    if gcols:
        gt = bundle.genes
        for c, src in gcols:
            if src not in gt.columns:
                raise ValueError(f"The data bundle has no gene-level {src}"
                                 + (" (the gnomAD v2.1.1 LOEUF needs data 2026.11.1 or later)."
                                    if src == "loeuf_v2" else "."))
            per_gene = np.full(int(gt["gene"].max()) + 1, np.nan, dtype=np.float32)
            per_gene[gt["gene"].to_numpy()] = gt[src].cast(pl.Float32).fill_null(np.nan).to_numpy()
            columns.append((c, np.where(gene >= 0, per_gene[np.maximum(gene, 0)], np.nan).astype(np.float32)))
    return columns


def target_columns(bundle: Bundle, target: str) -> tuple[str, str]:
    """Universe (observed, expected) columns of a training target; bundles built before the sample-level
    gnomAD cohorts hold the v1 counts under the unversioned names."""
    if target not in TARGETS:
        raise ValueError(f"target must be one of {', '.join(TARGETS)}")
    if "train_v1_obs" in bundle.full_manifest.get("counts", []):
        return TARGETS[target]
    legacy = {"gnomad_v2_ukb": ("train_obs", "train_exp"), "gnomad": ("gnomad_obs", "gnomad_exp")}
    if target not in legacy:
        raise ValueError(f"target {target} needs a data bundle with the gnomAD v2 cohorts; this one has "
                         f"{', '.join(legacy)} only")
    return legacy[target]


class Target:
    """Training rows (universe rows with an expected count and a gene), O/E target and weights."""

    def __init__(self, bundle: Bundle, target: str, gene: np.ndarray, pool: np.ndarray | None = None):
        ocol, ecol = target_columns(bundle, target)
        require_counts(bundle, [ocol, ecol], f"The CHIVES training target {target}")
        exp_all = bundle.universe_column(ecol)
        obs_all = bundle.universe_column(ocol)
        keep = np.isfinite(exp_all) & (exp_all > 0) & (gene >= 0)
        self.pool = np.flatnonzero(keep if pool is None else keep & pool)
        self.y = (np.nan_to_num(obs_all[self.pool]) / exp_all[self.pool]).astype(np.float64)
        self.w = exp_all[self.pool].astype(np.float64)


def column_matrix(columns: list[tuple[str, np.ndarray]]) -> np.ndarray:
    """All model columns as one Fortran-ordered float32 matrix (shared with the fit workers)."""
    C = np.empty((columns[0][1].size, len(columns)), dtype=np.float32, order="F")
    for j, (_, col) in enumerate(columns):
        C[:, j] = col
    return C


def _fit_bytes(n_train: int, n_cols: int, n_rows: int) -> int:
    return n_train * (n_cols + 3) * 8 * 2 + n_rows * 48


def _check_memory(n_rows: int, n_cols: int) -> None:
    per_fit = n_rows * (n_cols + 3) * 8 * 2
    if per_fit > resources.budget().max_memory:
        warn(f"One fit needs about {per_fit / 2**30:.1f} GB, above the memory budget; lower --fit-cap.")


def _fit(cols: list[np.ndarray], train: np.ndarray, seed: int):
    """Fit on universe rows ``pool[train]`` of the shared target."""
    a, p = parallel.ARRAYS, parallel.PARAMS
    rows = a["pool"][train]
    return gbm.fit(gbm.design(cols, rows), a["y"][train], a["w"][train], seed=seed, max_iter=p["max_iter"],
                   learning_rate=p["learning_rate"], max_leaf_nodes=p["max_leaf_nodes"], threads=p["threads"])


def _predict(model, cols: list[np.ndarray], rows: np.ndarray | None, n: int) -> np.ndarray:
    """Predicted O/E of every row (``rows`` None) or of ``rows``, in that order."""
    out = np.empty(n if rows is None else rows.size, dtype=np.float32)
    pred = gbm.Predictor(model, parallel.PARAMS["threads"])
    try:
        if rows is None:
            pred.rows(cols, None, out)
        else:
            for s in range(0, rows.size, gbm.PREDICT_CHUNK):
                r = rows[s:s + gbm.PREDICT_CHUNK]
                out[s:s + r.size] = pred(gbm.design(cols, r, np.float32 if pred.compiled else np.float64))
    finally:
        pred.close()
    return out


def _train_task(task: tuple[str, np.ndarray, int]):
    """One fold (or the in-sample fit): the model, the rows it scores and their predicted O/E."""
    key, train, fold = task
    a, p = parallel.ARRAYS, parallel.PARAMS
    C = a["C"]
    cols = [C[:, j] for j in range(C.shape[1])]
    t = time.time()
    model = _fit(cols, train, p["seed"])
    if fold < 0:
        rows = None
    else:
        g = a["gene"]
        rows = np.flatnonzero((g >= 0) & (a["gene_fold"][np.maximum(g, 0)] == fold))
    pred = _predict(model, cols, rows, C.shape[0])
    return key, model, rows, pred, time.time() - t


def _lomo_task(task: tuple[str, int, int]):
    """Fit without column ``left`` (-1: none), return the within-gene depletion of its top q."""
    kind, left, seed = task
    a, p = parallel.ARRAYS, parallel.PARAMS
    C = a["C"]
    cols = [C[:, j] for j in range(C.shape[1]) if j != left]
    t = time.time()
    model = _fit(cols, a["train"], seed)
    n, rows = C.shape[0], a["pool_rows"]
    if rows.size < n:
        s = np.full(n, np.nan, dtype=np.float32)
        s[rows] = -_predict(model, cols, rows, n)
    else:
        s = -_predict(model, cols, None, n)
    d = depletion(topq_weights(s, p["q"], a["gene"]), a["obs"], a["exp"], p["rho"])
    return kind, left, seed, d, time.time() - t


def train(name: str, methods: list[MethodData], features, loeuf: bool, shet: bool, mode: str, fit_cap: int,
          max_iter: int, learning_rate: float, max_leaf_nodes: int, seed: int, folds: int, bundle: Bundle,
          outdir: Path, target: str = "gnomad_old", feature_transform: str = "raw",
          depletion_dataset: str = "gnomad", pool: np.ndarray | None = None, merge: str = "outer") -> Result:
    """``pool`` (inner merge): training rows, feature ranks and the gnomAD check restricted to these rows."""
    if mode not in ("insample", "oof"):
        raise ValueError("mode must be insample or oof")
    t0 = time.time()
    feats = resolve_features(features, bundle.full_manifest.get("features", []))
    gene = universe_genes(bundle)
    n = gene.size
    columns = build_columns(bundle, feats, methods, loeuf, shet, gene, feature_transform, pool)
    if not columns:
        raise ValueError("Nothing to train on: give --methods and/or --features (and/or --loeuf / --shet).")
    names = [c for c, _ in columns]
    gcols = [c for c in ("loeuf", "shet") if c in names]
    tgt = Target(bundle, target, gene, pool)
    info(f"CHIVES '{name}': {len(names)} columns ({', '.join(names)}), target {target}, "
         f"{tgt.pool.size:,} training rows available ({merge}), mode {mode}")

    rng = np.random.default_rng(seed)
    ngene = int(gene.max()) + 1
    gene_fold = rng.integers(0, folds, size=ngene).astype(np.int8)
    fold_pool = gene_fold[gene[tgt.pool]]
    tasks = []
    for f in ([-1] if mode == "insample" else list(range(folds))):
        tr = np.arange(tgt.pool.size) if f < 0 else np.flatnonzero(fold_pool != f)
        if fit_cap and tr.size > fit_cap:
            tr = np.sort(rng.choice(tr, fit_cap, replace=False))
        tasks.append(("insample" if f < 0 else f"fold{f}", tr, f))
    n_train = max(t[1].size for t in tasks)
    _check_memory(n_train, len(names))
    arrays = {"C": column_matrix(columns), "pool": tgt.pool, "y": tgt.y, "w": tgt.w,
              "gene": gene.astype(np.int32), "gene_fold": gene_fold}
    del columns
    params = {"seed": seed, "max_iter": max_iter, "learning_rate": learning_rate, "max_leaf_nodes": max_leaf_nodes}
    pred = np.full(n, np.nan, dtype=np.float32)
    models, fit_info = {}, []
    for key, model, rows, p, secs in parallel.run(_train_task, tasks, arrays, _fit_bytes(n_train, len(names), n),
                                                  params):
        if rows is None:
            pred[:] = p
        else:
            pred[rows] = p
        models[key] = model
        tr_size = next(t[1].size for t in tasks if t[0] == key)
        fit_info.append({"fit": key, "train_rows": int(tr_size), "scored_rows": int(p.size),
                         "fit_seconds": round(secs, 1)})
        info(f"  fit {key}: {tr_size:,} rows, {secs:.0f}s")
    del arrays
    models = {t[0]: models[t[0]] for t in tasks}
    fit_info.sort(key=lambda r: [t[0] for t in tasks].index(r["fit"]))
    score = -pred

    outdir.mkdir(parents=True, exist_ok=True)
    score_path = outdir / f"{name}_scores.parquet"
    _write_scores(bundle, pred, score_path)
    (outdir / f"{name}_scores.yaml").write_text(yaml.safe_dump({"direction": "lower"}))
    prealign(Method(name=name, label=name, source="user", path=str(score_path.resolve()), column="score",
                    direction="lower"), bundle, score)
    with open(outdir / f"{name}_model.pkl", "wb") as fh:
        pickle.dump({"models": models, "columns": names, "features": feats, "methods": [m.name for m in methods],
                     "gene_columns": gcols, "target": target, "mode": mode, "folds": folds, "seed": seed,
                     "feature_transform": feature_transform}, fh)

    from geneticsgym.analyses.population import load_universe

    uni = load_universe(bundle, depletion_dataset)
    ok = np.isfinite(score) if pool is None else np.isfinite(score) & pool
    rho = uni.rho(ok)
    s_ok = np.where(ok, score, np.nan)
    d_wg = depletion(topq_weights(s_ok, 0.95, gene), uni.obs, uni.exp, rho)
    d_gw = depletion(topq_weights(s_ok, 0.95), uni.obs, uni.exp, rho)
    del s_ok
    res = Result(kind="chives", params={
        "name": name, "columns": names, "features": feats, "methods": [m.name for m in methods],
        "loeuf": loeuf, "shet": shet, "target": target, "mode": mode, "folds": folds, "fit_cap": fit_cap,
        "max_iter": max_iter, "learning_rate": learning_rate, "max_leaf_nodes": max_leaf_nodes, "seed": seed,
        "feature_transform": feature_transform, "depletion_dataset": depletion_dataset, "merge": merge,
        "score_file": str(score_path)})
    res.tables["fits"] = pl.DataFrame(fit_info)
    res.tables["gnomad_depletion"] = pl.DataFrame([{"model": name, "depletion_wg": d_wg, "depletion": d_gw,
                                                    "coverage": float(ok.mean())}])
    if target in IN_SAMPLE_TARGETS:
        res.notes.append("Trained on the gnomAD v4 benchmark counts: its gnomAD results are in sample.")
    (outdir / "chives.json").write_text(json.dumps(res.params, indent=2))
    res.summary = (f"CHIVES '{name}' trained in {time.time() - t0:.0f}s ({mode}, target {target}).\n"
                   f"Columns: {', '.join(names)}\nScores: {score_path}\n\n"
                   + text_table(res.tables["gnomad_depletion"]))
    return res


def lomo(methods: list[MethodData], features, bundle: Bundle, feature_transform: str = "within_gene_rank",
         target: str = "gnomad_old", seeds: list[int] | None = None, fit_cap: int = 10_000_000, max_iter: int = 60,
         learning_rate: float = 0.1, max_leaf_nodes: int = 31, q: float = 0.95,
         depletion_dataset: str = "gnomad", merge: str = "outer") -> Result:
    """Leave-one-method-out ablation of an in-sample CHIVES model, scored by within-gene gnomAD depletion.

    For each method: its own depletion ("alone") and that of the model fitted on the features and every other
    method ("without"). The complete model is refitted under every seed to show the noise floor.
    """
    if len(methods) < 2:
        raise ValueError("leave-one-method-out needs at least two methods.")
    seeds = list(seeds or [0, 1, 2])
    t0 = time.time()
    from geneticsgym.analyses.population import load_universe, merge_pool

    pool = merge_pool(merge, methods)
    feats = resolve_features(features, bundle.full_manifest.get("features", []))
    gene = universe_genes(bundle)
    n = gene.size
    columns = build_columns(bundle, feats, methods, False, False, gene, feature_transform, pool)
    tgt = Target(bundle, target, gene, pool)
    rng = np.random.default_rng(seeds[0])
    tr = np.arange(tgt.pool.size)
    if fit_cap and tr.size > fit_cap:
        tr = np.sort(rng.choice(tr, fit_cap, replace=False))
    _check_memory(tr.size, len(columns))

    uni = load_universe(bundle, depletion_dataset)
    in_pool = np.ones(n, dtype=bool) if pool is None else pool
    rho = uni.rho(in_pool)
    names = [c for c, _ in columns]
    specs = ([("complete", -1, s) for s in seeds]
             + [("without", names.index(md.name), seeds[0]) for md in methods])
    arrays = {"C": column_matrix(columns), "pool": tgt.pool, "y": tgt.y, "w": tgt.w, "train": tr,
              "gene": gene.astype(np.int32), "obs": uni.obs, "exp": uni.exp, "pool_rows": np.flatnonzero(in_pool)}
    del columns
    params = {"max_iter": max_iter, "learning_rate": learning_rate, "max_leaf_nodes": max_leaf_nodes,
              "q": q, "rho": rho}
    per_task = _fit_bytes(tr.size, len(names), int(in_pool.sum())) + n * 24
    workers, threads = parallel.plan(len(specs), per_task)
    info(f"CHIVES leave-one-method-out ({merge}): {len(specs)} in-sample fits on {tr.size:,} rows "
         f"({len(feats)} features as {feature_transform}, {len(methods)} methods); "
         f"{workers} worker(s) x {threads} threads")
    complete, without = {}, {}
    for i, (kind, left, seed, d, secs) in enumerate(parallel.run(_lomo_task, specs, arrays, per_task, params), 1):
        if kind == "complete":
            complete[seed] = d
        else:
            without[names[left]] = d
        info(f"  [{i}/{len(specs)}] {kind if left < 0 else 'without ' + names[left]} (seed {seed}): "
             f"D = {d:.4f} ({secs:.0f}s)")
    del arrays
    complete = {s: complete[s] for s in seeds}
    def alone_of(md: MethodData) -> float:
        return depletion(topq_weights(np.where(in_pool, md.universe(), np.nan), q, gene), uni.obs, uni.exp, rho)

    with ThreadPoolExecutor(max_workers=resources.budget().workers_for(n * 24, cap=len(methods))) as ex:
        alone = dict(zip([md.name for md in methods], ex.map(alone_of, methods)))
    ref = complete[seeds[0]]
    vals = np.array(list(complete.values()))
    rows = [{"method": md.name, "label": md.method.label, "alone": alone[md.name], "without": without[md.name],
             "complete": ref, "complete_lo": float(vals.min()), "complete_hi": float(vals.max()),
             "gap": ref - without[md.name]} for md in methods]
    res = Result(kind="chives_lomo", params={
        "methods": [m.name for m in methods], "features": feats, "feature_transform": feature_transform,
        "target": target, "seeds": seeds, "fit_cap": fit_cap, "max_iter": max_iter, "learning_rate": learning_rate,
        "max_leaf_nodes": max_leaf_nodes, "q": q, "depletion_dataset": depletion_dataset, "merge": merge})
    res.tables["lomo"] = pl.DataFrame(rows).sort("alone", descending=True)
    res.tables["lomo_complete"] = pl.DataFrame({"seed": list(complete), "depletion_wg": list(complete.values())})
    res.notes.append("All fits are in sample: levels are an upper bound, the gaps are comparable.")
    floor = float(vals.max() - vals.min())
    top = res.tables["lomo"].sort("gap", descending=True).head(3).iter_rows(named=True)
    res.summary = (f"Leave-one-method-out ({time.time() - t0:.0f}s): complete model D = {ref:.4f}, "
                   f"range over {len(seeds)} seeds {floor:.4f}.\n"
                   + text_table(res.tables["lomo"].select("label", "alone", "without", "gap"))
                   + "\nLargest losses: " + ", ".join(f"{r['label']} ({r['gap']:.4f})" for r in top))
    return res


def _write_scores(bundle: Bundle, score: np.ndarray, path: Path) -> None:
    """Scores with their variant keys and ensg, in universe order."""
    ensg = bundle.genes.select("gene", "ensg")
    writer = None
    for p in bundle.universe_files:
        keys = pl.read_parquet(p["path"], columns=["chrom", "pos", "ref", "alt", "gene"])
        part = (keys.with_columns(pl.Series("score", score[p["offset"]:p["offset"] + p["n_rows"]]))
                .join(ensg, on="gene", how="left", maintain_order="left")
                .select("chrom", "pos", "ref", "alt", "ensg", "score")
                .filter(pl.col("score").is_not_nan()))
        tbl = part.to_arrow()
        if writer is None:
            writer = pq.ParquetWriter(path, tbl.schema, compression="zstd")
        writer.write_table(tbl.cast(writer.schema) if tbl.schema != writer.schema else tbl)
    if writer is not None:
        writer.close()
    else:  # pragma: no cover
        pq.write_table(pa.table({"score": []}), path)
