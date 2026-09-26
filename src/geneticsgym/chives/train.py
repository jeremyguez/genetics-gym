"""Train a CHIVES-style constraint model on observed / expected missense counts.

Model: scikit-learn ``HistGradientBoostingRegressor`` with Poisson loss, target
O/E weighted by E, on every universe row with an expected count (subsampled to
``fit_cap`` rows per fit). Score = minus the predicted O/E, so that higher means
more deleterious like every other method.

Modes:
  insample  one fit on all genes, scores every row (what one would ship)
  oof       one fit per gene fold, each fold scored by the fit that never saw
            its genes; use it for evaluation on clinical benchmarks

Targets:
  gnomad_v2_ukb  gnomAD v2 + UK Biobank counts (default): disjoint from the
                 gnomAD v4 benchmark, so ``bench -d gnomad`` stays out of sample
  gnomad         the gnomAD v4 new-variant counts of the benchmark itself (as the
                 manuscript's CHIVES v1); gnomAD results are then in sample
"""

from __future__ import annotations

import json
import pickle
import time
from pathlib import Path

import numpy as np
import polars as pl
import pyarrow as pa
import pyarrow.parquet as pq

from geneticsgym import resources
from geneticsgym.analyses.common import Result, text_table
from geneticsgym.data.bundle import Bundle
from geneticsgym.log import info, warn
from geneticsgym.methods.aligned import MethodData, universe_genes
from geneticsgym.metrics.depletion import depletion, topq_weights

PRESETS = {
    "chives_v1": ["rsasa", "foldx_ddg", "plddt", "delta_hydropathy", "blosum62", "delta_molar_mass", "hydropathy",
                  "molar_mass"],
    "none": [],
}
TARGETS = {"gnomad_v2_ukb": ("train_obs", "train_exp"), "gnomad": ("gnomad_obs", "gnomad_exp")}
PREDICT_CHUNK = 4_000_000


def resolve_features(features: str | list[str] | None, available: list[str]) -> list[str]:
    if features is None:
        return []
    if isinstance(features, str):
        out: list[str] = []
        for tok in features.split(","):
            tok = tok.strip()
            if tok in PRESETS:
                out += PRESETS[tok]
            elif tok:
                out.append(tok)
        features = out
    missing = [f for f in features if f not in available]
    if missing:
        raise ValueError(f"Unknown feature(s): {', '.join(missing)}. Available: {', '.join(sorted(available))}")
    return list(dict.fromkeys(features))


def train(name: str, methods: list[MethodData], features, loeuf: bool, shet: bool, mode: str, fit_cap: int,
          max_iter: int, learning_rate: float, max_leaf_nodes: int, seed: int, folds: int, bundle: Bundle,
          outdir: Path, target: str = "gnomad_v2_ukb") -> Result:
    try:
        from sklearn.ensemble import HistGradientBoostingRegressor
    except ImportError as exc:  # pragma: no cover
        raise RuntimeError("CHIVES needs scikit-learn: pip install 'genetics-gym[chives]'") from exc
    if target not in TARGETS:
        raise ValueError(f"target must be one of {', '.join(TARGETS)}")
    if mode not in ("insample", "oof"):
        raise ValueError("mode must be insample or oof")
    t0 = time.time()
    feats = resolve_features(features, bundle.full_manifest.get("features", []))
    columns: list[tuple[str, np.ndarray]] = []
    gene = universe_genes(bundle)
    n = gene.size
    for f in feats:
        columns.append((f, bundle.universe_column(f)))
    for md in methods:
        columns.append((md.name, md.universe()))
    gcols = [c for c, on in (("loeuf", loeuf), ("shet", shet)) if on]
    if gcols:
        gt = bundle.genes
        for c in gcols:
            if c not in gt.columns:
                raise ValueError(f"The data bundle has no gene-level {c}.")
            per_gene = np.full(int(gt["gene"].max()) + 1, np.nan, dtype=np.float32)
            per_gene[gt["gene"].to_numpy()] = gt[c].cast(pl.Float32).fill_null(np.nan).to_numpy()
            columns.append((c, np.where(gene >= 0, per_gene[np.maximum(gene, 0)], np.nan).astype(np.float32)))
    if not columns:
        raise ValueError("Nothing to train on: give --methods and/or --features (and/or --loeuf / --shet).")
    names = [c for c, _ in columns]
    ocol, ecol = TARGETS[target]
    exp_all = bundle.universe_column(ecol)
    obs_all = bundle.universe_column(ocol)
    pool = np.flatnonzero(np.isfinite(exp_all) & (exp_all > 0) & (gene >= 0))
    y = (np.nan_to_num(obs_all[pool]) / exp_all[pool]).astype(np.float64)
    w = exp_all[pool].astype(np.float64)
    del obs_all, exp_all
    info(f"CHIVES '{name}': {len(names)} columns ({', '.join(names)}), target {target}, "
         f"{pool.size:,} training rows available, mode {mode}")

    rng = np.random.default_rng(seed)
    ngene = int(gene.max()) + 1
    gene_fold = rng.integers(0, folds, size=ngene).astype(np.int8)
    fold_pool = gene_fold[gene[pool]]
    specs = [-1] if mode == "insample" else list(range(folds))
    pred = np.full(n, np.nan, dtype=np.float32)
    models = {}
    fit_info = []
    budget = resources.budget()
    per_fit = min(fit_cap, pool.size) * (len(names) + 3) * 8 * 2
    if per_fit > budget.max_memory:
        warn(f"One fit needs about {per_fit / 2**30:.1f} GB, above the memory budget; lower --fit-cap.")
    for f in specs:
        tr = np.arange(pool.size) if f < 0 else np.flatnonzero(fold_pool != f)
        if fit_cap and tr.size > fit_cap:
            tr = np.sort(rng.choice(tr, fit_cap, replace=False))
        X = np.empty((tr.size, len(names)), dtype=np.float64, order="F")
        rows = pool[tr]
        for j, (_, col) in enumerate(columns):
            X[:, j] = col[rows]
        model = HistGradientBoostingRegressor(loss="poisson", max_iter=max_iter, learning_rate=learning_rate,
                                              max_leaf_nodes=max_leaf_nodes, early_stopping=False,
                                              random_state=seed)
        t1 = time.time()
        model.fit(X, y[tr], sample_weight=w[tr])
        del X
        target_rows = np.arange(n) if f < 0 else np.flatnonzero((gene >= 0) & (gene_fold[np.maximum(gene, 0)] == f))
        for a in range(0, target_rows.size, PREDICT_CHUNK):
            r = target_rows[a:a + PREDICT_CHUNK]
            Xp = np.empty((r.size, len(names)), dtype=np.float64, order="F")
            for j, (_, col) in enumerate(columns):
                Xp[:, j] = col[r]
            pred[r] = model.predict(Xp)
        models["insample" if f < 0 else f"fold{f}"] = model
        fit_info.append({"fit": "insample" if f < 0 else f"fold {f}", "train_rows": int(tr.size),
                         "scored_rows": int(target_rows.size), "fit_seconds": round(time.time() - t1, 1)})
        info(f"  fit {fit_info[-1]['fit']}: {tr.size:,} rows, {time.time() - t1:.0f}s")
    del columns
    score = -pred

    outdir.mkdir(parents=True, exist_ok=True)
    score_path = outdir / f"{name}_scores.parquet"
    _write_scores(bundle, score, score_path)
    with open(outdir / f"{name}_model.pkl", "wb") as fh:
        pickle.dump({"models": models, "columns": names, "features": feats, "methods": [m.name for m in methods],
                     "gene_columns": gcols, "target": target, "mode": mode, "folds": folds, "seed": seed}, fh)

    from geneticsgym.analyses.population import Universe

    uni = Universe(bundle, "gnomad")
    ok = np.isfinite(score)
    rho = uni.rho(ok)
    d_wg = depletion(topq_weights(score, 0.95, gene), uni.obs, uni.exp, rho)
    d_gw = depletion(topq_weights(score, 0.95), uni.obs, uni.exp, rho)
    res = Result(kind="chives", params={
        "name": name, "columns": names, "features": feats, "methods": [m.name for m in methods],
        "loeuf": loeuf, "shet": shet, "target": target, "mode": mode, "folds": folds, "fit_cap": fit_cap,
        "max_iter": max_iter, "learning_rate": learning_rate, "max_leaf_nodes": max_leaf_nodes, "seed": seed,
        "score_file": str(score_path)})
    res.tables["fits"] = pl.DataFrame(fit_info)
    res.tables["gnomad_depletion"] = pl.DataFrame([{"model": name, "depletion_wg": d_wg, "depletion": d_gw,
                                                    "coverage": float(ok.mean())}])
    if target == "gnomad":
        res.notes.append("Trained on the gnomAD v4 benchmark counts: its gnomAD results are in sample.")
    (outdir / "chives.json").write_text(json.dumps(res.params, indent=2))
    res.summary = (f"CHIVES '{name}' trained in {time.time() - t0:.0f}s ({mode}, target {target}).\n"
                   f"Columns: {', '.join(names)}\nScores: {score_path}\n\n"
                   + text_table(res.tables["gnomad_depletion"]))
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
