"""Build the ``core`` and ``full`` data bundles from the GeneticsGym source tables.

Maintainer tool (``ggym data build``); users download the bundles instead.

Sources:
  --scores    VSM2 table: chrom, pos, ref, alt, ensg, the 17 scores, their per-gene
              ``{score}_mean`` columns and the ``is_pos_*`` labels (outer join).
  --oe        table with observed_/expected_ gnomad_new and gnomad_v2_ukb (joined on
              chrom, pos, ref, alt, ensg).
  --features  residue / site features per (variant, ensg).
  --genes     TSV with ensg, LOEUF, SHET.

Each source is first split by chromosome in one streaming pass (bounded memory),
then each chromosome is joined and written as one universe partition.
"""

from __future__ import annotations

import gc
import hashlib
import json
import shutil
import time
from pathlib import Path

import numpy as np
import polars as pl
import pyarrow as pa
import pyarrow.parquet as pq
import yaml

from geneticsgym import __version__, config
from geneticsgym.log import info
from geneticsgym.metrics.cutoffs import CUTOFF_GRID, cutoffs_from_values
from geneticsgym.metrics.depletion import within_gene_percentile

KEYS = ["chrom", "pos", "ref", "alt"]
ROWKEY = KEYS + ["ensg"]
BUILTIN = ["AM", "popEVE", "mpc", "MisFit_S", "MisFit_D", "gmvp", "mcap", "PAI3D", "cpt", "esm1b",
           "ESM_1v", "EVE", "gpn_msa", "cadd", "polyphen", "sift", "phylop"]
LABELS = {"dd": "is_pos_dd", "chd": "is_pos_chd", "asd": "is_pos_asd", "schema": "is_pos_schema",
          "epi25": "is_pos_epi25", "asc": "is_pos_asc", "clinvar": "is_pos_clinvar",
          "genebass": "is_pos_genebass", "fine_mapped": "is_pos_fine_mapped"}
OE = {"gnomad_obs": "observed_gnomad_new", "gnomad_exp": "expected_gnomad_new",
      "train_obs": "observed_gnomad_v2_ukb", "train_exp": "expected_gnomad_v2_ukb"}
PAIR_GRID = (0.9, 0.95, 0.99)
FEATURE_GROUPS = {
    "structural": ["rsasa", "foldx_ddg", "plddt", "mobidb_score", "af2bind_pocket", "druggability_score",
                   "intra_chain_hydrogen_bond", "intra_chain_nonbonded_interaction", "intra_chain_salt_bridge",
                   "ss_loop_coil", "ss_helix", "ss_undefined"],
    "amino_acid": ["delta_hydropathy", "delta_molar_mass", "hydropathy", "molar_mass", "blosum62", "blosum45",
                   "blosum80", "nonpolar_neutral", "polar_neutral", "charged", "aromatic"],
    "mutation": ["mu_snp"],
}
FEATURE_LABELS = {
    "rsasa": "Relative solvent accessibility", "foldx_ddg": "FoldX ΔΔG", "plddt": "AlphaFold pLDDT",
    "mobidb_score": "Disorder (MobiDB)", "delta_hydropathy": "Δ hydropathy", "delta_molar_mass": "Δ molar mass",
    "hydropathy": "Hydropathy (reference)", "molar_mass": "Molar mass (reference)", "blosum62": "BLOSUM62",
    "mu_snp": "Mutation rate", "ss_helix": "Helix", "ss_loop_coil": "Loop / coil", "transmembrane": "Transmembrane",
}


def _chrom_order(chroms: list[str]) -> list[str]:
    def key(c: str):
        s = c.removeprefix("chr")
        return (0, int(s)) if s.isdigit() else (1, {"X": 23, "Y": 24, "M": 25, "MT": 25}.get(s, 99), s)
    return sorted(chroms, key=key)


def _norm_chrom(expr: pl.Expr) -> pl.Expr:
    s = expr.cast(pl.Utf8)
    return pl.when(s.str.starts_with("chr")).then(s).otherwise(pl.lit("chr") + s)


def split_by_chrom(src: Path, columns: list[str], out_dir: Path, rename: dict | None = None) -> list[str]:
    """Stream ``src`` row-group by row-group into ``out_dir/<chrom>.parquet``."""
    done = out_dir / "_done.json"
    if done.exists():
        info(f"  reusing split of {src.name}")
        return json.loads(done.read_text())
    out_dir.mkdir(parents=True, exist_ok=True)
    pf = pq.ParquetFile(src)
    avail = set(pf.schema_arrow.names)
    cols = [c for c in columns if c in avail]
    writers: dict[str, pq.ParquetWriter] = {}
    schema = None
    t0 = time.time()
    for i in range(pf.num_row_groups):
        df = pl.from_arrow(pf.read_row_group(i, columns=cols))
        if rename:
            df = df.rename({k: v for k, v in rename.items() if k in df.columns})
        df = df.with_columns(_norm_chrom(pl.col("chrom")).alias("chrom"))
        for (c,), part in df.partition_by("chrom", as_dict=True).items():
            tbl = part.to_arrow()
            if schema is None:
                schema = tbl.schema
            tbl = tbl.cast(schema)
            if c not in writers:
                writers[c] = pq.ParquetWriter(out_dir / f"{c}.parquet", schema, compression="zstd")
            writers[c].write_table(tbl)
        if i % 20 == 0:
            info(f"  split {src.name}: row group {i + 1}/{pf.num_row_groups} ({time.time() - t0:.0f}s)")
    for w in writers.values():
        w.close()
    done.write_text(json.dumps(list(writers)))
    return list(writers)


def _file_md5(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def build(scores: Path, out_root: Path, oe: Path | None = None, features: Path | None = None,
          genes: Path | None = None, workdir: Path | None = None, keep_workdir: bool = False) -> Path:
    out = Path(out_root) / config.DATA_VERSION
    core_dir, full_dir = out / "core", out / "full"
    work = Path(workdir) if workdir else out / "_build"
    for d in (core_dir, full_dir / "universe", work):
        d.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    # ---- 1. split sources by chromosome
    score_cols = ROWKEY + BUILTIN + [f"{m}_mean" for m in BUILTIN] + list(LABELS.values())
    info("Splitting the score table by chromosome")
    chroms = _chrom_order(split_by_chrom(Path(scores), score_cols, work / "scores"))
    if oe:
        info("Splitting the observed / expected table by chromosome")
        split_by_chrom(Path(oe), ROWKEY + list(OE.values()), work / "oe")
    feat_cols: list[str] = []
    if features:
        schema = pq.read_schema(features)
        feat_cols = [c for c in schema.names if c not in ROWKEY
                     and (pa.types.is_floating(schema.field(c).type) or pa.types.is_integer(schema.field(c).type)
                          or pa.types.is_boolean(schema.field(c).type))]
        info(f"Splitting the feature table by chromosome ({len(feat_cols)} features)")
        split_by_chrom(Path(features), ROWKEY + feat_cols, work / "features")

    # ---- 2. gene dictionary
    ensg = (pl.concat([pl.read_parquet(work / "scores" / f"{c}.parquet", columns=["ensg"]) for c in chroms])
            ["ensg"].drop_nulls().unique().sort())
    gene_tbl = pl.DataFrame({"ensg": ensg}).with_row_index("gene").with_columns(pl.col("gene").cast(pl.Int32))
    if genes:
        with open(genes) as fh:
            header = fh.readline().rstrip("\n").split("\t")
        gcols = [c for c in ("LOEUF", "SHET") if c in header]
        g = (pl.read_csv(genes, separator="\t", columns=["ensg"] + gcols, null_values=["NA", ""],
                         schema_overrides={c: pl.Float64 for c in gcols})
             .unique(subset="ensg", keep="first"))
        g = g.rename({c: c.lower() for c in g.columns if c != "ensg"})
        g = g.with_columns([pl.col(c).cast(pl.Float32) for c in g.columns if c != "ensg"])
        gene_tbl = gene_tbl.join(g, on="ensg", how="left")
    gene_tbl.write_parquet(core_dir / "genes.parquet")
    info(f"{gene_tbl.height:,} genes")

    # ---- 3. universe partitions + labelled rows
    parts, bench_parts = [], []
    offset = 0
    for i, c in enumerate(chroms):
        df = pl.read_parquet(work / "scores" / f"{c}.parquet")
        df = df.with_columns(pl.col("pos").cast(pl.Int32))
        if oe and (work / "oe" / f"{c}.parquet").exists():
            o = pl.read_parquet(work / "oe" / f"{c}.parquet").with_columns(pl.col("pos").cast(pl.Int32))
            o = o.unique(subset=ROWKEY, keep="first")
            df = df.join(o, on=ROWKEY, how="left")
        if features and (work / "features" / f"{c}.parquet").exists():
            f = pl.read_parquet(work / "features" / f"{c}.parquet").with_columns(pl.col("pos").cast(pl.Int32))
            f = f.unique(subset=ROWKEY, keep="first")
            df = df.join(f, on=ROWKEY, how="left")
        df = df.join(gene_tbl.select("ensg", "gene"), on="ensg", how="left")
        df = df.sort(["pos", "ref", "alt", "gene"]).with_row_index("uid", offset=offset)
        n = df.height

        uni_cols = (["uid", "chrom", "pos", "ref", "alt", "gene"] + BUILTIN
                    + [c2 for c2 in OE.values() if c2 in df.columns] + [c2 for c2 in feat_cols if c2 in df.columns])
        uni = df.select(uni_cols).rename({v: k for k, v in OE.items() if v in df.columns})
        uni = uni.with_columns(
            [pl.col(m).cast(pl.Float32) for m in BUILTIN]
            + [pl.col(k).cast(pl.Float32) for k in OE if k in uni.columns]
            + [pl.col(f2).cast(pl.Float32) for f2 in feat_cols if f2 in uni.columns]
        ).drop("uid")
        fname = f"{i:02d}_{c}.parquet"
        uni.write_parquet(full_dir / "universe" / fname, compression="zstd", row_group_size=500_000)
        parts.append({"file": f"universe/{fname}", "chrom": c, "offset": offset, "n_rows": n})

        lab_cols = [v for v in LABELS.values() if v in df.columns]
        labelled = df.filter(pl.any_horizontal([pl.col(v).is_not_null() for v in lab_cols]))
        bench_parts.append(
            labelled.select(
                ["uid", "chrom", "pos", "ref", "alt", "ensg", "gene"]
                + [pl.col(v).alias(f"y__{k}") for k, v in LABELS.items() if v in df.columns]
                + [pl.col(m).cast(pl.Float32) for m in BUILTIN]
                + [pl.col(f"{m}_mean").cast(pl.Float32).alias(f"{m}__gmean") for m in BUILTIN]
            )
        )
        offset += n
        info(f"  {c}: {n:,} universe rows, {labelled.height:,} labelled ({time.time() - t0:.0f}s)")
        del df, uni, labelled
        gc.collect()
    n_rows = offset
    bench = pl.concat(bench_parts)
    del bench_parts

    # ---- 4. per-method genome-wide statistics
    genes_u = np.empty(n_rows, dtype=np.int32)
    for p in parts:
        genes_u[p["offset"]:p["offset"] + p["n_rows"]] = (
            pl.read_parquet(full_dir / p["file"], columns=["gene"])["gene"].fill_null(-1).to_numpy())

    def column(name: str) -> np.ndarray:
        arr = np.empty(n_rows, dtype=np.float32)
        for p in parts:
            arr[p["offset"]:p["offset"] + p["n_rows"]] = (
                pl.read_parquet(full_dir / p["file"], columns=[name])[name].cast(pl.Float32)
                .fill_null(np.nan).to_numpy())
        return arr

    rows: list[dict] = []
    uid = bench["uid"].to_numpy()
    wpct_cols = {}
    valid: dict[str, np.ndarray] = {}
    arrays: dict[str, np.ndarray] = {}
    for m in BUILTIN:
        s = column(m)
        ok = np.isfinite(s)
        for q, v in cutoffs_from_values(s[ok], CUTOFF_GRID).items():
            rows.append({"score": m, "partner": "", "quantile": q, "cutoff": v, "n": int(ok.sum())})
        wp = within_gene_percentile(s, genes_u)
        wpct_cols[f"{m}__wpct"] = wp[uid].astype(np.float32)
        arrays[m] = s
        valid[m] = ok
        info(f"  {m}: cutoffs + within-gene percentiles ({time.time() - t0:.0f}s)")

    # gene-mean cutoffs from the per-gene means broadcast to every row of the gene
    gm_rows = _gene_mean_cutoffs(parts, work, full_dir)
    rows.extend(gm_rows)

    # inner (all 17 scored) cutoffs
    inner = np.logical_and.reduce([valid[m] for m in BUILTIN])
    for m in BUILTIN:
        for q, v in cutoffs_from_values(arrays[m][inner], CUTOFF_GRID).items():
            rows.append({"score": m, "partner": "__inner__", "quantile": q, "cutoff": v, "n": int(inner.sum())})

    # head-to-head pair cutoffs on the genome-wide pair intersection
    for ia, a in enumerate(BUILTIN):
        for b in BUILTIN[ia + 1:]:
            mask = valid[a] & valid[b]
            ca = cutoffs_from_values(arrays[a][mask], PAIR_GRID)
            cb = cutoffs_from_values(arrays[b][mask], PAIR_GRID)
            for q in PAIR_GRID:
                rows.append({"score": a, "partner": b, "quantile": q, "cutoff": ca[q], "n": int(mask.sum())})
                rows.append({"score": b, "partner": a, "quantile": q, "cutoff": cb[q], "n": int(mask.sum())})
    info(f"  pair cutoffs done ({time.time() - t0:.0f}s)")
    del arrays, valid
    gc.collect()
    pl.DataFrame(rows).write_csv(core_dir / "cutoffs.tsv", separator="\t")

    # ---- 5. benchmarks table
    bench = bench.with_columns([pl.Series(k, v) for k, v in wpct_cols.items()])
    if "y__clinvar" in bench.columns:
        bench = bench.with_columns(balanced_clinvar(bench))
    bench.write_parquet(core_dir / "benchmarks.parquet", compression="zstd")
    info(f"benchmarks.parquet: {bench.height:,} labelled rows")

    # ---- 6. metadata and manifests
    pkg = Path(__file__).resolve().parent.parent
    shutil.copy(pkg / "methods" / "builtin.yaml", core_dir / "methods.yaml")
    shutil.copy(pkg / "datasets" / "builtin.yaml", core_dir / "datasets.yaml")
    counts = {k.removeprefix("y__"): {"n_pos": int(bench[k].sum()), "n_neg": int((~bench[k]).sum())}
              for k in bench.columns if k.startswith("y__")}
    sources = {"scores": str(scores), "oe": str(oe) if oe else None,
               "features": str(features) if features else None, "genes": str(genes) if genes else None}
    core_manifest = {"bundle": "core", "data_version": config.DATA_VERSION, "built_with": __version__,
                     "built_at": time.strftime("%Y-%m-%d %H:%M:%S"), "methods": BUILTIN,
                     "datasets": counts, "n_benchmark_rows": bench.height, "sources": sources}
    (core_dir / "manifest.json").write_text(json.dumps(core_manifest, indent=2))

    feats_meta = {}
    for f2 in feat_cols:
        group = next((g for g, lst in FEATURE_GROUPS.items() if f2 in lst), "site")
        feats_meta[f2] = {"label": FEATURE_LABELS.get(f2, f2.replace("_", " ")), "group": group}
    (full_dir / "features.yaml").write_text(yaml.safe_dump({"features": feats_meta}, sort_keys=False))
    full_manifest = {"bundle": "full", "data_version": config.DATA_VERSION, "built_with": __version__,
                     "built_at": core_manifest["built_at"], "n_rows": n_rows, "partitions": parts,
                     "methods": BUILTIN, "features": feat_cols,
                     "counts": {k: k in OE for k in OE}, "sources": sources}
    (full_dir / "manifest.json").write_text(json.dumps(full_manifest, indent=2))
    for d in (core_dir, full_dir):
        man_path = d / "manifest.json"
        man = json.loads(man_path.read_text())
        man["files"] = {str(f.relative_to(d)): {"bytes": f.stat().st_size, "md5": _file_md5(f)}
                        for f in sorted(d.rglob("*")) if f.is_file() and f.name != "manifest.json"}
        man_path.write_text(json.dumps(man, indent=2))
    if not keep_workdir:
        shutil.rmtree(work, ignore_errors=True)
    info(f"Bundles written to {out} in {time.time() - t0:.0f}s")
    return out


def _gene_mean_cutoffs(parts: list[dict], work: Path, full_dir: Path) -> list[dict]:
    rows = []
    for m in BUILTIN:
        vals = []
        for p in parts:
            vals.append(pl.read_parquet(work / "scores" / f"{p['chrom']}.parquet", columns=[f"{m}_mean"])
                        [f"{m}_mean"].cast(pl.Float32).drop_nulls().to_numpy())
        v = np.concatenate(vals)
        v = v[np.isfinite(v)]
        for q, c in cutoffs_from_values(v, CUTOFF_GRID).items():
            rows.append({"score": f"{m}__gmean", "partner": "", "quantile": q, "cutoff": c, "n": int(v.size)})
    return rows


BALANCED_CF = (0.4, 0.6)


def balanced_clinvar(bench: pl.DataFrame, cf: tuple[float, float] = BALANCED_CF) -> pl.Series:
    """ClinVar restricted to genes whose pathogenic fraction lies in ``cf`` (manuscript: [0.4, 0.6]).

    The fraction is ``n_path / (n_path + n_benign)`` over the gene's labelled
    (variant, gene) rows. Rows of the other genes get a null label.
    """
    y = pl.col("y__clinvar")
    frac = y.cast(pl.Float64).mean().over("ensg")
    return (bench.select(pl.when(y.is_not_null() & pl.col("ensg").is_not_null() & frac.is_between(*cf))
                         .then(y).otherwise(None).alias("y__clinvar_balanced"))
            .to_series())


if __name__ == "__main__":  # pragma: no cover
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--scores", required=True, type=Path)
    ap.add_argument("--oe", type=Path)
    ap.add_argument("--features", type=Path)
    ap.add_argument("--genes", type=Path)
    ap.add_argument("--out", required=True, type=Path)
    a = ap.parse_args()
    build(a.scores, a.out, a.oe, a.features, a.genes)
