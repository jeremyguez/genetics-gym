"""Build the ``core`` and ``full`` data bundles from the GeneticsGym source tables.

Maintainer tool (``ggym data build``); users download the bundles instead.

Sources:
  --scores     VSM2 outer table: chrom, pos, ref, alt, ensg, the 17 scores, their per-gene
               ``{score}_mean`` columns, the ``is_pos_*`` labels and, when present, the gnomAD v1
               observed_/expected_ counts, and the de novo observed_/expected_ {dd,asd,chd} counts
               (the ``dd_oe`` / ``asd_oe`` / ``chd_oe`` benchmarks). Columns ``mpc_liftover*`` (MPC v2) are
               read as ``mpc*`` and the table's ``mpc*`` (MPC v4) as ``mpc_v4*``; ``mpc_v4`` is kept for
               validation.
  --oe         separate table with the v1 counts (optional; default: read from --scores).
  --gnomad-v2  sample-level gnomAD cohorts: observed_/expected_ gnomad_new_v2 (the depletion
               benchmark) and gnomad_old_v2 (the CHIVES training target). The v1 counts stay
               available as ``gnomad_v1`` / ``train_v1``.
  --clinvar    ClinVar release table (chrom, pos, ref, alt, ensg, y_new): becomes ``clinvar`` and
               ``clinvar_balanced``; the scores table's ``is_pos_clinvar`` is kept as ``clinvar_2024``.
  --proteingym ProteinGym deep mutational scans mapped to the genome (chrom, pos, ref, alt, ensg,
               DMS_score, assay_id); rows without coordinates are dropped.
  --features   residue / site features per (variant, ensg).
  --genes      TSV with ensg, LOEUF (gnomAD v4), SHET, and optionally LOEUF_V2 (gnomAD v2.1.1).
  --extra-score NAME=PATH
               a built-in method absent from --scores (e.g. REVEL): one score per variant (chrom, pos, ref, alt,
               score), copied to every gene row of the variant; its per-gene means are computed over the universe.
  --gnomad-af  gnomAD v2.1.1 exome allele counts per variant (chrom, pos, ref, alt, AC, AN, AF; PASS sites lifted
               to GRCh38): kept as the universe columns ``gnomad_v2_ac/an/af`` (not CHIVES features), and used to
               score the common variants of the methods in ``COMMON_IS_BENIGN``.

Each source is first split by chromosome in one streaming pass (bounded memory),
then each chromosome is joined and written as one universe partition.

``add_counts`` adds count columns (by default the de novo ones) to an already built bundle.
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
from geneticsgym.metadata import feature_meta, package_datasets, package_methods
from geneticsgym.metrics.cutoffs import CUTOFF_GRID, cutoffs_from_values
from geneticsgym.metrics.depletion import gene_mean, within_gene_percentile

KEYS = ["chrom", "pos", "ref", "alt"]
ROWKEY = KEYS + ["ensg"]
BUILTIN = ["AM", "popEVE", "mpc", "MisFit_S", "MisFit_D", "gmvp", "mcap", "PAI3D", "cpt", "esm1b",
           "ESM_1v", "EVE", "gpn_msa", "cadd", "polyphen", "sift", "phylop"]
# Methods that score rare variants only, whose authors read a common variant as likely benign: with --gnomad-af, a
# missing score of a variant above the allele-frequency threshold in gnomAD v2 exomes gets a value below every scored
# variant (M-CAP: no score above 1% allele frequency in ExAC or 1000 Genomes), and the gene means are recomputed on
# the filled scores
COMMON_IS_BENIGN = {"mcap": (0.0, 0.01)}
GNOMAD_AF = {"gnomad_v2_ac": "AC", "gnomad_v2_an": "AN", "gnomad_v2_af": "AF"}
GNOMAD_AF_TYPES = {"gnomad_v2_ac": pl.Int32, "gnomad_v2_an": pl.Int32, "gnomad_v2_af": pl.Float32}
LABELS = {"dd": "is_pos_dd", "chd": "is_pos_chd", "asd": "is_pos_asd", "schema": "is_pos_schema",
          "epi25": "is_pos_epi25", "asc": "is_pos_asc", "clinvar": "is_pos_clinvar",
          "genebass": "is_pos_genebass", "fine_mapped": "is_pos_fine_mapped", "gnomad_chr20": "is_pos_gnomad"}
# labels kept on some chromosomes only (the binary gnomAD set is used on chr20, as in the manuscript)
LABEL_CHROMS = {"gnomad_chr20": ("chr20",), "gnomad_chr20_v1": ("chr20",)}
# case-control cohorts whose controls overlap the gnomAD old cohort more than their cases: ``{name}_unseen`` keeps
# their variants not observed in that cohort (``train_obs`` = 0)
UNSEEN = ("schema", "epi25")
CLINVAR_NEW = "is_pos_clinvar__release"
OE = {"gnomad_obs": "observed_gnomad_new", "gnomad_exp": "expected_gnomad_new",
      "train_obs": "observed_gnomad_v2_ukb", "train_exp": "expected_gnomad_v2_ukb"}
OE_V2 = {"gnomad_obs": "observed_gnomad_new_v2", "gnomad_exp": "expected_gnomad_new_v2",
         "train_obs": "observed_gnomad_old_v2", "train_exp": "expected_gnomad_old_v2"}
V1_NAMES = {"gnomad_obs": "gnomad_v1_obs", "gnomad_exp": "gnomad_v1_exp",
            "train_obs": "train_v1_obs", "train_exp": "train_v1_exp"}
# de novo variants in the cases of each cohort vs their mutation-rate expectation (count benchmark ``{cohort}_oe``)
DENOVO_OE = {f"{c}_oe_{k}": f"{v}_{c}" for c in ("dd", "asd", "chd") for k, v in (("obs", "observed"),
                                                                                   ("exp", "expected"))}
LEGACY_SCORES = ["mpc_v4"]


def mpc_renames(cols: list[str]) -> dict[str, str]:
    """Source column -> bundle column: ``mpc_liftover*`` (MPC v2) -> ``mpc*``, ``mpc*`` (MPC v4) -> ``mpc_v4*``.

    Empty when the table has no ``mpc_liftover`` columns (its ``mpc`` is then taken as MPC v2)."""
    if not any(c.startswith("mpc_liftover") for c in cols):
        return {}
    out = {}
    for c in cols:
        if c.startswith("mpc_liftover"):
            out[c] = "mpc" + c[len("mpc_liftover"):]
        elif c == "mpc" or (c.startswith("mpc_") and not c.startswith("mpc_v4")):
            out[c] = "mpc_v4" + c[len("mpc"):]
    return out
PAIR_GRID = (0.9, 0.95, 0.99)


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
    rename = rename or {}
    wanted = set(columns)
    cols = [c for c in pf.schema_arrow.names if rename.get(c, c) in wanted]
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


def join_v2_targets(df: pl.DataFrame, targets: pl.DataFrame | None) -> pl.DataFrame:
    """Left-join the gnomAD v2 cohort counts on (variant, ensg); target rows without a gene match
    on the variant alone when that variant is unique among them."""
    cols = list(OE_V2.values())
    if targets is None:
        return df.with_columns([pl.lit(None, pl.Float32).alias(c) for c in cols])
    t = targets.with_columns(pl.col("pos").cast(pl.Int32))
    by_gene = t.filter(pl.col("ensg").is_not_null()).unique(subset=ROWKEY, keep="first")
    df = df.join(by_gene, on=ROWKEY, how="left")
    no_gene = t.filter(pl.col("ensg").is_null()).drop("ensg").filter(pl.len().over(KEYS) == 1)
    if no_gene.height:
        ng = no_gene.rename({c: f"{c}__ng" for c in cols})
        df = (df.join(ng, on=KEYS, how="left")
              .with_columns([pl.coalesce(c, f"{c}__ng").alias(c) for c in cols])
              .drop([f"{c}__ng" for c in cols]))
    return df


def label_exprs(df: pl.DataFrame, chrom: str, clinvar_release: bool, gnomad_v2: bool) -> dict[str, pl.Expr]:
    """Benchmark label of each built-in binary dataset for one chromosome partition."""
    exprs = {k: pl.col(v) for k, v in LABELS.items() if v in df.columns}
    if clinvar_release:
        if "clinvar" in exprs:
            exprs["clinvar_2024"] = exprs.pop("clinvar")
        exprs["clinvar"] = pl.col(CLINVAR_NEW)
    if gnomad_v2:
        if "gnomad_chr20" in exprs:
            exprs["gnomad_chr20_v1"] = exprs.pop("gnomad_chr20")
        exprs["gnomad_chr20"] = (pl.when(pl.col(OE_V2["gnomad_exp"]).is_not_null())
                                 .then(pl.col(OE_V2["gnomad_obs"]) == 0))
    return {k: (e if k not in LABEL_CHROMS or chrom in LABEL_CHROMS[k] else pl.lit(None, pl.Boolean))
            for k, e in exprs.items()}


def _file_md5(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def _write_checksums(d: Path) -> None:
    man_path = d / "manifest.json"
    man = json.loads(man_path.read_text())
    man["files"] = {str(f.relative_to(d)): {"bytes": f.stat().st_size, "md5": _file_md5(f)}
                    for f in sorted(d.rglob("*")) if f.is_file() and f.name != "manifest.json"}
    man_path.write_text(json.dumps(man, indent=2))


def add_counts(data: Path, scores: Path, counts: dict[str, str] | None = None, workdir: Path | None = None) -> Path:
    """Add count columns (bundle column -> source column; default the de novo counts) to a built bundle.

    ``scores`` is a table over the bundle's universe rows (e.g. the ``--scores`` table it was built from), matched
    on (chrom, pos, ref, alt, ensg). Universe partitions are rewritten in place in the same row order; the count
    benchmarks whose columns are now present are added to the core ``datasets.yaml``, and the manifests list the
    new counts and checksums. ``built_at`` is kept, so the caches derived from the bundle stay valid.
    """
    counts = dict(counts or DENOVO_OE)
    root = Path(data)
    if not (root / "full").exists() and (root / config.DATA_VERSION).exists():
        root = root / config.DATA_VERSION
    core_dir, full_dir = root / "core", root / "full"
    if not (full_dir / "manifest.json").exists():
        raise FileNotFoundError(f"No full bundle under {root}")
    missing = [s for s in counts.values() if s not in pq.read_schema(scores).names]
    if missing:
        raise ValueError(f"{scores} has no column {', '.join(missing)}")
    work = Path(workdir) if workdir else root / "_add_counts"
    t0 = time.time()
    info(f"Splitting {Path(scores).name} by chromosome")
    split_by_chrom(Path(scores), ROWKEY + list(counts.values()), work / "src")
    genes = pl.read_parquet(core_dir / "genes.parquet", columns=["ensg", "gene"])
    full_man = json.loads((full_dir / "manifest.json").read_text())
    key = KEYS + ["gene"]
    totals = dict.fromkeys(counts, 0.0)
    for p in full_man["partitions"]:
        path = full_dir / p["file"]
        tbl = pq.read_table(path)
        tbl = tbl.drop_columns([c for c in counts if c in tbl.column_names])
        uni = pl.from_arrow(tbl.select(key))
        src = work / "src" / f"{p['chrom']}.parquet"
        if src.exists():
            s = (pl.read_parquet(src).with_columns(pl.col("pos").cast(pl.Int32))
                 .join(genes, on="ensg", how="left").drop("ensg")
                 .unique(subset=key, keep="first")
                 .select(key + [pl.col(v).cast(pl.Float32).alias(k) for k, v in counts.items()]))
            new = uni.join(s, on=key, how="left", nulls_equal=True, maintain_order="left").drop(key)
        else:
            new = pl.DataFrame({k: pl.Series(k, [None] * uni.height, dtype=pl.Float32) for k in counts})
        if new.height != tbl.num_rows:
            raise RuntimeError(f"{p['file']}: {new.height:,} matched rows for {tbl.num_rows:,} universe rows")
        for k in counts:
            tbl = tbl.append_column(k, new[k].to_arrow())
            totals[k] += float(new[k].sum() or 0)
        tmp = path.with_name(path.name + ".tmp")
        pq.write_table(tbl, tmp, compression="zstd", row_group_size=500_000)
        tmp.replace(path)
        info(f"  {p['chrom']}: {tbl.num_rows:,} rows ({time.time() - t0:.0f}s)")
        del tbl, uni, new
        gc.collect()
    info("Column sums: " + ", ".join(f"{k} {v:,.1f}" for k, v in totals.items()))

    full_man["counts"] = list(dict.fromkeys(full_man.get("counts", []) + list(counts)))
    full_man.setdefault("sources", {})["added_counts"] = str(scores)
    full_man["counts_added_at"] = time.strftime("%Y-%m-%d %H:%M:%S")
    (full_dir / "manifest.json").write_text(json.dumps(full_man, indent=2))
    builtin = package_datasets()
    ds_path = core_dir / "datasets.yaml"
    present = yaml.safe_load(ds_path.read_text())["datasets"]
    for k, v in builtin.items():
        if v["kind"] == "counts" and f"{k}_obs" in full_man["counts"]:
            present[k] = v
    ds_path.write_text(yaml.safe_dump({"datasets": present}, sort_keys=False, allow_unicode=True))
    for d in (core_dir, full_dir):
        _write_checksums(d)
    shutil.rmtree(work, ignore_errors=True)
    info(f"Counts {', '.join(counts)} added to {root} in {time.time() - t0:.0f}s")
    return root


def build(scores: Path, out_root: Path, oe: Path | None = None, features: Path | None = None,
          genes: Path | None = None, workdir: Path | None = None, keep_workdir: bool = False,
          gnomad_v2: Path | None = None, clinvar: Path | None = None, proteingym: Path | None = None,
          extra: dict[str, Path] | None = None, gnomad_af: Path | None = None) -> Path:
    extra = {k: Path(v) for k, v in (extra or {}).items()}
    filled = COMMON_IS_BENIGN if gnomad_af else {}
    unknown = [k for k in extra if k in BUILTIN]
    if unknown:
        raise ValueError(f"{', '.join(unknown)} already come from the --scores table")
    methods = BUILTIN + list(extra)
    out = Path(out_root) / config.DATA_VERSION
    core_dir, full_dir = out / "core", out / "full"
    work = Path(workdir) if workdir else out / "_build"
    for d in (core_dir, full_dir / "universe", work):
        d.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    # ---- 1. split sources by chromosome
    rename = mpc_renames(pq.read_schema(scores).names)
    if rename:
        info("MPC: reading mpc_liftover* as mpc (MPC v2), mpc* as mpc_v4 (validation only)")
    score_cols = (ROWKEY + BUILTIN + LEGACY_SCORES + [f"{m}_mean" for m in BUILTIN] + list(LABELS.values())
                  + ([] if oe else list(OE.values())) + list(DENOVO_OE.values()))
    info("Splitting the score table by chromosome")
    chroms = _chrom_order(split_by_chrom(Path(scores), score_cols, work / "scores", rename=rename))
    for name, path in extra.items():
        info(f"Splitting the {name} scores by chromosome")
        split_by_chrom(path, KEYS + [name], work / f"extra_{name}", rename={"score": name})
    if oe:
        info("Splitting the observed / expected table by chromosome")
        split_by_chrom(Path(oe), ROWKEY + list(OE.values()), work / "oe")
    if gnomad_v2:
        info("Splitting the gnomAD v2 cohort table by chromosome")
        split_by_chrom(Path(gnomad_v2), ROWKEY + list(OE_V2.values()), work / "v2")
    if gnomad_af:
        info("Splitting the gnomAD v2 allele frequencies by chromosome")
        split_by_chrom(Path(gnomad_af), KEYS + list(GNOMAD_AF), work / "af",
                       rename={v: k for k, v in GNOMAD_AF.items()})
    n_filled = dict.fromkeys(filled, 0)
    count_map = ({**OE_V2, **{V1_NAMES[k]: v for k, v in OE.items()}} if gnomad_v2 else dict(OE)) | DENOVO_OE
    written_counts: set[str] = set()
    clin = None
    if clinvar:
        clin = (pl.read_parquet(clinvar, columns=ROWKEY + ["y_new"])
                .filter(pl.col("y_new").is_not_null())
                .with_columns(_norm_chrom(pl.col("chrom")).alias("chrom"), pl.col("pos").cast(pl.Int32),
                              pl.col("y_new").cast(pl.Boolean).alias(CLINVAR_NEW))
                .drop("y_new").unique(subset=ROWKEY, keep="first"))
        info(f"ClinVar release table: {int(clin[CLINVAR_NEW].sum()):,} P/LP, "
             f"{int((~clin[CLINVAR_NEW]).sum()):,} B/LB")
    pg = None
    if proteingym:
        pg = (pl.read_parquet(proteingym, columns=ROWKEY + ["DMS_score", "assay_id"])
              .filter(pl.col("chrom").is_not_null() & pl.col("DMS_score").is_not_null())
              .with_columns(_norm_chrom(pl.col("chrom")).alias("chrom"), pl.col("pos").cast(pl.Int32)))
        info(f"ProteinGym: {pg.height:,} mapped measurements in {pg['assay_id'].n_unique()} assays")
    pg_parts = []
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
        gcols = [c for c in ("LOEUF", "LOEUF_V2", "SHET") if c in header]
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
        for name in extra:
            x = work / f"extra_{name}" / f"{c}.parquet"
            if x.exists():
                x = (pl.read_parquet(x).with_columns(pl.col("pos").cast(pl.Int32), pl.col(name).cast(pl.Float32))
                     .unique(subset=KEYS, keep="first"))
                df = df.join(x, on=KEYS, how="left")
            else:
                df = df.with_columns(pl.lit(None, pl.Float32).alias(name))
        if oe and (work / "oe" / f"{c}.parquet").exists():
            o = pl.read_parquet(work / "oe" / f"{c}.parquet").with_columns(pl.col("pos").cast(pl.Int32))
            o = o.unique(subset=ROWKEY, keep="first")
            df = df.join(o, on=ROWKEY, how="left")
        if gnomad_v2:
            v2 = work / "v2" / f"{c}.parquet"
            df = join_v2_targets(df, pl.read_parquet(v2) if v2.exists() else None)
        if clin is not None:
            df = df.join(clin.filter(pl.col("chrom") == c), on=ROWKEY, how="left")
        if features and (work / "features" / f"{c}.parquet").exists():
            f = pl.read_parquet(work / "features" / f"{c}.parquet").with_columns(pl.col("pos").cast(pl.Int32))
            f = f.unique(subset=ROWKEY, keep="first")
            df = df.join(f, on=ROWKEY, how="left")
        df = df.join(gene_tbl.select("ensg", "gene"), on="ensg", how="left")
        if gnomad_af:
            a = work / "af" / f"{c}.parquet"
            if a.exists():
                a = (pl.read_parquet(a).with_columns(pl.col("pos").cast(pl.Int32),
                                                     *[pl.col(k).cast(t) for k, t in GNOMAD_AF_TYPES.items()])
                     .unique(subset=KEYS, keep="first"))
                df = df.join(a, on=KEYS, how="left")
            else:
                df = df.with_columns([pl.lit(None, t).alias(k) for k, t in GNOMAD_AF_TYPES.items()])
            for m, (v, af) in filled.items():
                common = pl.col(m).is_null() & (pl.col("gnomad_v2_af") > af)
                n_filled[m] += int(df.select(common.sum()).item())
                df = df.with_columns(pl.when(common).then(pl.lit(v)).otherwise(pl.col(m)).alias(m))
        df = df.sort(["pos", "ref", "alt", "gene"]).with_row_index("uid", offset=offset)
        n = df.height

        uni = df.select(
            [pl.col(k) for k in ("chrom", "pos", "ref", "alt", "gene")]
            + [pl.col(m).cast(pl.Float32) for m in methods + LEGACY_SCORES if m in df.columns]
            + [pl.col(src).cast(pl.Float32).alias(dst) for dst, src in count_map.items() if src in df.columns]
            + [pl.col(f2).cast(pl.Float32) for f2 in feat_cols if f2 in df.columns]
            + [pl.col(k) for k in GNOMAD_AF if k in df.columns])
        written_counts.update(dst for dst, src in count_map.items() if src in df.columns)
        fname = f"{i:02d}_{c}.parquet"
        uni.write_parquet(full_dir / "universe" / fname, compression="zstd", row_group_size=500_000)
        parts.append({"file": f"universe/{fname}", "chrom": c, "offset": offset, "n_rows": n})

        ycols = label_exprs(df, c, clinvar_release=clin is not None, gnomad_v2=bool(gnomad_v2))
        if count_map["train_obs"] in df.columns:
            seen = pl.col(count_map["train_obs"])
            ycols |= {f"{k}_unseen": pl.when(seen == 0).then(ycols[k]) for k in UNSEEN if k in ycols}
        keep = pl.any_horizontal([e.is_not_null() for e in ycols.values()])
        if pg is not None:
            pg_c = pg.filter(pl.col("chrom") == c).join(df.select(ROWKEY + ["uid", "gene"]), on=ROWKEY, how="inner")
            pg_parts.append(pg_c)
            keep = keep | pl.col("uid").is_in(pg_c["uid"].unique().implode())
        labelled = df.filter(keep)
        bench_parts.append(
            labelled.select(
                ["uid", "chrom", "pos", "ref", "alt", "ensg", "gene"]
                + [e.alias(f"y__{k}") for k, e in ycols.items()]
                + [pl.col(m).cast(pl.Float32) for m in methods]
                + [pl.col(f"{m}_mean").cast(pl.Float32).alias(f"{m}__gmean") for m in BUILTIN
                   if m not in filled]
            )
        )
        offset += n
        info(f"  {c}: {n:,} universe rows, {labelled.height:,} labelled"
             + "".join(f", {m} common filled {k:,}" for m, k in n_filled.items()) + f" ({time.time() - t0:.0f}s)")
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
    gmean_cols = {}
    for m in methods:
        s = column(m)
        ok = np.isfinite(s)
        for q, v in cutoffs_from_values(s[ok], CUTOFF_GRID).items():
            rows.append({"score": m, "partner": "", "quantile": q, "cutoff": v, "n": int(ok.sum())})
        wp = within_gene_percentile(s, genes_u)
        wpct_cols[f"{m}__wpct"] = wp[uid].astype(np.float32)
        arrays[m] = s
        valid[m] = ok
        if m in extra or m in filled:
            g = gene_mean(s, genes_u).astype(np.float32)
            gmean_cols[f"{m}__gmean"] = g[uid]
            for q, v in cutoffs_from_values(g[np.isfinite(g)], CUTOFF_GRID).items():
                rows.append({"score": f"{m}__gmean", "partner": "", "quantile": q, "cutoff": v,
                             "n": int(np.isfinite(g).sum())})
        info(f"  {m}: cutoffs + within-gene percentiles ({time.time() - t0:.0f}s)")

    # gene-mean cutoffs from the per-gene means broadcast to every row of the gene
    gm_rows = _gene_mean_cutoffs(parts, work, full_dir, skip=set(filled))
    rows.extend(gm_rows)

    # inner (all methods scored) cutoffs
    inner = np.logical_and.reduce([valid[m] for m in methods])
    for m in methods:
        for q, v in cutoffs_from_values(arrays[m][inner], CUTOFF_GRID).items():
            rows.append({"score": m, "partner": "__inner__", "quantile": q, "cutoff": v, "n": int(inner.sum())})

    # head-to-head pair cutoffs on the genome-wide pair intersection
    for ia, a in enumerate(methods):
        for b in methods[ia + 1:]:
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
    bench = bench.with_columns([pl.Series(k, v) for k, v in {**gmean_cols, **wpct_cols}.items()])
    balanced = {"clinvar": clin} if clin is not None else {"clinvar": None}
    if clin is not None:
        balanced["clinvar_2024"] = None
    for name, labels in balanced.items():
        if f"y__{name}" not in bench.columns:
            continue
        keep = downsampled_clinvar_keys(Path(scores), labels=labels)
        col = f"y__{name}_balanced"
        bench = bench.join(keep, on=ROWKEY, how="left").with_columns(
            pl.when(pl.col("_keep")).then(pl.col(f"y__{name}")).otherwise(None).alias(col)
        ).drop("_keep")
        info(f"{name} balanced: {int(bench[col].sum()):,} P/LP and {int((~bench[col]).sum()):,} B/LB in "
             f"{bench.filter(pl.col(col).is_not_null())['ensg'].n_unique():,} genes")
    bench.write_parquet(core_dir / "benchmarks.parquet", compression="zstd")
    info(f"benchmarks.parquet: {bench.height:,} labelled rows")
    tables = {}
    if pg_parts:
        t = (pl.concat(pg_parts).select("uid", "gene", *ROWKEY, pl.col("DMS_score").cast(pl.Float64).alias("value"),
                                        pl.col("assay_id").alias("group"))
             .sort("group", "uid"))
        t.write_parquet(core_dir / "proteingym.parquet", compression="zstd")
        tables["proteingym"] = {"n": t.height, "n_groups": t["group"].n_unique()}
        info(f"proteingym.parquet: {t.height:,} measurements of {t['uid'].n_unique():,} universe variants, "
             f"{t['group'].n_unique()} assays")

    # ---- 6. metadata and manifests
    builtin_methods = package_methods()
    (core_dir / "methods.yaml").write_text(yaml.safe_dump({"methods": {m: builtin_methods[m] for m in methods}},
                                                          sort_keys=False, allow_unicode=True))
    all_ds = {"datasets": package_datasets()}
    present = {k: v for k, v in all_ds["datasets"].items()
               if (k in tables if v.get("table") else f"{k}_obs" in written_counts if v["kind"] == "counts"
                   else f"y__{k}" in bench.columns)}
    (core_dir / "datasets.yaml").write_text(yaml.safe_dump({"datasets": present}, sort_keys=False,
                                                           allow_unicode=True))
    counts = {k.removeprefix("y__"): {"n_pos": int(bench[k].sum()), "n_neg": int((~bench[k]).sum())}
              for k in bench.columns if k.startswith("y__")}
    counts.update(tables)
    sources = {"scores": str(scores), "oe": str(oe) if oe else None,
               "gnomad_v2": str(gnomad_v2) if gnomad_v2 else None, "clinvar": str(clinvar) if clinvar else None,
               "proteingym": str(proteingym) if proteingym else None,
               "features": str(features) if features else None, "genes": str(genes) if genes else None,
               "extra": {k: str(v) for k, v in extra.items()}, "gnomad_af": str(gnomad_af) if gnomad_af else None}
    core_manifest = {"bundle": "core", "data_version": config.DATA_VERSION, "built_with": __version__,
                     "built_at": time.strftime("%Y-%m-%d %H:%M:%S"), "methods": methods,
                     "datasets": counts, "n_benchmark_rows": bench.height, "sources": sources}
    (core_dir / "manifest.json").write_text(json.dumps(core_manifest, indent=2))

    feats_meta = {}
    for f2 in feat_cols:
        feats_meta[f2] = feature_meta(f2)
    (full_dir / "features.yaml").write_text(yaml.safe_dump({"features": feats_meta}, sort_keys=False))
    full_manifest = {"bundle": "full", "data_version": config.DATA_VERSION, "built_with": __version__,
                     "built_at": core_manifest["built_at"], "n_rows": n_rows, "partitions": parts,
                     "methods": methods, "features": feat_cols,
                     "counts": [k for k in count_map if k in written_counts],
                     "allele_frequency": list(GNOMAD_AF) if gnomad_af else [],
                     "common_filled": {m: {"value": v, "af_above": af, "n": n_filled[m]}
                                       for m, (v, af) in filled.items()},
                     "legacy_scores": LEGACY_SCORES if rename else [], "sources": sources}
    (full_dir / "manifest.json").write_text(json.dumps(full_manifest, indent=2))
    for d in (core_dir, full_dir):
        _write_checksums(d)
    if not keep_workdir:
        shutil.rmtree(work, ignore_errors=True)
    info(f"Bundles written to {out} in {time.time() - t0:.0f}s")
    return out


def _gene_mean_cutoffs(parts: list[dict], work: Path, full_dir: Path, skip: set[str] = frozenset()) -> list[dict]:
    rows = []
    for m in BUILTIN:
        if m in skip:
            continue
        vals = []
        for p in parts:
            vals.append(pl.read_parquet(work / "scores" / f"{p['chrom']}.parquet", columns=[f"{m}_mean"])
                        [f"{m}_mean"].cast(pl.Float32).drop_nulls().to_numpy())
        v = np.concatenate(vals)
        v = v[np.isfinite(v)]
        for q, c in cutoffs_from_values(v, CUTOFF_GRID).items():
            rows.append({"score": f"{m}__gmean", "partner": "", "quantile": q, "cutoff": c, "n": int(v.size)})
    return rows


def downsampled_clinvar_keys(scores: Path, seed: int = 0, min_cases: int = 1, min_controls: int = 1,
                             label: str = "is_pos_clinvar", labels: pl.DataFrame | None = None) -> pl.DataFrame:
    """Rows kept in balanced ClinVar: per gene, the majority class is randomly reduced to the minority size.

    Genes need at least ``min_cases`` P/LP and ``min_controls`` B/LB rows. Within each (gene, label)
    group rows are ordered by a seeded hash of (chrom, pos, ref, alt, ensg) cast to the manuscript
    source table's dtypes (String, Int64), so the selection matches the manuscript's (polars 1.40,
    seed 0) whatever dtypes the given table stores.
    ``labels`` (normalised keys + ``CLINVAR_NEW``) replaces the table's own ``label`` column, as the
    manuscript did for a new ClinVar release.
    Returns the kept row keys (normalised chrom, Int32 pos) with ``_keep = True``.
    """
    g = "ensg"
    if labels is None:
        lab = (pl.scan_parquet(scores).filter(pl.col(label).is_not_null())
               .select(*KEYS, g, label).collect())
    else:
        lab = (pl.scan_parquet(scores).select(*KEYS, g)
               .with_columns(_norm_chrom(pl.col("chrom")).alias("_c"), pl.col("pos").cast(pl.Int32).alias("_p"))
               .join(labels.lazy().rename({"chrom": "_c", "pos": "_p"}), on=["_c", "_p", "ref", "alt", g],
                     how="inner")
               .select(*KEYS, g, pl.col(CLINVAR_NEW).alias(label)).collect())
    allowed = (lab.group_by(g).agg(cases=pl.col(label).cast(pl.Int64).sum(), n=pl.col(label).count())
               .filter((pl.col("cases") >= min_cases) & (pl.col("n") - pl.col("cases") >= min_controls))[g])
    keep = (lab.filter(pl.col(g).is_in(allowed.implode()))
            .with_columns(_rand=pl.struct([pl.col(c).cast(pl.Int64 if c == "pos" else pl.String)
                                           for c in [*KEYS, g]]).hash(seed=seed + 1))
            .with_columns(_rank=pl.col("_rand").rank("ordinal").over(g, label),
                          _n_min=pl.min_horizontal(pl.col(label).cast(pl.Int64).sum().over(g),
                                                   (~pl.col(label)).cast(pl.Int64).sum().over(g)))
            .filter(pl.col("_rank") <= pl.col("_n_min")))
    return keep.select(_norm_chrom(pl.col("chrom")).alias("chrom"), pl.col("pos").cast(pl.Int32), "ref", "alt", g,
                       pl.lit(True).alias("_keep"))


if __name__ == "__main__":  # pragma: no cover
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--scores", required=True, type=Path)
    ap.add_argument("--oe", type=Path)
    ap.add_argument("--gnomad-v2", type=Path)
    ap.add_argument("--clinvar", type=Path)
    ap.add_argument("--proteingym", type=Path)
    ap.add_argument("--features", type=Path)
    ap.add_argument("--genes", type=Path)
    ap.add_argument("--out", required=True, type=Path)
    a = ap.parse_args()
    build(a.scores, a.out, a.oe, a.features, a.genes, gnomad_v2=a.gnomad_v2, clinvar=a.clinvar,
          proteingym=a.proteingym)
