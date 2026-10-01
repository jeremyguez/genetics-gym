"""Shared helpers: configuration, staged input paths, DuckDB connection and source readers."""

from __future__ import annotations

import os
import subprocess
import time
from pathlib import Path

import duckdb
import yaml

HERE = Path(__file__).resolve().parent.parent
KEYS = ["chrom", "pos", "ref", "alt"]
NULL_STRINGS = ["NA", "N/A", "N/a", "n/a", "na", "Na", "NaN", "nan", ""]
BOOL_TRUE = ["true", "t", "1", "yes", "y"]
BOOL_FALSE = ["false", "f", "0", "no", "n"]
T0 = time.time()

# gnomad_methods 0.8.2 gnomad/utils/vep.py (used by 1_extract_base_from_context.py through process_consequences)
CSQ_CODING = [
    "transcript_ablation", "splice_acceptor_variant", "splice_donor_variant", "stop_gained", "frameshift_variant",
    "stop_lost",
    "start_lost", "initiator_codon_variant", "transcript_amplification", "inframe_insertion", "inframe_deletion",
    "missense_variant", "protein_altering_variant",
    "splice_donor_5th_base_variant", "splice_region_variant", "splice_donor_region_variant",
    "splice_polypyrimidine_tract_variant", "incomplete_terminal_codon_variant", "start_retained_variant",
    "stop_retained_variant", "synonymous_variant", "coding_sequence_variant", "coding_transcript_variant",
]
CSQ_NON_CODING = [
    "mature_miRNA_variant", "5_prime_UTR_variant", "3_prime_UTR_variant", "non_coding_transcript_exon_variant",
    "non_coding_exon_variant", "intron_variant", "NMD_transcript_variant", "non_coding_transcript_variant",
    "nc_transcript_variant", "upstream_gene_variant", "downstream_gene_variant", "TFBS_ablation",
    "TFBS_amplification", "TF_binding_site_variant", "regulatory_region_ablation",
    "regulatory_region_amplification", "feature_elongation", "regulatory_region_variant", "feature_truncation",
    "intergenic_variant", "sequence_variant",
]
CSQ_ORDER = CSQ_CODING + CSQ_NON_CODING


def log(msg: str) -> None:
    print(f"[{time.time() - T0:7.1f}s] {msg}", flush=True)


def config(path: str | None = None, level: int | None = None) -> dict:
    """Load config.yaml; at level 2 the `linker`, `scores` and `labels` entries of section `level2` replace the
    level-1 ones of the same name (the level-1 entries stay available under `level1`)."""
    cfg = yaml.safe_load(Path(path or HERE / "config.yaml").read_text())
    cfg["work_dir"] = Path(os.path.expanduser(cfg["work_dir"]))
    if level is not None:
        cfg["level"] = level
    cfg["level1"] = {k: cfg[k] for k in ("linker", "scores", "labels")}
    if cfg["level"] == 2:
        l2 = cfg["level2"]
        cfg["linker"] = l2["linker"]
        cfg["scores"] = {k: l2["scores"].get(k, v) for k, v in cfg["scores"].items()}
        cfg["labels"] = {k: l2["labels"].get(k, v) for k, v in cfg["labels"].items()}
    return cfg


def local(cfg: dict, uri: str) -> Path:
    """Where an input lives: gs:// inputs are staged under work_dir/inputs (same relative layout), `hail:X` are
    export_hail.py outputs (work_dir/inputs/hail/X), `level2:X` are level-2 builds (work_dir/level2/X)."""
    if uri.startswith("hail:"):
        return cfg["work_dir"] / "inputs" / "hail" / uri[5:]
    if uri.startswith("level2:"):
        return cfg["work_dir"] / "level2" / uri[7:]
    return cfg["work_dir"] / "inputs" / uri.removeprefix("gs://").rstrip("/")


def stage(cfg: dict, uri: str) -> Path:
    """Copy a gs:// file or folder to work_dir/inputs once (in-region copy, fast on a GCP VM)."""
    dst = local(cfg, uri)
    if uri.startswith(("hail:", "level2:")) or dst.exists():
        if not dst.exists():
            raise FileNotFoundError(f"{dst} ({uri}) has not been built yet")
        return dst
    plain = dst.with_suffix("") if dst.suffix == ".bgz" else None
    if plain is not None and plain.exists():
        return plain
    dst.parent.mkdir(parents=True, exist_ok=True)
    log(f"staging {uri}")
    subprocess.run(["gsutil", "-q", "-m", "cp", "-r", uri.rstrip("/"), str(dst.parent)], check=True)
    if plain is None:
        return dst
    # block-gzipped text: decompressed on every core, then read in parallel (gzip is read on one core)
    with open(plain, "wb") as out:
        subprocess.run(["bgzip", "-dc", "-@", str(os.cpu_count()), str(dst)], stdout=out, check=True)
    dst.unlink()
    return plain


def connect(cfg: dict) -> duckdb.DuckDBPyConnection:
    tmp = cfg["work_dir"] / "duckdb_tmp"
    tmp.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect()
    con.execute(f"SET memory_limit='{cfg['duckdb']['memory_limit']}'")
    con.execute(f"SET threads={int(cfg['duckdb']['threads'])}")
    con.execute(f"SET temp_directory='{tmp}'")
    con.execute("SET preserve_insertion_order=false")
    return con


def q(name: str) -> str:
    return '"' + name.replace('"', '""') + '"'


def s(value: str) -> str:
    return "'" + value.replace("'", "''") + "'"


def reader(path: Path, parts: str = "**/*.parquet") -> str:
    """DuckDB relation over a parquet file, a Spark parquet folder or a Hail TSV export (read as text)."""
    p = str(path)
    if path.is_dir():
        return f"read_parquet({s(p + '/' + parts)}, union_by_name=true)"
    if p.endswith(".parquet"):
        return f"read_parquet({s(p)})"
    nulls = "[" + ", ".join(s(v) for v in NULL_STRINGS) + "]"
    gz = ", compression='gzip'" if p.endswith((".bgz", ".gz")) else ""
    return f"read_csv({s(p)}, delim='\\t', header=true, quote=''{gz}, nullstr={nulls}, all_varchar=true)"


def key_exprs(con: duckdb.DuckDBPyConnection, rel: str) -> list[str]:
    """chrom, pos, ref, alt from the columns a source has: chrom|chr / pos / ref / alt, or Hail locus / alleles."""
    cols = {r[0] for r in con.execute(f"DESCRIBE SELECT * FROM {rel}").fetchall()}
    if {"pos", "ref", "alt"} <= cols and ({"chrom", "chr"} & cols):
        c = "chrom" if "chrom" in cols else "chr"
        chrom = f"CAST({q(c)} AS VARCHAR)"
        return [f"CASE WHEN {chrom} LIKE 'chr%' THEN {chrom} ELSE 'chr' || {chrom} END AS chrom",
                "TRY_CAST(pos AS BIGINT) AS pos", "CAST(ref AS VARCHAR) AS ref", "CAST(alt AS VARCHAR) AS alt"]
    if {"locus", "alleles"} <= cols:
        locus = "TRY_CAST(locus AS VARCHAR)"
        alleles = "TRY_CAST(alleles AS VARCHAR)"
        for ch in ("[", "]", '"', " "):
            alleles = f"replace({alleles}, {s(ch)}, '')"
        return [f"split_part({locus}, ':', 1) AS chrom", f"TRY_CAST(split_part({locus}, ':', 2) AS BIGINT) AS pos",
                f"split_part({alleles}, ',', 1) AS ref", f"split_part({alleles}, ',', 2) AS alt"]
    raise ValueError(f"no variant key in {rel}: {sorted(cols)}")


def bool_expr(col: str) -> str:
    text = f"lower(TRY_CAST({q(col)} AS VARCHAR))"
    return (f"CASE WHEN {text} IN ({', '.join(s(v) for v in BOOL_TRUE)}) THEN TRUE "
            f"WHEN {text} IN ({', '.join(s(v) for v in BOOL_FALSE)}) THEN FALSE END")
