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


def log(msg: str) -> None:
    print(f"[{time.time() - T0:7.1f}s] {msg}", flush=True)


def config(path: str | None = None) -> dict:
    cfg = yaml.safe_load(Path(path or HERE / "config.yaml").read_text())
    cfg["work_dir"] = Path(os.path.expanduser(cfg["work_dir"]))
    return cfg


def local(cfg: dict, uri: str) -> Path:
    """Where a gs:// input is staged under work_dir/inputs (same relative layout)."""
    if uri.startswith("hail:"):
        return cfg["work_dir"] / "inputs" / "hail" / uri[5:]
    return cfg["work_dir"] / "inputs" / uri.removeprefix("gs://").rstrip("/")


def stage(cfg: dict, uri: str) -> Path:
    """Copy a gs:// file or folder to work_dir/inputs once (in-region copy, fast on a GCP VM)."""
    dst = local(cfg, uri)
    if uri.startswith("hail:") or dst.exists():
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
