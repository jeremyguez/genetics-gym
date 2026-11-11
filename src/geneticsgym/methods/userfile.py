"""Reading and validating user score / label files.

Accepted formats: Parquet, TSV, CSV (optionally gzip-compressed). Variant keys
are either four columns (``chrom, pos, ref, alt``; common aliases accepted) or
one ``variant`` column such as ``1-12345-A-G`` or ``chr1:12345:A:G``. An
``ensg`` column (Ensembl gene id) is optional. Coordinates are GRCh38.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import polars as pl
import pyarrow as pa
import pyarrow.csv as pacsv
import pyarrow.parquet as pq

from geneticsgym.log import warn

KEYS = ["chrom", "pos", "ref", "alt"]
_ALIASES = {
    "chrom": ["chrom", "chr", "#chrom", "chromosome", "#chr", "contig", "seqname"],
    "pos": ["pos", "position", "start", "bp", "pos_hg38", "grch38_pos"],
    "ref": ["ref", "reference", "ref_allele", "refallele"],
    "alt": ["alt", "alternate", "alt_allele", "altallele"],
    "ensg": ["ensg", "gene_id", "ensembl_gene_id", "gene", "geneid"],
    "variant": ["variant", "variant_id", "var_id", "id", "locus_alleles"],
}


class InputError(ValueError):
    pass


def read_table(path: str | Path) -> pl.DataFrame:
    p = Path(path)
    name = p.name.lower()
    if name.endswith((".parquet", ".pq")):
        return pl.read_parquet(p)
    sep = "," if ".csv" in name else "\t"
    try:
        return pl.read_csv(p, separator=sep, infer_schema_length=100_000, null_values=["NA", "", ".", "nan"],
                           comment_prefix="##")
    except Exception as exc:  # pragma: no cover - reported to the user
        raise InputError(f"Could not read {p}: {exc}") from exc


def _find(columns: list[str], role: str) -> str | None:
    low = {c.lower(): c for c in columns}
    for a in _ALIASES[role]:
        if a in low:
            return low[a]
    return None


def normalize_keys(df: pl.DataFrame, source: str = "input") -> tuple[pl.DataFrame, bool]:
    """Return ``df`` with canonical ``chrom, pos, ref, alt`` (+ ``ensg``) columns."""
    cols = df.columns
    ren = {}
    for role in ("chrom", "pos", "ref", "alt", "ensg"):
        c = _find(cols, role)
        if c is not None and c != role:
            ren[c] = role
    df = df.rename(ren)
    if not all(k in df.columns for k in KEYS):
        vcol = _find(df.columns, "variant")
        if vcol is None:
            raise InputError(
                f"{source}: need columns chrom, pos, ref, alt (or a `variant` column like 1-12345-A-G); "
                f"found {cols}"
            )
        parts = df[vcol].cast(pl.Utf8).str.replace_all(r"[:_/>]", "-").str.split("-")
        df = df.with_columns(
            parts.list.get(0).alias("chrom"), parts.list.get(1).alias("pos"),
            parts.list.get(2).alias("ref"), parts.list.get(3).alias("alt"),
        )
    bare = pl.col("chrom").cast(pl.Utf8).str.strip_chars().str.replace(r"^(?i:chr)", "").replace({"MT": "M"})
    df = df.with_columns(
        (pl.lit("chr") + bare).alias("chrom"),
        pl.col("pos").cast(pl.Int32, strict=False),
        pl.col("ref").cast(pl.Utf8).str.to_uppercase(),
        pl.col("alt").cast(pl.Utf8).str.to_uppercase(),
    )
    bad = df.filter(pl.col("pos").is_null() | pl.col("ref").is_null() | pl.col("alt").is_null()).height
    if bad == df.height:
        raise InputError(f"{source}: no valid variant keys could be parsed.")
    df = df.filter(pl.col("pos").is_not_null() & pl.col("ref").is_not_null() & pl.col("alt").is_not_null())
    has_gene = "ensg" in df.columns
    if has_gene:
        df = df.with_columns(pl.col("ensg").cast(pl.Utf8).str.replace(r"\.\d+$", ""))
    return df, has_gene


def pick_score_column(df: pl.DataFrame, column: str | None, source: str) -> str:
    if column:
        if column not in df.columns:
            raise InputError(f"{source}: column {column!r} not found (columns: {df.columns})")
        return column
    if "score" in df.columns:
        return "score"
    numeric = [c for c, t in df.schema.items() if t.is_numeric() and c not in KEYS + ["pos"]]
    if len(numeric) == 1:
        return numeric[0]
    raise InputError(
        f"{source}: cannot tell which column holds the score; name it `score` or pass `file:column` "
        f"(numeric columns: {numeric})"
    )


_CHROM_CODE = {**{str(i): i for i in range(1, 23)}, "X": 23, "Y": 24, "M": 25, "MT": 25}
_NUC_CODE = {"A": 0, "C": 1, "G": 2, "T": 3}
GENE_BITS = 17


def variant_key() -> pl.Expr:
    """``chrom, pos, ref, alt`` packed in one UInt64 (null for non-SNVs or unknown contigs)."""
    c = (pl.col("chrom").cast(pl.Utf8).str.strip_chars().str.replace(r"^(?i:chr)", "")
         .replace_strict(_CHROM_CODE, default=None, return_dtype=pl.UInt64))
    r = pl.col("ref").cast(pl.Utf8).str.to_uppercase().replace_strict(_NUC_CODE, default=None,
                                                                       return_dtype=pl.UInt64)
    a = pl.col("alt").cast(pl.Utf8).str.to_uppercase().replace_strict(_NUC_CODE, default=None,
                                                                       return_dtype=pl.UInt64)
    return ((c * (1 << 28) + pl.col("pos").cast(pl.UInt64, strict=False)) * 16 + r * 4 + a).alias("k")


def gene_key(k: np.ndarray, gene: np.ndarray) -> np.ndarray:
    """Variant key combined with a bundle gene code (-1 = no gene)."""
    return (k.astype(np.uint64) << np.uint64(GENE_BITS)) | (gene.astype(np.int64) + 1).astype(np.uint64)


_NULLS = ["NA", "", ".", "nan", "NaN", "null"]
BATCH_ROWS = 1_000_000
_NO_GENE = (1 << 21) - 1


def _is_parquet(path: Path) -> bool:
    return path.name.lower().endswith((".parquet", ".pq"))


def _first_line(path: Path) -> tuple[int, str]:
    """Number of leading ``##`` comment lines and the header line (compressed streams have no readline)."""
    buf = b""
    with pa.input_stream(str(path), compression="detect") as fh:
        while True:
            chunk = fh.read(1 << 16)
            buf += chunk
            lines = buf.split(b"\n")
            complete = lines if not chunk else lines[:-1]
            for i, raw in enumerate(complete):
                if not raw.startswith(b"##"):
                    return i, raw.decode().rstrip("\r")
            if not chunk:
                raise InputError(f"{path}: no header line found.")


def _csv_layout(path: Path) -> tuple[str, int]:
    """Separator and number of leading ``##`` comment lines."""
    sep = "," if ".csv" in path.name.lower() else "\t"
    return sep, _first_line(path)[0]


def _header(path: Path) -> list[str]:
    if _is_parquet(path):
        return list(pl.read_parquet_schema(path).keys())
    sep = "," if ".csv" in path.name.lower() else "\t"
    return _first_line(path)[1].split(sep)


def _batches(path: Path, columns: list[str], text: list[str], numeric: list[str]):
    """Yield polars frames of ``columns``, about ``BATCH_ROWS`` rows each."""
    if _is_parquet(path):
        for b in pq.ParquetFile(path).iter_batches(batch_size=BATCH_ROWS, columns=columns):
            yield pl.from_arrow(b)
        return
    sep, skip = _csv_layout(path)
    types = {c: pa.string() for c in text} | {c: pa.float64() for c in numeric}
    reader = pacsv.open_csv(
        pa.input_stream(str(path), compression="detect"),
        read_options=pacsv.ReadOptions(skip_rows=skip, block_size=64 << 20),
        parse_options=pacsv.ParseOptions(delimiter=sep),
        convert_options=pacsv.ConvertOptions(include_columns=columns, column_types=types, null_values=_NULLS,
                                             strings_can_be_null=True))
    for b in reader:
        yield pl.from_arrow(b)


def load_scores(path: str | Path, column: str | None = None, direction: str = "higher",
                dedup: str = "max") -> tuple[pl.DataFrame, dict]:
    """Load a score file as ``k, s[, ensg]``: packed variant key, score (higher = more deleterious), gene id.

    The file is read in batches of the key, gene and score columns only, with
    variant strings packed on the fly, so a genome-wide file costs a few bytes
    per row. Duplicated keys keep the ``dedup`` (max, mean or min) score.
    """
    src = str(path)
    p = Path(path)
    cols = _header(p)
    ren = {role: c for role in ("chrom", "pos", "ref", "alt", "ensg") if (c := _find(cols, role)) is not None}
    vcol = None
    if not all(k in ren for k in KEYS):
        vcol = _find(cols, "variant")
        if vcol is None:
            raise InputError(f"{src}: need columns chrom, pos, ref, alt (or a `variant` column like 1-12345-A-G); "
                             f"found {cols}")
    key_cols = [ren[k] for k in KEYS if k in ren and vcol is None] + ([vcol] if vcol else [])
    has_gene = "ensg" in ren
    gene_col = ren.get("ensg")
    if column or "score" in cols:
        score = pick_score_column(pl.DataFrame(schema={c: pl.Float64 for c in cols}), column, src)
    else:
        first = next(_batches(p, cols, [], []))
        score = pick_score_column(first.drop([c for c in key_cols + ([gene_col] if gene_col else [])]), None, src)
    text = [c for c in key_cols if c != ren.get("pos")] + ([gene_col] if gene_col else [])
    numeric = [score] + ([ren["pos"]] if "pos" in ren and vcol is None else [])
    read = list(dict.fromkeys(key_cols + ([gene_col] if gene_col else []) + [score]))

    names: dict[str, int] = {}
    ks, ss, es = [], [], []
    n_rows = n_valid = n_bad = 0
    sign = -1.0 if direction == "lower" else 1.0
    for d in _batches(p, read, text, numeric):
        n_rows += d.height
        if vcol is not None:
            parts = d[vcol].cast(pl.Utf8).str.replace_all(r"[:_/>]", "-").str.split("-")
            d = d.with_columns(parts.list.get(0).alias("chrom"), parts.list.get(1).alias("pos"),
                               parts.list.get(2).alias("ref"), parts.list.get(3).alias("alt"))
        else:
            d = d.rename({v: k for k, v in ren.items() if k != v and k != "ensg"})
        s = pl.col(score).cast(pl.Float64, strict=False)
        d = d.filter(s.is_not_null() & s.is_finite())
        n_valid += d.height
        sel = [variant_key(), (s * sign).cast(pl.Float32).alias("s")]
        if has_gene:
            g = d[gene_col].cast(pl.Utf8).str.replace(r"\.\d+$", "")
            for x in g.drop_nulls().unique().to_list():
                names.setdefault(x, len(names))
            d = d.with_columns(g.alias("_g"))
            sel.append(pl.col("_g").replace_strict(names, default=None, return_dtype=pl.UInt32).alias("e"))
        d = d.select(sel)
        n_bad += d["k"].null_count()
        d = d.drop_nulls("k")
        ks.append(d["k"].to_numpy())
        ss.append(d["s"].to_numpy())
        if has_gene:
            es.append(d["e"].fill_null(_NO_GENE).to_numpy().astype(np.uint32))
    if n_valid == 0:
        raise InputError(f"{src}: no finite score in column {score!r}.")
    if n_bad == n_valid:
        raise InputError(f"{src}: no valid SNV keys could be parsed (GRCh38 chrom, pos, single-base ref/alt).")
    if has_gene and sum(x.startswith("ENSG") for x in names) < 0.5 * max(len(names), 1):
        warn(f"{src}: column {gene_col!r} does not hold Ensembl gene ids (ENSG...); it is ignored.")
        has_gene = False
    k = np.concatenate(ks)
    s = np.concatenate(ss)
    del ks, ss
    if has_gene:
        e = np.concatenate(es)
        del es
        key = (k << np.uint64(21)) | e.astype(np.uint64)
    else:
        e = None
        key = k
    order = np.argsort(key, kind="stable")
    key = key[order]
    first = np.flatnonzero(np.r_[True, key[1:] != key[:-1]]) if key.size else np.zeros(0, dtype=np.int64)
    del key
    s_sorted = s[order]
    if dedup == "max":
        s_out = np.maximum.reduceat(s_sorted, first) if first.size else s_sorted
    elif dedup == "min":
        s_out = np.minimum.reduceat(s_sorted, first) if first.size else s_sorted
    else:
        cnt = np.diff(np.r_[first, s_sorted.size])
        s_out = (np.add.reduceat(s_sorted.astype(np.float64), first) / cnt).astype(np.float32)
    keep = order[first]
    out = pl.DataFrame({"k": k[keep], "s": s_out.astype(np.float32)})
    if has_gene:
        labels = pl.Series(list(names), dtype=pl.String)
        codes = pl.Series(e[keep]).cast(pl.UInt32)
        codes = pl.select(pl.when(codes < len(names)).then(codes)).to_series()
        out = out.with_columns(labels.gather(codes).cast(pl.Enum(labels)).alias("ensg"))
    n_unique = out.height
    stats = {"file": src, "column": score, "rows_in_file": n_rows, "rows_with_score": n_valid,
             "rows_not_snv": int(n_bad), "unique_keys": n_unique,
             "duplicates_merged": n_valid - n_bad - n_unique, "has_ensg": has_gene, "direction": direction}
    return out, stats
