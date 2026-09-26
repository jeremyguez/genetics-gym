"""Benchmark datasets: the shipped ones and user label files.

A user benchmark file has variant keys (see ``methods.userfile``), optionally
``ensg``, and one of:
  * ``is_pos`` (or ``label``) boolean / 0-1      -> binary benchmark
  * ``value``                                     -> continuous benchmark
  * ``observed`` and ``expected``                 -> count benchmark (depletion)
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import polars as pl

from geneticsgym.data.bundle import Bundle, get_bundle
from geneticsgym.methods.userfile import InputError, normalize_keys, read_table

CORE_DEFAULT = ["dd", "chd", "asd", "schema", "epi25", "asc", "clinvar", "genebass", "fine_mapped"]


@dataclass
class Dataset:
    name: str
    label: str
    kind: str                       # binary | continuous | counts
    source: str = "builtin"         # builtin | user
    bundle: str = "core"
    path: str | None = None
    meta: dict = field(default_factory=dict)

    @property
    def is_builtin(self) -> bool:
        return self.source == "builtin"


def builtin_datasets(bundle: Bundle | None = None) -> dict[str, Dataset]:
    b = bundle or get_bundle()
    return {k: Dataset(name=k, label=v.get("label", k), kind=v["kind"], bundle=v.get("bundle", "core"), meta=v)
            for k, v in b.builtin_datasets.items()}


def load_user_labels(path: str | Path) -> tuple[pl.DataFrame, str, bool]:
    """Return (frame with keys [+ensg] and y | value | obs, exp), kind, has_ensg)."""
    raw = read_table(path)
    df, has_gene = normalize_keys(raw, str(path))
    low = {c.lower(): c for c in df.columns}
    keep = ["chrom", "pos", "ref", "alt"] + (["ensg"] if has_gene else [])
    if "observed" in low and "expected" in low:
        out = df.select(keep + [pl.col(low["observed"]).cast(pl.Float64).alias("obs"),
                                pl.col(low["expected"]).cast(pl.Float64).alias("exp")])
        out = out.filter(pl.col("exp").is_not_null() & (pl.col("exp") > 0)).with_columns(pl.col("obs").fill_null(0))
        kind = "counts"
    elif any(k in low for k in ("is_pos", "label", "is_case", "y")):
        col = next(low[k] for k in ("is_pos", "label", "is_case", "y") if k in low)
        c = pl.col(col)
        dtype = df.schema[col]
        if dtype == pl.Utf8:
            y = c.str.to_lowercase().replace_strict(
                {"true": True, "1": True, "case": True, "pathogenic": True, "pos": True,
                 "false": False, "0": False, "control": False, "benign": False, "neg": False},
                default=None, return_dtype=pl.Boolean)
        else:
            y = c.cast(pl.Float64).cast(pl.Boolean)
        out = df.select(keep + [y.alias("y")]).filter(pl.col("y").is_not_null())
        kind = "binary"
    elif "value" in low:
        out = df.select(keep + [pl.col(low["value"]).cast(pl.Float64).alias("y")]).filter(
            pl.col("y").is_not_null() & pl.col("y").is_finite())
        kind = "continuous"
    else:
        raise InputError(f"{path}: need an `is_pos` (binary), `value` (continuous) or "
                         f"`observed` + `expected` (counts) column; found {df.columns}")
    if kind == "binary":
        n_pos = int(out["y"].sum())
        if n_pos == 0 or n_pos == out.height:
            raise InputError(f"{path}: a binary benchmark needs both positive and negative variants.")
    out = out.unique(subset=keep, keep="first")
    return out, kind, has_gene


def dataset_from_file(token: str) -> Dataset:
    name = None
    ref = token
    if "=" in token and not Path(token).exists():
        name, ref = token.split("=", 1)
    p = Path(ref).expanduser()
    if not p.exists():
        raise FileNotFoundError(f"Benchmark file not found: {p}")
    _, kind, _ = load_user_labels(p)
    name = name or p.name.split(".")[0]
    return Dataset(name=name, label=name, kind=kind, source="user", bundle="user", path=str(p.resolve()))


def resolve(tokens: list[str] | str | None, bundle: Bundle | None = None) -> list[Dataset]:
    if tokens is None:
        return []
    if isinstance(tokens, str):
        tokens = [t for t in re.split(r"[,\s]+", tokens) if t]
    b = bundle or get_bundle()
    builtin = builtin_datasets(b)
    by_label = {d.label.lower(): d for d in builtin.values()}
    by_label.update({k.lower(): d for k, d in builtin.items()})
    by_label.update({"ddd": builtin.get("dd"), "clinvar-balanced": builtin.get("clinvar_balanced"),
                     "gnomad_v4": builtin.get("gnomad")})
    out: list[Dataset] = []
    for tok in tokens:
        low = tok.lower()
        if tok.startswith("-") and len(tok) > 1:
            drop = low[1:]
            out = [d for d in out if d.name.lower() != drop and d.label.lower() != drop]
            continue
        if low in ("all", "core"):
            items = [builtin[k] for k in CORE_DEFAULT if k in builtin]
        elif low in by_label and by_label[low] is not None:
            items = [by_label[low]]
        elif Path(tok.split("=", 1)[-1]).expanduser().exists():
            items = [dataset_from_file(tok)]
        else:
            raise ValueError(f"Unknown benchmark {tok!r}. Known: {', '.join(builtin)} or a label file path.")
        for d in items:
            if all(x.name != d.name for x in out):
                out.append(d)
    return out
