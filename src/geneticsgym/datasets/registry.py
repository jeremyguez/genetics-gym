"""Benchmark datasets: the shipped ones and user label files.

A user benchmark file has variant keys (see ``methods.userfile``), optionally
``ensg``, and one of:
  * ``is_pos`` (or ``label``) boolean / 0-1      -> binary benchmark
  * ``value``                                     -> continuous benchmark
  * ``observed`` and ``expected``                 -> count benchmark (depletion)
and optionally ``group`` (e.g. the assay of a deep mutational scan) for ``spearman_macro``.

A sidecar YAML next to the file (``cohort.yaml`` or ``cohort.tsv.yaml``) may give
``name``, ``label``, ``description``, ``citation``, ``n_cases`` / ``n_controls``
(numbers of individuals, for ``rate_ratio``), ``genes`` (a list of ENSG ids or a
file with one per line) to restrict the benchmark to those genes, and ``cutoff_scope``
(``genome`` or ``dataset``: where the top-q cutoffs are taken, see ``engine.cutoffs``).
Files can be registered under a name with ``ggym datasets add``.
"""

from __future__ import annotations

import json
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path

import polars as pl

from geneticsgym import config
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


def _package_datasets() -> dict:
    import yaml

    return yaml.safe_load((Path(__file__).resolve().parent / "builtin.yaml").read_text())["datasets"]


def builtin_datasets(bundle: Bundle | None = None) -> dict[str, Dataset]:
    """The bundle's datasets; keys its ``datasets.yaml`` lacks (e.g. ``cutoff_scope``) come from the package."""
    b = bundle or get_bundle()
    pkg = _package_datasets()
    out = {}
    for k, v in b.builtin_datasets.items():
        meta = {**pkg.get(k, {}), **v}
        out[k] = Dataset(name=k, label=meta.get("label", k), kind=meta["kind"], bundle=meta.get("bundle", "core"),
                         meta=meta)
    # bundles built before the ``{name}_unseen`` columns: derived from the parent and the full bundle's train_obs
    for k, meta in pkg.items():
        if (k not in out and meta.get("unseen_of") in out and b.has_full
                and "train_obs" in b.universe_columns()):
            out[k] = Dataset(name=k, label=meta["label"], kind=meta["kind"], bundle=meta.get("bundle", "core"),
                             meta=meta)
    return out


def load_user_labels(path: str | Path, genes: list[str] | None = None) -> tuple[pl.DataFrame, str, bool]:
    """Return (frame with keys [+ensg] and y | value | obs, exp), kind, has_ensg)."""
    raw = read_table(path)
    df, has_gene = normalize_keys(raw, str(path))
    if genes:
        if not has_gene:
            raise InputError(f"{path}: a gene filter needs an `ensg` column in the benchmark file.")
        df = df.filter(pl.col("ensg").is_in(list(genes)))
    low = {c.lower(): c for c in df.columns}
    keep = ["chrom", "pos", "ref", "alt"] + (["ensg"] if has_gene else [])
    if "group" in low:
        df = df.with_columns(pl.col(low["group"]).cast(pl.Utf8).alias("group"))
        keep.append("group")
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
    out = out.unique(subset=[c for c in keep if c != "group"], keep="first")
    return out, kind, has_gene


META_KEYS = ("description", "citation", "n_cases", "n_controls", "genes", "cutoff_scope")


def read_sidecar(path: str | Path) -> dict:
    from geneticsgym.methods.registry import read_sidecar as _read

    meta = _read(path)
    genes = meta.get("genes")
    if isinstance(genes, str):
        gp = Path(genes).expanduser()
        if not gp.is_absolute():
            gp = Path(path).parent / gp
        meta["genes"] = [x.strip() for x in gp.read_text().split() if x.strip()]
    return meta


def dataset_from_file(token: str, meta: dict | None = None) -> Dataset:
    name = None
    ref = token
    if "=" in token and not Path(token).exists():
        name, ref = token.split("=", 1)
    p = Path(ref).expanduser()
    if not p.exists():
        raise FileNotFoundError(f"Benchmark file not found: {p}")
    meta = {**read_sidecar(p), **(meta or {})}
    _, kind, _ = load_user_labels(p, meta.get("genes"))
    name = name or meta.get("name") or p.name.split(".")[0]
    return Dataset(name=name, label=meta.get("label") or name, kind=kind, source="user", bundle="user",
                   path=str(p.resolve()), meta={k: meta[k] for k in META_KEYS if meta.get(k) is not None})


def _registry_file() -> Path:
    return config.config_dir() / "datasets.json"


def load_registry() -> dict[str, dict]:
    p = _registry_file()
    return json.loads(p.read_text()) if p.exists() else {}


def _save_registry(reg: dict) -> None:
    p = _registry_file()
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(reg, indent=2, sort_keys=True))


def register(name: str, path: str, label: str | None = None, **meta) -> Dataset:
    """Register a benchmark file under ``name`` (sidecar values fill what is not given)."""
    if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_.\-]*", name):
        raise ValueError("Benchmark names must start with a letter and use letters, digits, '_', '-' or '.'.")
    extra = {k: v for k, v in meta.items() if v is not None}
    if label:
        extra["label"] = label
    d = dataset_from_file(f"{name}={Path(path).expanduser().resolve()}", extra)
    reg = load_registry()
    reg[name] = asdict(d)
    _save_registry(reg)
    return d


def unregister(name: str) -> bool:
    reg = load_registry()
    if name in reg:
        del reg[name]
        _save_registry(reg)
        return True
    return False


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
        elif tok in (reg := load_registry()):
            items = [Dataset(**reg[tok])]
        elif Path(tok.split("=", 1)[-1]).expanduser().exists():
            items = [dataset_from_file(tok)]
        else:
            known = ", ".join(list(builtin) + list(load_registry()))
            raise ValueError(f"Unknown benchmark {tok!r}. Known: {known} or a label file path.")
        for d in items:
            if all(x.name != d.name for x in out):
                out.append(d)
    return out
