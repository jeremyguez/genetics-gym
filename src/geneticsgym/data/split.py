"""Open and internal parts of a data bundle.

The values of a few sources cannot be redistributed openly (``RESTRICTED_METHODS`` and
``RESTRICTED_FEATURES``: CADD, M-CAP, PrimateAI-3D, REVEL, FoldX and the PhosphoSitePlus modification sites), and
the expected counts (universe columns ending in ``_exp``) are held back until gnomAD releases them. ``split``
writes a complete bundle as two parts holding the same rows in the same order::

    open/core, open/full          everything else; inner-merge cutoffs recomputed on the open methods
    internal/core, internal/full  the restricted columns, their cutoffs and metadata

``merge`` adds an internal part to an installed open bundle. Every manifest records its ``part``
(``open``, ``partial`` or ``complete``) and, under ``restricted``, what the bundle lacks.
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
from pathlib import Path

import numpy as np
import polars as pl
import yaml

from geneticsgym import config
from geneticsgym.log import info
from geneticsgym.metrics.cutoffs import CUTOFF_GRID, cutoffs_from_values

RESTRICTED_METHODS = ["cadd", "mcap", "PAI3D", "REVEL"]
PSP_FEATURES = ["acetylation", "methylation", "phosphorylation", "SUMOylation", "ubiquitination"]
RESTRICTED_FEATURES = ["foldx_ddg", *PSP_FEATURES]
LABELS = {"cadd": "CADD", "mcap": "M-CAP", "PAI3D": "PrimateAI-3D", "REVEL": "REVEL", "foldx_ddg": "FoldX ΔΔG",
          **{f: f"{f[0].upper()}{f[1:]} (PhosphoSitePlus)" for f in PSP_FEATURES}}
EXPECTED_LABEL = "expected counts"
EXPECTED_NOTE = ("The open data do not hold the expected counts: they will be released with a later version of "
                 "gnomAD. Broad Institute accounts: `ggym data download --internal`.")
PAI3D_CONTACT = "Konrad Karczewski <konradk@broadinstitute.org>"
INTERNAL_NOTE = (
    "The internal data hold CADD, M-CAP, REVEL, FoldX, PhosphoSitePlus and PrimateAI-3D values, whose licenses do "
    "not allow open redistribution, and the expected counts, which will be released with a later version of "
    "gnomAD; they are for Broad Institute users only.\n"
    "PrimateAI-3D scores are provided under an Illumina academic license held by Konrad Karczewski: we are "
    f"bound by a reuse restriction. Contact {PAI3D_CONTACT} with any questions about their reuse, and before "
    "using them beyond your own research or sharing them."
)
INNER = "__inner__"
UNIVERSE_WRITE = {"compression": "zstd", "row_group_size": 500_000}


def is_restricted(column: str) -> bool:
    """A restricted method (``cadd``), one of its derived columns (``cadd__gmean``) or a restricted feature."""
    return column.split("__", 1)[0] in RESTRICTED_METHODS or column in RESTRICTED_FEATURES


def is_expected(column: str) -> bool:
    """An expected-count column of the universe (``gnomad_exp``, ``train_exp``, ``dd_oe_exp``, ...)."""
    return column.endswith("_exp")


def missing(bundle) -> dict[str, list[str]]:
    """Labels of the restricted methods, features and counts the installed bundle lacks, by kind."""
    out: dict[str, list[str]] = {"methods": [], "features": [], "counts": []}
    for ok, man in ((bundle.has_core, lambda: bundle.core_manifest), (bundle.has_full, lambda: bundle.full_manifest)):
        if ok:
            r = man().get("restricted") or {}
            for kind in ("methods", "features"):
                out[kind] += [LABELS.get(n, n) for n in r.get(kind, []) if LABELS.get(n, n) not in out[kind]]
            if r.get("counts") and not out["counts"]:
                out["counts"] = [EXPECTED_LABEL]
    order = [LABELS[n] for n in RESTRICTED_METHODS + RESTRICTED_FEATURES]
    return {k: sorted(v, key=lambda x: order.index(x) if x in order else len(order)) for k, v in out.items()}


def missing_labels(bundle) -> list[str]:
    m = missing(bundle)
    return m["methods"] + m["features"] + m["counts"]


def counts_held(bundle, dataset: str) -> bool:
    """Whether the installed bundle is an open part that holds back the expected counts of ``dataset``."""
    if not bundle.has_full:
        return False
    return f"{dataset}_exp" in (bundle.full_manifest.get("restricted") or {}).get("counts", [])


def require_counts(bundle, columns: list[str], what: str) -> None:
    """Raise when the universe lacks count ``columns``, saying so when the open part holds them back."""
    have = bundle.universe_columns()
    lacking = [c for c in columns if c not in have]
    if not lacking:
        return
    held = (bundle.full_manifest.get("restricted") or {}).get("counts", [])
    if any(c in held for c in lacking):
        raise ValueError(f"{what} needs {' / '.join(lacking)}. {EXPECTED_NOTE}")
    raise ValueError(f"The installed full bundle has no {' / '.join(lacking)} column for {what[0].lower()}{what[1:]}; "
                     "rebuild or update the bundle.")


def _md5(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        while chunk := fh.read(8 * 1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def _files(d: Path) -> dict:
    return {str(f.relative_to(d)): {"bytes": f.stat().st_size, "md5": _md5(f)}
            for f in sorted(d.rglob("*")) if f.is_file() and f.name != "manifest.json"}


def _write_manifest(d: Path, man: dict) -> None:
    man = dict(man, files=_files(d))
    (d / "manifest.json").write_text(json.dumps(man, indent=2))


def _link(src: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    try:
        os.link(src, dst)
    except OSError:
        shutil.copy2(src, dst)


def _replace_parquet(df: pl.DataFrame, path: Path, **kw) -> None:
    tmp = path.with_suffix(".parquet.tmp")
    df.write_parquet(tmp, **kw)
    os.replace(tmp, path)


def _yaml(path: Path, key: str) -> dict:
    return yaml.safe_load(path.read_text())[key] if path.exists() else {}


def _dump(path: Path, key: str, entries: dict) -> None:
    path.write_text(yaml.safe_dump({key: entries}, sort_keys=False, allow_unicode=True))


def _read_cutoffs(path: Path) -> pl.DataFrame:
    return pl.read_csv(path, separator="\t", infer_schema_length=None,
                       schema_overrides={"score": pl.Utf8, "partner": pl.Utf8})


def _restricted_rows() -> pl.Expr:
    base = pl.col("score").str.split("__").list.first()
    return base.is_in(RESTRICTED_METHODS) | pl.col("partner").fill_null("").is_in(RESTRICTED_METHODS)


def _inner_rows(root: Path, methods: list[str]) -> list[dict]:
    """Genome-wide cutoffs of each method on the rows scored by all of ``methods`` (the inner merge)."""
    from geneticsgym.data.bundle import Bundle

    b = Bundle(root)
    mask = None
    for m in methods:
        ok = np.isfinite(b.universe_column(m))
        mask = ok if mask is None else mask & ok
    rows = []
    for m in methods:
        vals = b.universe_column(m)[mask]
        for q, v in cutoffs_from_values(vals, CUTOFF_GRID).items():
            rows.append({"score": m, "partner": INNER, "quantile": q, "cutoff": v, "n": int(mask.sum())})
    return rows


# ------------------------------------------------------------------------------------------------ split
def split(src: str | Path, dst: str | Path, version: str = config.DATA_VERSION) -> dict[str, Path]:
    """Write the open and internal parts of the complete bundle ``src`` (holding core/ and full/) under ``dst``."""
    src, dst = Path(src), Path(dst)
    for part in ("open", "internal"):
        shutil.rmtree(dst / part, ignore_errors=True)
    if (src / "core" / "manifest.json").exists():
        _split_core(src, dst / "open" / "core", dst / "internal" / "core", version)
    if (src / "full" / "manifest.json").exists():
        _split_full(src / "full", dst / "open" / "full", dst / "internal" / "full", version)
    return {"open": dst / "open", "internal": dst / "internal"}


def _complete_manifest(d: Path) -> dict:
    man = json.loads((d / "manifest.json").read_text())
    if man.get("part", "complete") != "complete":
        raise ValueError(f"{d} is the {man['part']} part of a bundle; split needs a complete bundle")
    return man


def _split_core(root: Path, op: Path, it: Path, version: str) -> None:
    src = root / "core"
    man = _complete_manifest(src)
    op.mkdir(parents=True)
    it.mkdir(parents=True)
    rmeth = [m for m in man["methods"] if m in RESTRICTED_METHODS]
    open_methods = [m for m in man["methods"] if m not in RESTRICTED_METHODS]

    bench = pl.read_parquet(src / "benchmarks.parquet")
    rcols = [c for c in bench.columns if is_restricted(c)]
    bench.drop(rcols).write_parquet(op / "benchmarks.parquet", compression="zstd")
    bench.select("uid", *rcols).write_parquet(it / "benchmarks.parquet", compression="zstd")

    cut = _read_cutoffs(src / "cutoffs.tsv")
    inner = pl.col("partner").fill_null("") == INNER
    open_cut = cut.filter(~_restricted_rows() & ~inner)
    if (root / "full" / "manifest.json").exists():
        new = pl.DataFrame(_inner_rows(root, open_methods), schema=cut.schema)
        open_cut = pl.concat([open_cut, new])
    open_cut.write_csv(op / "cutoffs.tsv", separator="\t")
    cut.filter(_restricted_rows() | inner).write_csv(it / "cutoffs.tsv", separator="\t")

    methods = _yaml(src / "methods.yaml", "methods")
    _dump(op / "methods.yaml", "methods", {k: v for k, v in methods.items() if k not in RESTRICTED_METHODS})
    _dump(it / "methods.yaml", "methods", {k: v for k, v in methods.items() if k in RESTRICTED_METHODS})
    for f in src.iterdir():
        if f.name not in ("benchmarks.parquet", "cutoffs.tsv", "methods.yaml", "manifest.json"):
            _link(f, op / f.name)

    base = {k: v for k, v in man.items() if k != "files"}
    _write_manifest(op, dict(base, data_version=version, part="open", methods=open_methods,
                             restricted={"methods": rmeth, "features": []}))
    _write_manifest(it, {"bundle": "core", "part": "internal", "data_version": version,
                         "built_at": man["built_at"], "methods": man["methods"], "restricted_methods": rmeth,
                         "benchmark_columns": bench.columns, "n_benchmark_rows": bench.height})
    info(f"core: open {len(open_methods)} methods, internal {', '.join(rmeth)}")


def _split_full(src: Path, op: Path, it: Path, version: str) -> None:
    man = _complete_manifest(src)
    rmeth = [m for m in man["methods"] if m in RESTRICTED_METHODS]
    rfeat = [f for f in man.get("features", []) if f in RESTRICTED_FEATURES]
    rexp = [c for c in man.get("counts", []) if is_expected(c)]
    columns = None
    for p in man["partitions"]:
        df = pl.read_parquet(src / p["file"])
        columns = columns or df.columns
        for d in (op, it):
            (d / p["file"]).parent.mkdir(parents=True, exist_ok=True)
        df.drop(rmeth + rfeat + rexp).write_parquet(op / p["file"], **UNIVERSE_WRITE)
        df.select(rmeth + rfeat + rexp).write_parquet(it / p["file"], **UNIVERSE_WRITE)
        info(f"  full: {p['file']} split")
    feats = _yaml(src / "features.yaml", "features")
    _dump(op / "features.yaml", "features", {k: v for k, v in feats.items() if k not in rfeat})
    _dump(it / "features.yaml", "features", {k: v for k, v in feats.items() if k in rfeat})
    for f in src.iterdir():
        if f.is_file() and f.name not in ("features.yaml", "manifest.json"):
            _link(f, op / f.name)

    base = {k: v for k, v in man.items() if k != "files"}
    _write_manifest(op, dict(base, data_version=version, part="open",
                             methods=[m for m in man["methods"] if m not in rmeth],
                             features=[f for f in man.get("features", []) if f not in rfeat],
                             counts=[c for c in man.get("counts", []) if c not in rexp],
                             restricted={"methods": rmeth, "features": rfeat, "counts": rexp}))
    _write_manifest(it, {"bundle": "full", "part": "internal", "data_version": version,
                         "built_at": man["built_at"], "methods": man["methods"], "features": man.get("features", []),
                         "counts": man.get("counts", []),
                         "restricted_methods": rmeth, "restricted_features": rfeat, "restricted_counts": rexp,
                         "universe_columns": columns,
                         "partitions": [{"file": p["file"], "n_rows": p["n_rows"]} for p in man["partitions"]]})


# ------------------------------------------------------------------------------------------------ merge
def merge(root: str | Path, internal: str | Path, skip: set[str] | frozenset = frozenset()) -> list[str]:
    """Add the internal part under ``internal`` (core/, full/) to the bundle installed in ``root``.

    ``skip``: restricted names left out (e.g. ``{"PAI3D"}``). Returns the names added.
    """
    added: list[str] = []
    for b, fn in (("core", _merge_core), ("full", _merge_full)):
        it = Path(internal) / b
        dst = Path(root) / b
        if (it / "manifest.json").exists() and (dst / "manifest.json").exists():
            added += [n for n in fn(dst, it, set(skip)) if n not in added]
    return added


def _check(man: dict, im: dict, d: Path) -> None:
    if man.get("part", "complete") == "complete":
        return
    for k in ("data_version", "built_at"):
        if man.get(k) != im.get(k):
            raise ValueError(f"{d}: internal part {k} {im.get(k)} does not match the installed bundle's {man.get(k)}")


def _merge_core(dst: Path, it: Path, skip: set[str]) -> list[str]:
    man = json.loads((dst / "manifest.json").read_text())
    im = json.loads((it / "manifest.json").read_text())
    _check(man, im, dst)
    have = set(man["methods"])
    add = [m for m in im["restricted_methods"] if m not in have and m not in skip]
    if not add:
        return []
    bench = pl.read_parquet(dst / "benchmarks.parquet")
    extra = pl.read_parquet(it / "benchmarks.parquet")
    if not bench["uid"].equals(extra["uid"]):
        raise ValueError(f"{it}: internal benchmark rows do not match the installed ones")
    cols = [c for c in extra.columns if c != "uid" and c.split("__", 1)[0] in add]
    bench = pl.concat([bench, extra.select(cols)], how="horizontal")
    _replace_parquet(bench.select([c for c in im["benchmark_columns"] if c in bench.columns]),
                     dst / "benchmarks.parquet", compression="zstd")

    methods = [m for m in im["methods"] if m in have or m in add]
    complete = set(methods) == set(im["methods"])
    cut = _read_cutoffs(dst / "cutoffs.tsv")
    icut = _read_cutoffs(it / "cutoffs.tsv")
    inner = pl.col("partner").fill_null("") == INNER
    base = pl.col("score").str.split("__").list.first()
    partner = pl.col("partner").fill_null("")
    new = base.is_in(methods) & partner.is_in(["", *methods]) & (base.is_in(add) | partner.is_in(add))
    rows = [cut.filter(~inner), icut.filter(~inner & new)]
    if complete:
        rows.append(icut.filter(inner))
    pl.concat(rows).write_csv(dst / "cutoffs.tsv", separator="\t")

    entries = {**_yaml(dst / "methods.yaml", "methods"), **_yaml(it / "methods.yaml", "methods")}
    _dump(dst / "methods.yaml", "methods", {m: entries[m] for m in methods})
    left = [m for m in im["restricted_methods"] if m not in methods]
    man = {k: v for k, v in man.items() if k != "files"}
    _write_manifest(dst, dict(man, methods=methods, part="complete" if complete else "partial",
                              restricted={"methods": left, "features": []}))
    return add


def _merge_full(dst: Path, it: Path, skip: set[str]) -> list[str]:
    man = json.loads((dst / "manifest.json").read_text())
    im = json.loads((it / "manifest.json").read_text())
    _check(man, im, dst)
    have = set(man["methods"]) | set(man.get("features", [])) | set(man.get("counts", []))
    rexp = im.get("restricted_counts", [])
    add = [n for n in im["restricted_methods"] + im["restricted_features"] + rexp if n not in have and n not in skip]
    if not add:
        return []
    sizes = {p["file"]: p["n_rows"] for p in im["partitions"]}
    for p in man["partitions"]:
        df = pl.read_parquet(dst / p["file"])
        extra = pl.read_parquet(it / p["file"], columns=add)
        if df.height != extra.height or sizes.get(p["file"]) != df.height:
            raise ValueError(f"{it / p['file']}: {extra.height:,} internal rows for {df.height:,} installed rows")
        df = pl.concat([df, extra], how="horizontal")
        _replace_parquet(df.select([c for c in im["universe_columns"] if c in df.columns]), dst / p["file"],
                         **UNIVERSE_WRITE)
    methods = [m for m in im["methods"] if m in have or m in add]
    features = [f for f in im["features"] if f in have or f in add]
    feats = {**_yaml(dst / "features.yaml", "features"), **_yaml(it / "features.yaml", "features")}
    _dump(dst / "features.yaml", "features", {f: feats[f] for f in im["features"] if f in feats and f in features})
    counts = [c for c in im.get("counts", man.get("counts", [])) if c in have or c in add]
    left_m = [m for m in im["restricted_methods"] if m not in methods]
    left_f = [f for f in im["restricted_features"] if f not in features]
    left_c = [c for c in rexp if c not in counts]
    man = {k: v for k, v in man.items() if k != "files"}
    _write_manifest(dst, dict(man, methods=methods, features=features, counts=counts,
                              part="partial" if left_m or left_f or left_c else "complete",
                              restricted={"methods": left_m, "features": left_f, "counts": left_c}))
    return add
