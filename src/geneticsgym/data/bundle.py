"""Location and content of the installed data bundles.

Layout under the data root (``$GGYM_DATA`` or ``~/.cache/geneticsgym/data``)::

    <version>/core/manifest.json
    <version>/core/benchmarks.parquet   labelled (variant, gene) rows, 17 scores,
                                         gene means, within-gene percentiles
    <version>/core/cutoffs.tsv          genome-wide cutoffs (score, partner, quantile)
    <version>/core/genes.parquet        gene code, ensg, LOEUF, s_het
    <version>/full/manifest.json
    <version>/full/universe/NN_chrX.parquet   every scored missense (variant, gene) row
"""

from __future__ import annotations

import csv
import json
from functools import cached_property
from pathlib import Path

import numpy as np
import polars as pl
import yaml

from geneticsgym import config
from geneticsgym.metadata import described, feature_meta, package_datasets, package_methods

KEYS = ["chrom", "pos", "ref", "alt"]


class BundleMissing(RuntimeError):
    pass


class Bundle:
    def __init__(self, root: Path | None = None):
        base = Path(root) if root else config.data_root()
        if (base / "core").exists() or (base / "full").exists():
            self.root = base
        else:
            self.root = base / config.DATA_VERSION

    # ------------------------------------------------------------------ status
    @property
    def core_dir(self) -> Path:
        return self.root / "core"

    @property
    def full_dir(self) -> Path:
        return self.root / "full"

    @property
    def has_core(self) -> bool:
        return (self.core_dir / "manifest.json").exists()

    @property
    def has_full(self) -> bool:
        return (self.full_dir / "manifest.json").exists()

    def require_core(self) -> None:
        if not self.has_core:
            raise BundleMissing(
                f"No GeneticsGym data found in {self.root}. Run `ggym data download` "
                "(or set GGYM_DATA to the folder that contains the bundles)."
            )

    def require_full(self, what: str) -> None:
        if not self.has_full:
            raise BundleMissing(
                f"{what} needs the `full` data bundle (whole missense universe). "
                "Run `ggym data download --bundle full`."
            )

    @cached_property
    def core_manifest(self) -> dict:
        self.require_core()
        return json.loads((self.core_dir / "manifest.json").read_text())

    @cached_property
    def full_manifest(self) -> dict:
        self.require_full("This analysis")
        return json.loads((self.full_dir / "manifest.json").read_text())

    # ------------------------------------------------------------------- core
    @property
    def benchmarks_path(self) -> Path:
        return self.core_dir / "benchmarks.parquet"

    def scan_benchmarks(self) -> pl.LazyFrame:
        self.require_core()
        return pl.scan_parquet(self.benchmarks_path)

    @cached_property
    def builtin_methods(self) -> dict:
        path = self.core_dir / "methods.yaml"
        if not path.exists():
            return package_methods()
        return described(yaml.safe_load(path.read_text())["methods"], package_methods())

    @cached_property
    def builtin_datasets(self) -> dict:
        path = self.core_dir / "datasets.yaml"
        if not path.exists():
            return package_datasets()
        return described(yaml.safe_load(path.read_text())["datasets"], package_datasets())

    @cached_property
    def cutoffs(self) -> dict[tuple[str, str, float], float]:
        """``(column, partner, quantile) -> cutoff``; partner "" for the genome-wide cutoff."""
        self.require_core()
        out: dict[tuple[str, str, float], float] = {}
        with open(self.core_dir / "cutoffs.tsv", newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                out[(r["score"], r["partner"] or "", round(float(r["quantile"]), 6))] = float(r["cutoff"])
        return out

    @cached_property
    def genes(self) -> pl.DataFrame:
        self.require_core()
        return pl.read_parquet(self.core_dir / "genes.parquet")

    # ------------------------------------------------------------------- full
    @cached_property
    def universe_files(self) -> list[dict]:
        """Chromosome partitions in universe order: ``{path, chrom, offset, n_rows}``."""
        parts = self.full_manifest["partitions"]
        return [dict(p, path=self.full_dir / p["file"]) for p in parts]

    @property
    def universe_rows(self) -> int:
        return int(self.full_manifest["n_rows"])

    def universe_columns(self) -> list[str]:
        return list(pl.read_parquet_schema(self.universe_files[0]["path"]).keys())

    def scan_universe(self) -> pl.LazyFrame:
        return pl.scan_parquet([p["path"] for p in self.universe_files])

    def universe_column(self, name: str, dtype=np.float32) -> np.ndarray:
        """One universe column as a numpy array in universe row order."""
        out = np.empty(self.universe_rows, dtype=dtype)
        for p in self.universe_files:
            col = pl.read_parquet(p["path"], columns=[name])[name]
            if dtype == np.float32 or dtype == np.float64:
                arr = col.cast(pl.Float64 if dtype == np.float64 else pl.Float32).fill_null(np.nan).to_numpy()
            else:
                arr = col.fill_null(-1).to_numpy()
            out[p["offset"]:p["offset"] + p["n_rows"]] = arr
        return out

    @cached_property
    def unseen_old(self) -> np.ndarray:
        """Universe rows not observed in the gnomAD old cohort (``train_obs`` = 0), in universe row order."""
        return self.universe_column("train_obs") == 0

    @cached_property
    def identity(self) -> str:
        """Short hash of the bundle location and build times; keys every cache derived from the bundle."""
        import hashlib

        parts = [str(self.root.resolve())]
        for d, ok in ((self.core_dir, self.has_core), (self.full_dir, self.has_full)):
            if ok:
                man = json.loads((d / "manifest.json").read_text())
                parts += [man.get("built_at", ""), man.get("part", ""), ",".join(man.get("methods", []))]
        return hashlib.sha1("|".join(parts).encode()).hexdigest()[:10]

    @cached_property
    def features_meta(self) -> dict:
        path = self.full_dir / "features.yaml"
        return {f: feature_meta(f) for f in yaml.safe_load(path.read_text())["features"]} if path.exists() else {}

    def describe(self) -> dict:
        info = {"root": str(self.root), "core": self.has_core, "full": self.has_full}
        if self.has_core:
            info["core_manifest"] = self.core_manifest
        if self.has_full:
            m = dict(self.full_manifest)
            m.pop("partitions", None)
            info["full_manifest"] = m
        return info


_BUNDLE: Bundle | None = None


def get_bundle(root: Path | str | None = None) -> Bundle:
    global _BUNDLE
    if root is not None:
        return Bundle(Path(root))
    if _BUNDLE is None:
        _BUNDLE = Bundle()
    return _BUNDLE


def reset_bundle() -> None:
    global _BUNDLE
    _BUNDLE = None
