"""Descriptions of the published methods, datasets and features, read from the installed package.

Bundles and run folders keep copies of these descriptions (``core/methods.yaml``, ``core/datasets.yaml``,
``full/features.yaml``, and ``methods.tsv`` / ``features.tsv`` next to the tables of a run). A copy says which
methods, datasets and features it holds; the description itself (label, citation, publication year, training
flags, feature label and group) always comes from the package, so that a correction reaches the bundles and runs
written before it.
"""

from __future__ import annotations

import copy
from functools import cache
from pathlib import Path

import polars as pl
import yaml

PKG = Path(__file__).resolve().parent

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
# columns of methods.tsv described by the package, with their value when builtin.yaml omits them
METHOD_DEFAULTS = {"label": None, "population_af": False, "gene_constraint": False, "clinical_labels": "none",
                   "ddd_gene_labels": False, "year": None}


@cache
def _yaml(rel: str, key: str) -> dict:
    return yaml.safe_load((PKG / rel).read_text())[key]


def package_methods() -> dict:
    return copy.deepcopy(_yaml("methods/builtin.yaml", "methods"))


def package_datasets() -> dict:
    return copy.deepcopy(_yaml("datasets/builtin.yaml", "datasets"))


def described(held: dict, package: dict) -> dict:
    """The entries of ``held`` (a bundle's copy), each with the package's description where it has one."""
    return {k: {**copy.deepcopy(v), **package.get(k, {})} for k, v in held.items()}


def feature_meta(name: str) -> dict:
    group = next((g for g, lst in FEATURE_GROUPS.items() if name in lst), "site")
    return {"label": FEATURE_LABELS.get(name, name.replace("_", " ")), "group": group}


def current_methods_table(df: pl.DataFrame) -> pl.DataFrame:
    """A ``methods.tsv`` table with the package's description of its published methods (user methods kept)."""
    pkg = package_methods()
    builtin = (pl.col("source").is_null() | (pl.col("source") == "builtin")) if "source" in df.columns \
        else pl.lit(True)
    out = df
    for col, default in METHOD_DEFAULTS.items():
        vals = {n: m.get(col, n if col == "label" else default) for n, m in pkg.items()}
        dtype = df.schema[col] if col in df.columns else (pl.Int64 if col == "year" else
                                                          pl.Boolean if isinstance(default, bool) else pl.Utf8)
        new = pl.col("name").replace_strict(vals, default=None, return_dtype=dtype)
        keep = pl.col(col) if col in df.columns else pl.lit(None, dtype=dtype)
        out = out.with_columns(pl.when(builtin & pl.col("name").is_in(list(pkg))).then(new).otherwise(keep)
                               .alias(col))
    return out


def package_methods_table() -> pl.DataFrame:
    """A ``methods.tsv`` table of every published method of the package."""
    return current_methods_table(pl.DataFrame({"name": list(package_methods()), "source": "builtin"}))


def current_features_table(df: pl.DataFrame) -> pl.DataFrame:
    """A ``features.tsv`` table with the package's label and group of each feature."""
    meta = {f: feature_meta(f) for f in df["feature"].to_list()}
    return df.with_columns(pl.col("feature").replace_strict({f: m["label"] for f, m in meta.items()}).alias("label"),
                           pl.col("feature").replace_strict({f: m["group"] for f, m in meta.items()}).alias("group"))
