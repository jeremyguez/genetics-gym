import re
from pathlib import Path

import polars as pl
import yaml

from geneticsgym import metadata
from geneticsgym.data.bundle import Bundle
from geneticsgym.figures.render import refresh_metadata

PKG = Path(metadata.__file__).resolve().parent


def _stale_bundle(tmp_path):
    core, full = tmp_path / "core", tmp_path / "full"
    core.mkdir()
    full.mkdir()
    methods = metadata.package_methods()
    held = {"phylop": dict(methods["phylop"], year=1900, label="old"), "sift": methods["sift"]}
    (core / "methods.yaml").write_text(yaml.safe_dump({"methods": held}))
    ds = metadata.package_datasets()
    name = next(iter(ds))
    (core / "datasets.yaml").write_text(yaml.safe_dump({"datasets": {name: dict(ds[name], label="old")}}))
    (full / "features.yaml").write_text(yaml.safe_dump({"features": {"rsasa": {"label": "old", "group": "x"}}}))
    return Bundle(tmp_path), methods, ds, name


def test_bundle_holds_methods_package_describes_them(tmp_path):
    b, methods, ds, name = _stale_bundle(tmp_path)
    assert set(b.builtin_methods) == {"phylop", "sift"}
    assert b.builtin_methods["phylop"] == methods["phylop"]
    assert b.builtin_datasets == {name: ds[name]}
    assert b.features_meta == {"rsasa": metadata.feature_meta("rsasa")}


def test_run_tables_take_the_package_description(tmp_path):
    pl.DataFrame({"name": ["phylop", "mine"], "label": ["old", "Mine"], "source": ["builtin", "user"],
                  "population_af": [True, True], "clinical_labels": ["none", "none"],
                  "ddd_gene_labels": [False, False], "year": [1900, 2020]}).write_csv(tmp_path / "methods.tsv",
                                                                                   separator="\t")
    pl.DataFrame({"feature": ["rsasa"], "label": ["old"], "group": ["x"]}).write_csv(tmp_path / "features.tsv",
                                                                                   separator="\t")
    refresh_metadata(tmp_path)
    m = pl.read_csv(tmp_path / "methods.tsv", separator="\t").rows_by_key("name", named=True, unique=True)
    pkg = metadata.package_methods()["phylop"]
    assert (m["phylop"]["year"], m["phylop"]["label"], m["phylop"]["population_af"]) == \
        (pkg["year"], pkg["label"], pkg["population_af"])
    assert (m["mine"]["year"], m["mine"]["label"], m["mine"]["population_af"]) == (2020, "Mine", True)
    f = pl.read_csv(tmp_path / "features.tsv", separator="\t").row(0, named=True)
    assert {"label": f["label"], "group": f["group"]} == metadata.feature_meta("rsasa")


def test_package_methods_table_lists_every_published_method():
    t = metadata.package_methods_table()
    pkg = metadata.package_methods()
    assert t["name"].to_list() == list(pkg)
    assert dict(zip(t["name"], t["year"])) == {n: m.get("year") for n, m in pkg.items()}


def test_figure_scripts_hold_no_publication_years_or_training_lists():
    """Years and allele-frequency training come from methods.tsv; a value typed in a script would go stale."""
    for r in (PKG / "figures" / "paper").rglob("*.R"):
        text = r.read_text()
        assert not re.search(r"\b(phylop|sift|polyphen|mcap)\s*=\s*(19|20)\d\d\b", text), r
        assert not re.search(r'c\("AM", "MisFit_D"', text), r
