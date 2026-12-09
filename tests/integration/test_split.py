"""Open / internal parts of the bundles: pack, open-only analyses, partial and complete merges."""

from __future__ import annotations

import json

import polars as pl
import pytest
import yaml

import geneticsgym as gg
from geneticsgym.data import download, split
from geneticsgym.data.bundle import Bundle

pytestmark = pytest.mark.slow
RESTRICTED = split.RESTRICTED_METHODS + split.RESTRICTED_FEATURES


def _cutoffs(root):
    return (pl.read_csv(root / "core" / "cutoffs.tsv", separator="\t", schema_overrides={"partner": pl.Utf8})
            .with_columns(pl.col("partner").fill_null("")).sort("score", "partner", "quantile"))


@pytest.fixture(scope="module")
def archives(bundle_root, tmp_path_factory):
    out = tmp_path_factory.mktemp("archives")
    written = download.pack(str(bundle_root), str(out))
    assert sorted(p.name for p in written) == sorted(download.archive_name(b) for b in
                                                     ("core", "full", "core-internal", "full-internal"))
    assert (out / "LICENSES.md").exists()
    return out


def test_open_part_has_no_restricted_values(archives, bundle_root, tmp_path):
    bundle_features = json.loads((bundle_root / "full" / "manifest.json").read_text())["features"]
    root = download.download("all", url=str(archives), data=str(tmp_path))
    b = Bundle(root)
    assert b.core_manifest["part"] == "open" and b.full_manifest["part"] == "open"
    assert not set(RESTRICTED) & set(b.core_manifest["methods"] + b.full_manifest["methods"])
    assert not [c for c in pl.read_parquet_schema(b.benchmarks_path) if split.is_restricted(c)]
    assert not set(RESTRICTED) & set(b.universe_columns())
    cut = _cutoffs(root)
    assert cut.filter(pl.col("score").str.split("__").list.first().is_in(RESTRICTED)
                      | pl.col("partner").is_in(RESTRICTED)).height == 0
    inner = cut.filter(pl.col("partner") == split.INNER)
    assert set(inner["score"]) == set(b.core_manifest["methods"])
    psp = {split.LABELS[f] for f in split.PSP_FEATURES if f in bundle_features}
    assert set(split.missing_labels(b)) == {"CADD", "M-CAP", "PrimateAI-3D", "FoldX ΔΔG", "expected counts"} | psp
    # the expected counts are held back, the observed counts are not
    held = b.full_manifest["restricted"]["counts"]
    assert held and all(c.endswith("_exp") for c in held) and "gnomad_exp" in held
    assert not [c for c in b.universe_columns() if split.is_expected(c)]
    assert "gnomad_obs" in b.universe_columns() and "gnomad_obs" in b.full_manifest["counts"]
    assert not set(held) & set(b.full_manifest["counts"])

    res = gg.bench("all", datasets=["dd", "gnomad"], metrics=["enrichment@0.95", "depletion@0.95"], vs="none",
                   merge="inner", figures=False, out=tmp_path / "bench", n_boot=5, data=root)
    assert set(res["results"]["method"]) == set(b.core_manifest["methods"])
    assert set(res["results"]["dataset"]) == {"dd"}
    assert any("expected counts" in n for n in res.notes)
    with pytest.raises(ValueError, match="expected counts"):
        gg.bench("all", datasets=["gnomad"], metrics=["depletion@0.95"], vs="none", merge="inner", figures=False,
                 out=tmp_path / "bench_gnomad", n_boot=5, data=root)
    pytest.importorskip("sklearn")
    with pytest.raises(ValueError, match="expected counts"):
        gg.chives_train(name="open_chives", methods="none", mode="insample", register=False, evaluate=False,
                        fit_cap=5_000, figures=False, out=tmp_path / "chives", data=root)


def test_merges_restore_the_complete_bundle(archives, bundle_root, tmp_path):
    root = download.download("all", url=str(archives), data=str(tmp_path))
    download.download("all", url=str(archives), data=str(tmp_path), internal=True, internal_url=str(archives),
                      pai3d_contacted=False)
    b = Bundle(root)
    assert b.core_manifest["part"] == "partial" and "PAI3D" not in b.core_manifest["methods"]
    assert {"cadd", "mcap", "foldx_ddg", "gnomad_exp", "train_exp"} <= set(b.universe_columns())
    assert "PAI3D" not in b.universe_columns()
    assert _cutoffs(root).filter(pl.col("partner") == split.INNER).height == 0
    assert split.missing_labels(Bundle(root)) == ["PrimateAI-3D"]

    download.download("all", url=str(archives), data=str(tmp_path), internal=True, internal_url=str(archives),
                      pai3d_contacted=True)
    b = Bundle(root)
    assert b.core_manifest["part"] == "complete" and b.full_manifest["part"] == "complete"
    assert split.missing_labels(b) == []
    for d in ("core", "full"):
        man, ref = (json.loads((r / d / "manifest.json").read_text()) for r in (root, bundle_root))
        assert man["methods"] == ref["methods"]
        assert man.get("features") == ref.get("features")
        assert man.get("counts") == ref.get("counts")
    assert pl.read_parquet(b.benchmarks_path).equals(pl.read_parquet(bundle_root / "core" / "benchmarks.parquet"))
    for p in b.universe_files:
        assert pl.read_parquet(p["path"]).equals(pl.read_parquet(bundle_root / "full" / p["file"])), p["file"]
    assert _cutoffs(root).equals(_cutoffs(bundle_root))
    for d, f, key in (("core", "methods.yaml", "methods"), ("full", "features.yaml", "features")):
        got, ref = (yaml.safe_load((r / d / f).read_text())[key] for r in (root, bundle_root))
        assert list(got) == list(ref) and got == ref
