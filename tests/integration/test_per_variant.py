"""``per_variant``: none (one count per (variant, gene) row) vs max (one per variant, max score over its genes)."""

from __future__ import annotations

import json
import shutil

import numpy as np
import polars as pl
import pytest
import yaml

import geneticsgym as gg
from geneticsgym import config
from geneticsgym.cli.main import main as cli
from geneticsgym.data.bundle import KEYS, Bundle
from geneticsgym.engine import pervariant
from geneticsgym.metrics.cutoffs import cutoffs_from_values
from geneticsgym.metrics.depletion import depletion, topq_weights

pytestmark = pytest.mark.slow
COLS = ["dataset", "method", "metric", "value", "ci_low", "ci_high", "n", "n_pos", "n_neg", "cutoff", "coverage"]


def _build(tmp_path_factory, name: str, **kw):
    from synthetic import make_sources

    from geneticsgym.data.build import build

    s = make_sources(tmp_path_factory.mktemp(f"{name}_src"), **kw)
    return build(s["scores"], tmp_path_factory.mktemp(f"{name}_data"), oe=s["oe"], features=s["features"],
                 genes=s["genes"], gnomad_v2=s["gnomad_v2"], clinvar=s["clinvar"], proteingym=s["proteingym"])


@pytest.fixture(scope="module")
def multi(tmp_path_factory):
    """400 variants on two genes, with the same labels on both rows and gene-specific scores and counts."""
    return _build(tmp_path_factory, "multi", n_shared=400, shared_labels=True)


@pytest.fixture(scope="module")
def flat(tmp_path_factory):
    """No variant on several genes."""
    return _build(tmp_path_factory, "flat", n_shared=0)


def _table(res, key="results"):
    t = res[key]
    cols = [c for c in (COLS if key == "results" else t.columns) if c in t.columns and c != "per_variant"]
    return t.select(cols).sort([c for c in cols if t.schema[c] == pl.Utf8])


def _best_rows(df: pl.DataFrame, s: str) -> pl.DataFrame:
    """Per variant, the row with the highest ``s`` (first row on ties); ``s`` null when no row is scored."""
    return (df.with_row_index("_r").sort([s, "_r"], descending=[True, False], nulls_last=True)
            .group_by(KEYS, maintain_order=True).first())


def _universe(root, cols):
    return Bundle(root).scan_universe().select(KEYS + cols).collect()


# ------------------------------------------------------------------ none is today's behaviour
def test_none_is_the_default(bundle_root, tmp_path):
    kw = dict(datasets=["dd", "clinvar_balanced", "proteingym", "gnomad"], vs="none", figures=False, n_boot=20)
    a = gg.bench(["AM", "sift"], out=tmp_path / "a", **kw)
    b = gg.bench(["AM", "sift"], out=tmp_path / "b", per_variant="none", **kw)
    assert a["results"].equals(b["results"]) and "per_variant" not in a["results"].columns
    kw = dict(datasets=["dd", "gnomad"], metrics=["enrichment@0.95", "auroc", "depletion@0.95"], figures=False)
    a = gg.compare(["AM", "sift", "popEVE"], out=tmp_path / "c", **kw)
    b = gg.compare(["AM", "sift", "popEVE"], out=tmp_path / "d", per_variant="none", **kw)
    assert a["pairs"].equals(b["pairs"]) and a["ranking"].equals(b["ranking"])
    assert not any("per_variant" in n for n in a.notes)
    with pytest.raises(ValueError, match="per_variant must be"):
        gg.bench(["AM"], datasets=["dd"], vs="none", figures=False, per_variant="mean", out=tmp_path / "e")


def test_max_equals_none_without_multi_gene_variants(flat, tmp_path):
    kw = dict(vs="none", figures=False, n_boot=20, data=flat)
    ds = ["dd", "clinvar_balanced", "proteingym", "gnomad"]
    for merge in ("outer", "inner"):
        a = gg.bench(["AM", "sift", "EVE"], datasets=ds, merge=merge, out=tmp_path / f"a{merge}", **kw)
        b = gg.bench(["AM", "sift", "EVE"], datasets=ds, merge=merge, out=tmp_path / f"b{merge}", per_variant="max",
                     **kw)
        assert _table(a).equals(_table(b)), merge
    kw.pop("vs")
    kw.update(datasets=["dd", "gnomad"], metrics=["enrichment@0.95", "auroc", "depletion@0.95"])
    a = gg.compare(["AM", "sift", "EVE"], out=tmp_path / "c", **kw)
    b = gg.compare(["AM", "sift", "EVE"], out=tmp_path / "d", per_variant="max", **kw)
    assert _table(a, "pairs").equals(_table(b, "pairs"))
    assert a["ranking"].equals(b["ranking"])


# ------------------------------------------------------------------ max on multi-gene variants
def test_max_counts_each_labelled_variant_once(multi, tmp_path):
    from geneticsgym.metrics.curves import auroc

    kw = dict(datasets=["clinvar", "proteingym"], vs="none", figures=False, data=multi,
              metrics=["auroc", "enrichment@0.95", "spearman_macro"])
    a = gg.bench(["AM"], out=tmp_path / "a", **kw)
    b = gg.bench(["AM"], out=tmp_path / "b", per_variant="max", **kw)
    bench = pl.read_parquet(multi / "core" / "benchmarks.parquet").filter(pl.col("y__clinvar").is_not_null())
    rows = bench.filter(pl.col("AM").is_not_null())
    best = _best_rows(bench, "AM").filter(pl.col("AM").is_not_null())
    n_dup = rows.height - best.height
    assert n_dup > 100

    def get(res, metric):
        return res["results"].filter((pl.col("dataset") == "clinvar") & (pl.col("metric") == metric)).row(0, named=True)

    assert get(a, "auroc")["n"] == rows.height and get(b, "auroc")["n"] == best.height
    assert get(b, "auroc")["value"] == pytest.approx(auroc(best["y__clinvar"].to_numpy(),
                                                            best["AM"].cast(pl.Float64).to_numpy())[0], rel=1e-9)
    assert get(b, "auroc")["per_variant"] == "max"
    # the cutoff is AM's top 5% over the universe variants, each on its best row
    u = _best_rows(_universe(multi, ["AM"]), "AM")["AM"].drop_nulls().to_numpy()
    cut = cutoffs_from_values(u, [0.95])[0.95]
    assert get(b, "enrichment@0.95")["cutoff"] == cut != get(a, "enrichment@0.95")["cutoff"]
    # spearman_macro on ProteinGym is over assays (variant level); on a gene-grouped benchmark it stays on rows
    pg = b["results"].filter(pl.col("dataset") == "proteingym")
    assert pg["per_variant"].to_list() == ["max"]
    assert get(b, "spearman_macro")["per_variant"] == "none"
    assert get(b, "spearman_macro")["value"] == get(a, "spearman_macro")["value"]
    assert pervariant.NOTE in b.notes and b.summary.startswith("Each variant counted once")


def test_max_inner_and_pair_cutoffs_on_collapsed_universe(multi, tmp_path):
    from geneticsgym.engine.cutoffs import CutoffResolver
    from geneticsgym.methods import registry as mreg
    from geneticsgym.methods.aligned import method_data

    u = _universe(multi, ["AM", "sift"])
    am = _best_rows(u, "AM").select(KEYS + ["AM"])
    sift = _best_rows(u, "sift").select(KEYS + ["sift"])
    both = am.join(sift, on=KEYS).filter(pl.col("AM").is_not_null() & pl.col("sift").is_not_null())
    exp_am = cutoffs_from_values(both["AM"].to_numpy(), [0.95])[0.95]
    exp_sift = cutoffs_from_values(both["sift"].to_numpy(), [0.95])[0.95]
    res = gg.bench(["AM", "sift"], datasets=["dd"], metrics=["enrichment@0.95"], merge="inner", vs="none",
                   figures=False, data=multi, per_variant="max", out=tmp_path / "a")
    cuts = dict(zip(res["results"]["method"], res["results"]["cutoff"]))
    assert cuts == {"AM": exp_am, "sift": exp_sift}
    b = Bundle(multi)
    r = CutoffResolver([method_data(m, b) for m in mreg.resolve(["AM", "sift"], b)], b, "max")
    assert r.pair("AM", "sift", 0.95) == (exp_am, exp_sift)


def test_max_without_full_bundle_uses_stored_cutoffs(multi, tmp_path, monkeypatch):
    from geneticsgym.engine import cutoffs as C

    root = tmp_path / "core_only"
    shutil.copytree(multi / "core", root / "core")
    said = []
    monkeypatch.setattr(C, "warn", lambda m, **k: said.append(m))
    res = gg.bench(["AM"], datasets=["dd"], metrics=["enrichment@0.95"], vs="none", figures=False, data=root,
                   per_variant="max", out=tmp_path / "a")
    assert res["results"]["cutoff"][0] == Bundle(root).cutoffs[("AM", "", 0.95)]
    assert any("need the full bundle" in m and "(variant, gene) rows" in m for m in said)


def test_max_depletion_uses_the_counts_of_the_max_score_row(multi, tmp_path):
    kw = dict(datasets=["gnomad"], figures=False, data=multi, metrics=["depletion@0.95", "depletion_wg@0.95"])
    a = gg.bench(["AM", "sift"], vs="none", out=tmp_path / "a", **kw)
    b = gg.bench(["AM", "sift"], vs="none", out=tmp_path / "b", per_variant="max", **kw)
    u = _universe(multi, ["AM", "sift", "gnomad_obs", "gnomad_exp"])

    def expected(best: pl.DataFrame, s: str) -> float:
        e = best["gnomad_exp"].cast(pl.Float64).fill_null(np.nan).to_numpy()
        has = np.isfinite(e) & (e > 0)
        o = np.where(has, np.nan_to_num(best["gnomad_obs"].cast(pl.Float64).fill_null(0).to_numpy()), 0)
        e = np.where(has, e, 0)
        w = topq_weights(best[s].to_numpy().astype(np.float32), 0.95)
        return depletion(w, o, e, o.sum() / e.sum())

    t = b["results"].filter(pl.col("metric") == "depletion@0.95")
    for m in ("AM", "sift"):
        best = _best_rows(u, m).filter(pl.col(m).is_not_null())
        row = t.filter(pl.col("method") == m).row(0, named=True)
        assert row["n"] == best.height and row["per_variant"] == "max"
        assert row["value"] == pytest.approx(expected(best, m), rel=1e-9)
        assert row["coverage"] == pytest.approx(best.height / u.select(KEYS).n_unique())
    wg = lambda r: r["results"].filter(pl.col("metric") == "depletion_wg@0.95").select("method", "value", "n")  # noqa: E731
    assert wg(a).equals(wg(b))
    # head-to-head: each method on its own best rows of the variants both score
    c = gg.compare(["AM", "sift"], datasets=["gnomad"], metrics=["depletion@0.95"], figures=False, data=multi,
                   per_variant="max", out=tmp_path / "c")
    best_am, best_sift = _best_rows(u, "AM"), _best_rows(u, "sift")
    shared = best_am.select(*KEYS, pl.col("AM").is_not_null().alias("a")).join(
        best_sift.select(*KEYS, pl.col("sift").is_not_null().alias("b")), on=KEYS).filter("a", "b").select(KEYS)
    p = c["pairs"].row(0, named=True)
    assert p["value_a"] == pytest.approx(expected(best_am.join(shared, on=KEYS), "AM"), rel=1e-9)
    assert p["value_b"] == pytest.approx(expected(best_sift.join(shared, on=KEYS), "sift"), rel=1e-9)


def test_user_counts_benchmark_uses_max_row_counts(multi, tmp_path):
    b = Bundle(multi)
    u = (b.scan_universe().select(KEYS + ["gene", "AM"]).collect()
         .join(b.genes.select("gene", "ensg"), on="gene", how="left", maintain_order="left")
         .with_columns(pl.col("chrom").str.strip_prefix("chr")))
    rng = np.random.default_rng(3)
    u = u.with_columns(pl.Series("expected", rng.uniform(0.1, 1, u.height)),
                       pl.Series("observed", rng.poisson(0.5, u.height).astype(float)))
    path = tmp_path / "counts.tsv"
    u.select(KEYS + ["ensg", "observed", "expected"]).write_csv(path, separator="\t")
    res = gg.bench(["AM"], datasets=[str(path)], metrics=["depletion@0.95"], vs="none", figures=False, data=multi,
                   per_variant="max", out=tmp_path / "a")
    best = _best_rows(u, "AM").filter(pl.col("AM").is_not_null())
    o, e = best["observed"].to_numpy(), best["expected"].to_numpy()
    w = topq_weights(best["AM"].cast(pl.Float64).to_numpy(), 0.95)
    row = res["results"].row(0, named=True)
    assert row["n"] == best.height
    assert row["value"] == pytest.approx(depletion(w, o, e, o.sum() / e.sum()), rel=1e-9)


def test_user_benchmark_label_conflicts_warn(multi, tmp_path, monkeypatch):
    bench = (pl.read_parquet(multi / "core" / "benchmarks.parquet").filter(pl.col("y__dd").is_not_null())
             .with_columns(pl.col("chrom").str.strip_prefix("chr")))
    multi_gene = bench.filter(pl.len().over(KEYS) > 1)
    # first gene row positive, second negative
    flipped = multi_gene.with_columns((pl.int_range(pl.len()).over(KEYS) == 0).alias("y__dd"))
    labels = pl.concat([bench.filter(pl.len().over(KEYS) == 1), flipped]).select(
        KEYS + ["ensg", "AM", pl.col("y__dd").alias("is_pos")])
    path = tmp_path / "labels.tsv"
    labels.drop("AM").write_csv(path, separator="\t")
    said = []
    monkeypatch.setattr(pervariant, "warn", lambda m, **k: said.append(m))
    res = gg.bench(["AM"], datasets=[str(path)], metrics=["auroc"], vs="none", figures=False, data=multi,
                   per_variant="max", out=tmp_path / "a")
    n_conflict = multi_gene.select(KEYS).n_unique()
    assert n_conflict > 20
    assert any(f"{n_conflict:,} variants have different labels" in m for m in said), said
    per_var = labels.group_by(KEYS).agg(pl.col("is_pos").any(), pl.col("AM").is_not_null().any()).filter("AM")
    r = res["results"].row(0, named=True)
    assert r["n"] == per_var.height and r["n_pos"] == per_var["is_pos"].sum()


# ------------------------------------------------------------------ exposure
def test_rerun_and_cli_keep_per_variant(multi, tmp_path, monkeypatch):
    kw = dict(datasets=["clinvar"], metrics=["auroc"], vs="none", figures=False, data=str(multi))
    a = gg.bench(["AM", "sift"], per_variant="max", out=tmp_path / "a", **kw)
    assert yaml.safe_load((tmp_path / "a" / "spec.yaml").read_text())["args"]["per_variant"] == "max"
    b = gg.rerun(tmp_path / "a", out=tmp_path / "b")
    assert b.params["per_variant"] == "max" and _table(a).equals(_table(b))
    args = ["bench", "AM", "sift", "-d", "clinvar", "-m", "auroc", "--vs", "none", "--no-figures", "--data", str(multi)]
    assert cli(args + ["--per-variant", "max", "-o", str(tmp_path / "c")]) == 0
    assert json.loads((tmp_path / "c" / "run.json").read_text())["params"]["per_variant"] == "max"
    monkeypatch.setenv("GGYM_CONFIG_DIR", str(tmp_path / "cfg"))
    config.user_config.cache_clear()
    try:
        assert cli(["config", "set", "per_variant", "max"]) == 0
        assert cli(args + ["-o", str(tmp_path / "d")]) == 0
        assert cli(args + ["--per-variant", "none", "-o", str(tmp_path / "e")]) == 0
    finally:
        config.user_config.cache_clear()
    t = {k: pl.read_csv(tmp_path / k / "results.tsv", separator="\t") for k in "cde"}
    assert t["d"].equals(t["c"]) and t["e"]["n"].to_list() != t["c"]["n"].to_list()


def test_gene_level_analyses_refuse_max(bundle_root):
    for f in (gg.decompose, gg.explain):
        with pytest.raises(ValueError, match="does not apply"):
            f(["AM"], per_variant="max", figures=False)
    with pytest.raises(ValueError, match="does not apply"):
        gg.chives_train(name="x", per_variant="max")


def test_paper_passes_per_variant_to_the_steps_that_take_it(bundle_root, tmp_path, monkeypatch):
    from geneticsgym import paper

    calls = []

    def step(name):
        def run(out, per_variant="none", **kw):
            calls.append((name, per_variant))
            out.mkdir(parents=True, exist_ok=True)
            (out / "run.json").write_text("{}")
        return run

    panel = paper.Panel("figx", "test", False, lambda v: {s: step(s) for s in ("bench", "gene", "combine")},
                        after={"combine": ("bench",)}, per_variant=("bench",))
    monkeypatch.setattr(paper, "PANELS", [panel])
    paper.run(tmp_path, panels=["figx"], data=None)
    assert sorted(calls) == [("bench", "none"), ("combine", "none"), ("gene", "none")]
    calls.clear()
    idx = paper.run(tmp_path, panels=["figx"], per_variant="max")
    # gene-level steps are reused from the none run; steps reading a per-variant step run again
    assert sorted(calls) == [("bench", "max"), ("combine", "none")]
    root = paper.root_dir(tmp_path, "current", per_variant="max")
    assert root.name == "current-per-variant-max" and (root / "figx" / "gene").is_symlink()
    assert idx.filter(pl.col("step") == "gene")["status"][0].startswith("done")


def test_paper_q_reuses_the_steps_it_does_not_change(tmp_path, monkeypatch):
    from geneticsgym import paper

    calls = []

    def step(name):
        def run(out, **kw):
            calls.append(name)
            out.mkdir(parents=True, exist_ok=True)
            (out / "run.json").write_text("{}")
        return run

    panel = paper.Panel("figx", "test", False, lambda v: {s: step(f"{s}@{v['q']:g}") for s in ("fit", "eval")},
                        after={"eval": ("fit",)}, q_free=("fit",))
    monkeypatch.setattr(paper, "PANELS", [panel])
    paper.run(tmp_path, panels=["figx"], data=None)
    assert sorted(calls) == ["eval@0.95", "fit@0.95"]
    calls.clear()
    paper.run(tmp_path, panels=["figx"], q=0.9)
    assert calls == ["eval@0.9"]
    root = paper.root_dir(tmp_path, "current", q=0.9)
    assert root.name == "current-top10" and (root / "figx" / "fit").is_symlink()
    assert json.loads((root / "paper.json").read_text())["q"] == 0.9
