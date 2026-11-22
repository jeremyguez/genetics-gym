"""End-to-end runs of every command on the synthetic bundle."""

from __future__ import annotations

import json
import math

import numpy as np
import polars as pl
import pytest

import geneticsgym as gg
from geneticsgym.cli.main import main as cli

pytestmark = pytest.mark.slow


def _value(res, dataset, method, metric):
    t = res["results"].filter((pl.col("dataset") == dataset) & (pl.col("method") == method)
                              & (pl.col("metric") == metric))
    assert t.height == 1, t
    return t["value"][0]


# ------------------------------------------------------------------ data
def test_bundle_layout(bundle_root):
    core = json.loads((bundle_root / "core" / "manifest.json").read_text())
    full = json.loads((bundle_root / "full" / "manifest.json").read_text())
    assert core["datasets"]["dd"]["n_pos"] > 0
    assert "clinvar_balanced" in core["datasets"]
    assert full["n_rows"] > 10_000
    assert [p["chrom"] for p in full["partitions"]] == ["chr1", "chr2", "chrX"]
    assert "rsasa" in full["features"]
    cut = pl.read_csv(bundle_root / "core" / "cutoffs.tsv", separator="\t")
    assert cut.filter(pl.col("partner") == "__inner__").height > 0


def test_bundle_keeps_both_data_versions(bundle_root, sources):
    full = json.loads((bundle_root / "full" / "manifest.json").read_text())
    assert {"gnomad_obs", "train_obs", "gnomad_v1_obs", "train_v1_obs"} <= set(full["counts"])
    assert full["legacy_scores"] == ["mpc_v4"]
    src = pl.read_parquet(sources["scores"])
    v2 = pl.read_parquet(sources["gnomad_v2"])
    clin = pl.read_parquet(sources["clinvar"])
    b = gg.data.bundle.Bundle(bundle_root)
    uni = b.scan_universe().select("chrom", "pos", "ref", "alt", "gene", "mpc", "mpc_v4", "gnomad_exp",
                                   "gnomad_v1_exp").collect().join(b.genes.select("gene", "ensg"), on="gene")
    uni = uni.with_columns(pl.col("chrom").str.strip_prefix("chr"), pl.col("pos").cast(pl.Int64))
    key = ["chrom", "pos", "ref", "alt", "ensg"]
    j = uni.join(src.select(*key, pl.col("mpc_liftover").alias("_v2"), pl.col("mpc").alias("_v4")), on=key)
    assert j.height == src.height
    assert j.filter(pl.col("mpc").ne_missing(pl.col("_v2"))).height == 0
    assert j.filter(pl.col("mpc_v4").ne_missing(pl.col("_v4"))).height == 0
    v2g = v2.filter(pl.col("ensg").is_not_null()).with_columns(pl.col("chrom").str.strip_prefix("chr"))
    j2 = uni.join(v2g.select(*key, "expected_gnomad_new_v2"), on=key)
    assert np.allclose(j2["gnomad_exp"], j2["expected_gnomad_new_v2"], rtol=1e-6)

    bench = pl.read_parquet(bundle_root / "core" / "benchmarks.parquet")
    assert bench["y__clinvar"].drop_nulls().len() == clin.height
    assert bench["y__clinvar_2024"].drop_nulls().len() == src["is_pos_clinvar"].drop_nulls().len()
    for name in ("clinvar", "clinvar_2024"):
        bal = bench.filter(pl.col(f"y__{name}_balanced").is_not_null())
        per_gene = bal.group_by("ensg").agg(pl.col(f"y__{name}_balanced").mean())
        assert per_gene[f"y__{name}_balanced"].to_list() == [0.5] * per_gene.height
    assert bench.filter(pl.col("chrom") != "chr20")["y__gnomad_chr20"].drop_nulls().len() == 0
    ds = {d.name for d in gg.datasets.registry.builtin_datasets(b).values()}
    assert {"clinvar", "clinvar_2024", "clinvar_2024_balanced", "gnomad", "gnomad_v1", "gnomad_chr20"} <= ds
    assert {"dd_oe", "asd_oe", "chd_oe"} <= ds
    assert {"dd_oe_obs", "dd_oe_exp", "chd_oe_exp"} <= set(full["counts"])


def test_unseen_datasets(bundle_root):
    """``{name}_unseen`` keeps the labelled rows not observed in the old cohort, from the bundle column or derived
    from the full bundle when the column is missing."""
    from geneticsgym.engine.frame import build_frame

    b = gg.data.bundle.Bundle(bundle_root)
    reg = gg.datasets.registry.builtin_datasets(b)
    bench = pl.read_parquet(b.benchmarks_path)
    for name in ("schema", "epi25"):
        unseen = bench.filter(pl.col(f"y__{name}_unseen").is_not_null())
        expected = bench.filter(pl.col(f"y__{name}").is_not_null()
                                & pl.Series(b.unseen_old[bench["uid"].to_numpy()]))
        assert 0 < unseen.height < bench[f"y__{name}"].drop_nulls().len()
        assert unseen["uid"].to_list() == expected["uid"].to_list()
        assert unseen[f"y__{name}_unseen"].to_list() == expected[f"y__{name}"].to_list()

        ds = reg[f"{name}_unseen"]
        assert ds.meta["unseen_of"] == name
        stored = build_frame(ds, [], b)
        legacy = gg.datasets.registry.Dataset(name=f"{name}_unseen_legacy", label="", kind="binary", meta=ds.meta)
        derived = build_frame(legacy, [], b)
        assert stored.equals(derived)


def test_build_with_an_extra_score(sources, tmp_path):
    """A built-in method absent from the score table (REVEL) comes from its own per-variant file."""
    from geneticsgym.data.build import BUILTIN, KEYS, _norm_chrom, build
    from geneticsgym.data.split import split
    from geneticsgym.metrics.depletion import gene_mean

    rev = (pl.read_parquet(sources["scores"], columns=[*KEYS, "AM"]).drop_nulls("AM").unique(KEYS, keep="first")
           .head(5_000).rename({"AM": "score"}))
    rev.write_parquet(tmp_path / "revel.parquet")
    out = build(sources["scores"], tmp_path / "data", oe=sources["oe"], extra={"REVEL": tmp_path / "revel.parquet"})
    b = gg.data.bundle.Bundle(out)
    assert b.core_manifest["methods"] == [*BUILTIN, "REVEL"] and "REVEL" in b.builtin_methods
    uni = b.scan_universe().select(*KEYS, "gene", "REVEL").collect()
    want = uni.select(KEYS).with_columns(pl.col("chrom").cast(pl.Utf8)).join(
        rev.with_columns(_norm_chrom(pl.col("chrom")).alias("chrom"), pl.col("pos").cast(pl.Int32)),
        on=KEYS, how="left", maintain_order="left")["score"]
    assert np.allclose(uni["REVEL"].to_numpy(), want.to_numpy(), equal_nan=True)
    assert uni["REVEL"].is_not_null().sum() >= rev.height
    g = gene_mean(uni["REVEL"].to_numpy(), uni["gene"].fill_null(-1).to_numpy())
    bench = pl.read_parquet(out / "core" / "benchmarks.parquet", columns=["uid", "REVEL__gmean"])
    assert np.allclose(bench["REVEL__gmean"].to_numpy(), g[bench["uid"].to_numpy()], equal_nan=True)
    cut = pl.read_csv(out / "core" / "cutoffs.tsv", separator="\t", schema_overrides={"partner": pl.Utf8})
    for score, partner in (("REVEL", ""), ("REVEL__gmean", ""), ("REVEL", "__inner__"), ("REVEL", "AM")):
        assert cut.filter((pl.col("score") == score) & (pl.col("partner").fill_null("") == partner)).height, score
    assert "REVEL" in {m.name for m in gg.methods.registry.resolve("all", b)}
    parts = split(out, tmp_path / "parts")
    open_core = json.loads((parts["open"] / "core" / "manifest.json").read_text())
    assert "REVEL" not in open_core["methods"] and "REVEL" in open_core["restricted"]["methods"]
    assert "REVEL" in pl.read_parquet_schema(parts["internal"] / "core" / "benchmarks.parquet")


def test_build_with_gnomad_af(sources, tmp_path):
    """gnomAD v2 AC / AN / AF are kept per variant; M-CAP's missing scores become 0 above 1% only."""
    from geneticsgym.data.build import KEYS, build
    from geneticsgym.metrics.depletion import gene_mean

    src = pl.read_parquet(sources["scores"], columns=KEYS).unique(KEYS, keep="first")
    rng = np.random.default_rng(0)
    af = src.select(KEYS).with_columns(pl.lit(100_000).alias("AN"),
                                       pl.Series("AC", rng.integers(0, 5_000, src.height)))
    af = af.with_columns((pl.col("AC") / pl.col("AN")).alias("AF")).head(src.height * 2 // 3)
    af.write_parquet(tmp_path / "af.parquet")
    kw = dict(oe=sources["oe"], features=sources["features"])
    base = gg.data.bundle.Bundle(build(sources["scores"], tmp_path / "base", **kw))
    out = build(sources["scores"], tmp_path / "data", gnomad_af=tmp_path / "af.parquet", **kw)
    b = gg.data.bundle.Bundle(out)
    assert not {"gnomad_v2_ac", "gnomad_v2_an", "gnomad_v2_af"} & set(b.full_manifest["features"])
    uni = b.scan_universe().select(*KEYS, "gene", "mcap", "gnomad_v2_ac", "gnomad_v2_an", "gnomad_v2_af").collect()
    before = base.scan_universe().select("mcap").collect()["mcap"]
    common = before.is_null() & (uni["gnomad_v2_af"] > 0.01).fill_null(False)
    assert common.sum() > 0 and (uni.filter(common)["mcap"] == 0).all()
    rest = uni["mcap"].filter(~common)
    assert rest.equals(before.filter(~common))
    assert b.full_manifest["common_filled"]["mcap"]["n"] == common.sum()
    assert uni["gnomad_v2_af"].is_not_null().sum() > 0 and uni["gnomad_v2_ac"].dtype == pl.Int32
    g = gene_mean(uni["mcap"].to_numpy(), uni["gene"].fill_null(-1).to_numpy())
    bench = pl.read_parquet(out / "core" / "benchmarks.parquet", columns=["uid", "mcap__gmean"])
    assert np.allclose(bench["mcap__gmean"].to_numpy(), g[bench["uid"].to_numpy()], equal_nan=True)


def test_add_counts_matches_a_full_build(bundle_root, sources, tmp_path):
    import shutil

    import yaml

    from geneticsgym.data.build import DENOVO_OE, add_counts

    other = tmp_path / bundle_root.name
    shutil.copytree(bundle_root, other)
    for f in sorted((other / "full" / "universe").glob("*.parquet")):
        pl.read_parquet(f).drop(list(DENOVO_OE)).write_parquet(f)
    man_path = other / "full" / "manifest.json"
    man = json.loads(man_path.read_text())
    man["counts"] = [c for c in man["counts"] if c not in DENOVO_OE]
    man_path.write_text(json.dumps(man))
    ds_path = other / "core" / "datasets.yaml"
    ds = yaml.safe_load(ds_path.read_text())["datasets"]
    ds_path.write_text(yaml.safe_dump({"datasets": {k: v for k, v in ds.items() if not k.endswith("_oe")}}))

    add_counts(other, sources["scores"])
    cols = ["chrom", "pos", "ref", "alt", "gene", *DENOVO_OE]
    a = gg.data.bundle.Bundle(bundle_root).scan_universe().select(cols).collect()
    b = gg.data.bundle.Bundle(other).scan_universe().select(cols).collect()
    assert a.equals(b)
    assert set(DENOVO_OE) <= set(json.loads(man_path.read_text())["counts"])
    assert {"dd_oe", "asd_oe", "chd_oe"} <= set(yaml.safe_load(ds_path.read_text())["datasets"])


def test_balanced_clinvar_ignores_pos_dtype(sources, tmp_path):
    from geneticsgym.data.build import downsampled_clinvar_keys

    narrow = tmp_path / "scores_int32.parquet"
    pl.read_parquet(sources["scores"]).with_columns(pl.col("pos").cast(pl.Int32)).write_parquet(narrow)
    wide = downsampled_clinvar_keys(sources["scores"]).sort("chrom", "pos", "ref", "alt", "ensg")
    assert wide.height > 0
    assert downsampled_clinvar_keys(narrow).sort("chrom", "pos", "ref", "alt", "ensg").equals(wide)


def test_proteingym_mean_spearman_per_assay(bundle_root, sources, outdir):
    from scipy.stats import spearmanr

    res = gg.bench("AM,popEVE", datasets="proteingym", vs="none", out=outdir, figures=False, data=bundle_root.parent)
    t = res["results"]
    assert set(t["metric"]) == {"spearman_macro"}
    b = gg.data.bundle.Bundle(bundle_root)
    pg = pl.read_parquet(bundle_root / "core" / "proteingym.parquet")
    src = pl.read_parquet(sources["proteingym"]).filter(pl.col("chrom").is_not_null())
    assert pg.height == src.height and pg["group"].n_unique() == src["assay_id"].n_unique()
    am = b.scan_benchmarks().select("uid", "AM").collect()
    j = pg.join(am, on="uid").filter(pl.col("AM").is_not_null())
    rhos = [abs(spearmanr(x["value"], x["AM"]).statistic) for x in j.partition_by("group") if x.height >= 3]
    row = t.filter(pl.col("method") == "AM")
    assert abs(row["value"][0] - float(np.mean(rhos))) < 1e-9
    assert row["n_groups"][0] == len(rhos)
    assert 0 <= row["ci_low"][0] < row["value"][0] < row["ci_high"][0] <= 1


def test_paper_runs_and_resumes(bundle_root, tmp_path):
    from geneticsgym import paper

    for version in ("current", "v2.2"):
        idx = paper.run(tmp_path, version=version, panels=["fig3", "ed6", "ed7"], figures=False,
                        data=bundle_root.parent)
        assert idx["status"].to_list() == ["done"] * idx.height, idx
        assert (tmp_path / version / "ed7" / "proteingym" / "results.tsv").exists()
    ed6 = pl.read_csv(tmp_path / "v2.2" / "ed6" / "clinvar" / "partition.tsv", separator="\t")
    assert set(ed6["dataset"]) == {"clinvar_2024", "clinvar_2024_balanced"}
    t0 = (tmp_path / "current" / "fig3" / "ddd" / "run.json").stat().st_mtime
    paper.run(tmp_path, version="current", panels=["fig3"], figures=False, data=bundle_root.parent)
    assert (tmp_path / "current" / "fig3" / "ddd" / "run.json").stat().st_mtime == t0


def test_paper_parallel_steps_match_sequential(bundle_root, tmp_path):
    from geneticsgym import paper

    kw = dict(version="current", panels=["fig3", "ed6", "ed7"], figures=False, data=bundle_root.parent)
    paper.run(tmp_path / "seq", jobs=1, **kw)
    idx = paper.run(tmp_path / "par", jobs=2, **kw)
    assert idx["status"].to_list() == ["done"] * idx.height, idx
    assert (tmp_path / "par" / "current" / "logs" / "ed7_proteingym.log").exists()
    for t in ("fig3/ddd/partition.tsv", "ed6/clinvar/partition.tsv", "ed7/proteingym/results.tsv"):
        a = pl.read_csv(tmp_path / "seq" / "current" / t, separator="\t")
        b = pl.read_csv(tmp_path / "par" / "current" / t, separator="\t")
        assert a.equals(b), t


def test_paper_quick_fig5_evaluates_models_once(bundle_root, tmp_path):
    pytest.importorskip("sklearn")
    from geneticsgym import paper

    idx = paper.run(tmp_path, version="current", panels=["fig5"], figures=False, data=bundle_root.parent,
                    quick=True, jobs=2)
    assert idx["status"].to_list() == ["done"] * idx.height, idx
    ev = pl.read_csv(tmp_path / "current-quick" / "fig5" / "evaluation" / "results.tsv", separator="\t")
    assert set(paper.CHIVES_MODELS) <= set(ev["method"])
    assert ev["merge"].unique().to_list() == ["inner"]
    un = pl.read_csv(tmp_path / "current-quick" / "fig5" / "unseen" / "results.tsv", separator="\t")
    assert set(un["dataset"]) == {"schema", "schema_unseen", "epi25", "epi25_unseen"}
    assert set(paper.CHIVES_MODELS) <= set(un["method"])


def test_cli_info_commands(bundle_root, capsys):
    assert cli(["data", "info"]) == 0
    assert cli(["methods", "list"]) == 0
    assert cli(["datasets"]) == 0
    out = capsys.readouterr().out
    assert "AM" in out and "dd" in out


# ------------------------------------------------------------------ bench
def test_bench_builtin_all_kinds(bundle_root, outdir):
    res = gg.bench(["AM", "sift"], datasets=["dd", "clinvar_balanced", "gnomad"], vs="none", out=outdir,
                   figures=True, n_boot=20, formats=["png"])
    # the synthetic signal is real: enrichment > 1, AUROC > 0.5, depletion > 0
    assert _value(res, "dd", "AM", "enrichment@0.95") > 1.5
    assert _value(res, "clinvar_balanced", "AM", "auroc") > 0.6
    assert _value(res, "gnomad", "AM", "depletion@0.95") > 0.1
    assert _value(res, "gnomad", "AM", "depletion_wg@0.95") > 0
    # less noisy method beats a noisier one on the depletion benchmark
    assert _value(res, "gnomad", "AM", "depletion@0.95") > _value(res, "gnomad", "sift", "depletion@0.95")
    assert (outdir / "results.tsv").exists() and (outdir / "run.json").exists()
    assert list((outdir / "figures").glob("*.png"))


@pytest.mark.parametrize("merge", ["outer", "inner"])
def test_bench_de_novo_oe_is_one_minus_depletion(bundle_root, merge, tmp_path):
    res = gg.bench(["AM", "sift"], datasets=["dd_oe"], vs="none", merge=merge, out=tmp_path / "default",
                   figures=False)
    assert set(res["results"]["metric"]) == {"oe@0.95", "oe_wg@0.95"}
    res = gg.bench(["AM", "sift"], datasets=["dd_oe"], metrics=["oe@0.95", "depletion@0.95"], vs="none",
                   merge=merge, out=tmp_path / "both", figures=False)
    t = res["results"]
    for m in ("AM", "sift"):
        oe = t.filter((pl.col("method") == m) & (pl.col("metric") == "oe@0.95")).row(0, named=True)
        dep = t.filter((pl.col("method") == m) & (pl.col("metric") == "depletion@0.95")).row(0, named=True)
        assert oe["value"] == pytest.approx(1 - dep["value"])
        assert (oe["ci_low"], oe["ci_high"]) == pytest.approx((1 - dep["ci_high"], 1 - dep["ci_low"]))
    # the synthetic cases are in excess where the latent effect is high, and the less noisy method finds more
    assert _value(res, "dd_oe", "AM", "oe@0.95") > 1.2
    assert _value(res, "dd_oe", "AM", "oe@0.95") > _value(res, "dd_oe", "sift", "oe@0.95")


def test_compare_de_novo_oe_winner_has_the_higher_oe(bundle_root, tmp_path):
    res = gg.compare(["AM", "popEVE", "sift"], datasets=["dd_oe"], metrics=["oe@0.95"], out=tmp_path,
                     figures=False)
    pairs = res["pairs"]
    assert pairs.height == 3
    for r in pairs.iter_rows(named=True):
        if r["winner"] in ("a", "b"):
            assert (r["value_a"] > r["value_b"]) == (r["winner"] == "a")
    am_sift = pairs.filter(pl.col("method_a").is_in(["AM", "sift"]) & pl.col("method_b").is_in(["AM", "sift"]))
    assert am_sift.row(0, named=True)["significant"]


@pytest.mark.parametrize("merge", ["outer", "inner"])
def test_bench_cutoff_scope_dataset_selects_the_top_of_the_benchmark(bundle_root, merge, tmp_path):
    kw = dict(datasets=["genebass", "dd"], metrics=["enrichment@0.95"], vs="none", merge=merge, figures=False)
    res = gg.bench(["AM", "sift"], out=tmp_path / "default", **kw)
    t = res["results"]
    assert dict(zip(t["dataset"], t["cutoff_scope"])) == {"genebass": "dataset", "dd": "genome"}
    for r in t.filter(pl.col("dataset") == "genebass").iter_rows(named=True):
        n = r["n_pos"] + r["n_neg"]
        assert np.ceil(0.05 * n) <= r["tp"] + r["fp"] <= np.ceil(0.05 * n) + 5  # ties at the cutoff
    genome = gg.bench(["AM", "sift"], out=tmp_path / "genome", cutoff_scope="genome", **kw)["results"]
    assert set(genome["cutoff_scope"]) == {"genome"}
    assert genome.filter(pl.col("dataset") == "dd")["cutoff"].to_list() == \
        t.filter(pl.col("dataset") == "dd")["cutoff"].to_list()
    assert genome.filter(pl.col("dataset") == "genebass")["cutoff"].to_list() != \
        t.filter(pl.col("dataset") == "genebass")["cutoff"].to_list()
    within = gg.bench(["AM", "sift"], out=tmp_path / "dataset", cutoff_scope="dataset", **kw)["results"]
    assert set(within["cutoff_scope"]) == {"dataset"}


def test_compare_h2h_cutoff_scope_dataset_on_the_pair_intersection(bundle_root, tmp_path):
    kw = dict(datasets=["genebass"], metrics=["enrichment@0.95"], figures=False)
    within = gg.compare(["AM", "popEVE", "sift"], out=tmp_path / "default", **kw)
    genome = gg.compare(["AM", "popEVE", "sift"], out=tmp_path / "genome", cutoff_scope="genome", **kw)
    assert within["pairs"].height == genome["pairs"].height == 3
    assert within["pairs"]["value_a"].to_list() != genome["pairs"]["value_a"].to_list()
    assert within.params["cutoff_scope"] == {"genebass": "dataset"}
    assert genome.params["cutoff_scope"] == {"genebass": "genome"}


def test_compare_h2h_within_gene_enrichment_matches_the_pair_inner_merge(bundle_root, tmp_path):
    kw = dict(datasets=["clinvar"], metrics=["enrichment_wg@0.95"], figures=False)
    pairs = gg.compare(["AM", "popEVE", "sift"], out=tmp_path / "h2h", **kw)["pairs"]
    assert pairs.height == 3
    assert all(math.isfinite(v) for v in pairs["value_a"].to_list() + pairs["value_b"].to_list())
    r = pairs.filter((pl.col("method_a") == "AM") & (pl.col("method_b") == "popEVE")).row(0, named=True)
    inner = gg.bench(["AM", "popEVE"], merge="inner", vs="none", out=tmp_path / "inner", **kw)["results"]
    value = dict(zip(inner["method"], inner["value"]))
    assert r["value_a"] == pytest.approx(value["AM"]) and r["value_b"] == pytest.approx(value["popEVE"])


@pytest.mark.parametrize("scope", ["dataset", "genome"])
def test_rank_bootstrap_ranks_by_the_cutoffs_of_the_scope(bundle_root, scope, tmp_path):
    res = gg.bench(["AM", "popEVE", "sift", "cadd"], datasets=["genebass"], metrics=["enrichment@0.95"],
                   vs="none", rank_boot=20, cutoff_scope=scope, out=tmp_path, figures=False)
    value = dict(zip(res["results"]["method"], res["results"]["value"]))
    rb = res["rank_bootstrap"].filter(pl.col("dataset") == "median")
    rank = dict(zip(rb["method"], rb["rank"]))
    for a in value:
        for b in value:
            if value[a] > value[b]:
                assert rank[a] < rank[b]


def test_rank_bootstrap_within_gene_ranks_by_the_within_gene_enrichment(bundle_root, tmp_path):
    res = gg.bench(["AM", "popEVE", "sift", "cadd"], datasets=["dd"], metrics=["enrichment@0.95", "enrichment_wg@0.95"],
                   vs="none", rank_boot=20, rank_boot_within=["dd"], out=tmp_path, figures=False)
    wg = res["results"].filter(pl.col("metric") == "enrichment_wg@0.95")
    value = dict(zip(wg["method"], wg["value"]))
    rb = res["rank_bootstrap"].filter(pl.col("dataset") == "median")
    assert rb["within_gene"].to_list() == ["dd"] * rb.height
    rank = dict(zip(rb["method"], rb["rank"]))
    for a in value:
        for b in value:
            if value[a] > value[b]:
                assert rank[a] < rank[b]
    with pytest.raises(ValueError):
        gg.bench(["AM", "popEVE"], datasets=["dd"], metrics=["enrichment@0.95"], vs="none", rank_boot=5,
                 rank_boot_within=["schema"], out=tmp_path / "bad", figures=False)


def test_year_adjusted_effect_matches_ols_and_detects_a_group_advantage():
    from scipy.stats import rankdata

    from geneticsgym.figures.paper_inputs import year_adjusted_effect

    rng = np.random.default_rng(1)
    group = np.r_[np.ones(8), np.zeros(10)].astype(bool)
    year = rng.integers(2010, 2024, group.size)
    value = 3.0 * group + 0.1 * rng.normal(size=group.size)
    e = year_adjusted_effect(value, group, year, n_perm=2000)
    X = np.column_stack([np.ones(group.size), group, rankdata(year)])
    beta = np.linalg.lstsq(X, rankdata(value), rcond=None)[0]
    assert e["effect"] == pytest.approx(beta[1]) and e["ci_low"] < e["effect"] < e["ci_high"]
    assert e["effect"] > 0 and e["p_value"] < 0.01 and e["n_methods"] == group.size
    null = year_adjusted_effect(rng.normal(size=group.size), group, year, n_perm=2000)
    assert null["p_value"] > e["p_value"]


def test_multiverse_default_metrics_follow_the_dataset_kind(bundle_root, tmp_path):
    res = gg.multiverse("all", datasets=["dd", "gnomad", "dd_oe"], merges=["outer"], out=tmp_path,
                        figures=False, require_sig=False)
    combos = res["combos"]
    by_ds = {d: set(combos.filter(pl.col("dataset") == d)["metric"]) for d in ("dd", "gnomad", "dd_oe")}
    assert by_ds["dd_oe"] == {"oe@0.9", "oe@0.95", "oe@0.99"}
    assert by_ds["gnomad"] == {"depletion@0.9", "depletion@0.95", "depletion@0.99"}
    assert "enrichment@0.95" in by_ds["dd"] and "auroc" in by_ds["dd"]


def test_bench_user_file_matches_itself_across_formats(bundle_root, user_file, tmp_path):
    # same scores as gzipped TSV with a `variant` column and as parquet with 4 key columns
    df = pl.read_csv(user_file, separator="\t")
    parts = df["variant"].str.split(":")
    pq = tmp_path / "same.parquet"
    df.with_columns(chrom=parts.list.get(0), pos=parts.list.get(1).cast(pl.Int64), ref=parts.list.get(2),
                    alt=parts.list.get(3)).drop("variant").write_parquet(pq)
    kw = dict(datasets=["dd", "gnomad"], vs="none", figures=False, n_boot=10)
    a = gg.bench([str(user_file)], out=tmp_path / "a", **kw)
    b = gg.bench([f"{pq}:avg_am_popeve"], out=tmp_path / "b", **kw)
    ta = a["results"].select("dataset", "metric", "value").sort("dataset", "metric")
    tb = b["results"].select("dataset", "metric", "value").sort("dataset", "metric")
    np.testing.assert_allclose(ta["value"].to_numpy(), tb["value"].to_numpy(), rtol=1e-9)


def test_user_cache_is_per_bundle(bundle_root, user_file, tmp_path):
    import shutil

    from geneticsgym.data.bundle import Bundle
    from geneticsgym.methods.aligned import UserData
    from geneticsgym.methods.registry import method_from_file

    other = tmp_path / "copy" / bundle_root.name
    shutil.copytree(bundle_root, other)
    m = method_from_file(str(user_file))
    a, b = UserData(m, Bundle(bundle_root)), UserData(m, Bundle(other))
    assert a.dir != b.dir
    np.testing.assert_array_equal(a.universe(), b.universe())


def test_lower_is_better_direction(bundle_root, user_file, tmp_path):
    df = pl.read_csv(user_file, separator="\t").with_columns(neg=-pl.col("avg_am_popeve"))
    neg = tmp_path / "neg.tsv"
    df.select("variant", "ensg", "neg").write_csv(neg, separator="\t")
    kw = dict(datasets=["dd"], metrics=["enrichment@0.9", "auroc"], vs="none", figures=False, n_boot=10)
    up = gg.bench([str(user_file)], out=tmp_path / "up", **kw)
    down = gg.bench([str(neg)], direction="lower", out=tmp_path / "down", **kw)
    for m in ("enrichment@0.9", "auroc"):
        assert _value(down, "dd", "neg", m) == pytest.approx(_value(up, "dd", "avg_am_popeve", m))


def test_custom_dataset_and_custom_stat(bundle_root, tmp_path):
    from geneticsgym.data.bundle import Bundle

    b = Bundle(bundle_root)
    lab = (b.scan_benchmarks().filter(pl.col("y__clinvar").is_not_null())
           .select("chrom", "pos", "ref", "alt", pl.col("y__clinvar").cast(pl.Int8).alias("is_pos")).collect()
           .unique(subset=["chrom", "pos", "ref", "alt"]))
    path = tmp_path / "my_labels.tsv"
    lab.write_csv(path, separator="\t")
    stat = tmp_path / "stats.py"
    stat.write_text("import numpy as np\n"
                    "def top_decile_precision(score, label):\n"
                    "    label = np.asarray(label, bool)\n"
                    "    return float(label[score >= np.quantile(score, 0.9)].mean())\n")
    res = gg.bench(["AM"], datasets=[str(path)], metrics=["auroc", f"{stat}:top_decile_precision"], vs="none",
                   out=tmp_path / "o", figures=False, n_boot=10)
    t = res["results"]
    assert set(t["metric"]) == {"auroc", "top_decile_precision"}
    assert t.filter(pl.col("metric") == "top_decile_precision")["value"][0] > lab["is_pos"].mean()


# ------------------------------------------------------------------ compare
def test_compare_h2h_with_user_method(bundle_root, user_file, outdir):
    res = gg.compare([str(user_file), "AM", "popEVE", "sift"], datasets=["dd", "gnomad"],
                     metrics=["enrichment@0.95", "depletion@0.95"], out=outdir, n_boot=20, formats=["png"])
    rk = res["ranking"]
    assert set(rk["method"]) == {"avg_am_popeve", "AM", "popEVE", "sift"}
    pairs = res["pairs"]
    assert pairs.height == 6 * 2          # 6 pairs x (dd enrichment, gnomad depletion)
    assert pairs["winner"].is_in(["a", "b", "tie"]).all()
    assert list((outdir / "figures").glob("winmatrix_*.png"))


@pytest.mark.parametrize("merge", ["outer", "inner"])
def test_compare_merges(bundle_root, merge, tmp_path):
    res = gg.compare(["AM", "EVE", "cadd"], datasets=["clinvar_balanced"], metrics=["auroc"], merge=merge,
                     out=tmp_path / merge, figures=False, n_boot=10)
    t = res["results"]
    n = t["n"].unique().to_list()
    if merge == "inner":
        assert len(n) == 1                  # every method evaluated on the same variants
    else:
        assert t.filter(pl.col("method") == "EVE")["n"][0] < t.filter(pl.col("method") == "AM")["n"][0]


# ------------------------------------------------------------------ decompose
def test_decompose_partitions_are_exact(bundle_root, user_file, outdir):
    res = gg.decompose([str(user_file)], datasets=["dd", "gnomad"], vs=["AM", "mpc"], out=outdir,
                       formats=["png"])
    pt = res["partition"]
    cells = pt["gene_only"] + pt["within_only"] + pt["both"] + pt["neither"]
    np.testing.assert_allclose(cells.to_numpy(), pt["total"].to_numpy(), atol=1e-12)
    dp = res["depletion_partition"]
    cells = dp["gene_only"] + dp["within_only"] + dp["both"] + dp["neither"]
    np.testing.assert_allclose(cells.to_numpy(), dp["total"].to_numpy(), atol=1e-9)
    assert set(res["levels"]["method"]) == {"avg_am_popeve", "AM", "mpc"}


# ------------------------------------------------------------------ explain
def test_explain_with_shapley(bundle_root, user_file, outdir):
    res = gg.explain([str(user_file)], vs=["AM", "popEVE", "cadd"], genes=60, shapley=True,
                     shapley_features=["rsasa", "foldx_ddg", "plddt"], out=outdir, formats=["png"])
    tr = res["tracking"]
    assert {"avg_am_popeve", "AM"} <= set(tr["method"])
    assert tr["tracking"].is_between(0, 1).all()
    sh = res["shapley"]
    assert sh.height > 0
    assert (outdir / "utility.tsv").exists()


# ------------------------------------------------------------------ chives
def test_chives_train_and_reuse(bundle_root, outdir):
    pytest.importorskip("sklearn")
    res = gg.chives_train(name="CHIVES_test", methods=["AM", "popEVE"], max_iter=15, folds=3, fit_cap=50_000,
                          out=outdir, figures=False, vs="none")
    ev = res["evaluation"]
    d = ev.filter((pl.col("dataset") == "gnomad") & (pl.col("metric") == "depletion@0.95"))["value"][0]
    assert d > 0.1
    # the registered model is usable by name in other commands
    b = gg.bench(["CHIVES_test"], datasets=["dd"], vs="none", out=outdir / "reuse", figures=False, n_boot=10)
    assert b["results"].height > 0


def test_chives_loeuf_versions(bundle_root):
    from geneticsgym.chives.train import build_columns

    b = gg.data.bundle.Bundle(bundle_root)
    assert "loeuf_v2" in b.genes.columns
    gene = b.universe_column("gene", dtype=np.int32)
    cols = {v: dict(build_columns(b, [], [], v, False, gene)) for v in (True, "v4", "v2")}
    assert list(cols["v2"]) == ["loeuf"]
    assert np.array_equal(cols[True]["loeuf"], cols["v4"]["loeuf"], equal_nan=True)
    first = int(np.flatnonzero(gene >= 0)[0])
    g = b.genes.filter(pl.col("gene") == gene[first])
    assert cols["v4"]["loeuf"][first] == pytest.approx(g["loeuf"][0])
    assert cols["v2"]["loeuf"][first] == pytest.approx(g["loeuf_v2"][0])
    with pytest.raises(ValueError):
        build_columns(b, [], [], "v3", False, gene)


# ------------------------------------------------------------------ report + CLI
def test_report(bundle_root, user_file, outdir):
    res = gg.report([str(user_file)], vs=["AM"], datasets=["dd", "clinvar_balanced"], out=outdir,
                    formats=["png"])
    html = next(outdir.glob("*.html")).read_text()
    assert "avg_am_popeve" in html and "data:image/png;base64" in html
    assert res.outdir == outdir


def test_cli_bench_with_resource_limits(bundle_root, user_file, outdir, capsys):
    rc = cli(["bench", str(user_file), "--datasets", "dd", "--vs", "AM", "--no-figures", "--out", str(outdir),
              "--threads", "1", "--max-memory", "1G"])
    assert rc == 0
    t = pl.read_csv(outdir / "results.tsv", separator="\t")
    assert {"avg_am_popeve", "AM"} <= set(t["method"])
    run = json.loads((outdir / "run.json").read_text())
    assert run["budget"].startswith("1 threads, memory budget 1.0G")


def test_cli_reports_bad_input_cleanly(bundle_root, tmp_path, capsys):
    bad = tmp_path / "bad.tsv"
    bad.write_text("foo\tbar\n1\t2\n")
    rc = cli(["bench", str(bad), "--datasets", "dd", "--no-figures", "--out", str(tmp_path / "o")])
    assert rc != 0
    assert "chrom" in capsys.readouterr().err
