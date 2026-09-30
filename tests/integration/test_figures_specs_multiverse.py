"""Run folders (figures.json, spec.yaml), both figure backends, rerun / --config, multiverse, rank bootstrap,
new metrics, sidecar metadata, dataset registry, explain utility on a binary benchmark and CHIVES LOMO."""

from __future__ import annotations

import json

import numpy as np
import polars as pl
import pytest
import yaml

import geneticsgym as gg
from geneticsgym.cli.main import main as cli
from geneticsgym.figures.render import r_missing

pytestmark = pytest.mark.slow
HAS_R = r_missing() == []


def _value(res, dataset, method, metric, table="results"):
    t = res[table].filter((pl.col("dataset") == dataset) & (pl.col("method") == method)
                          & (pl.col("metric") == metric))
    assert t.height == 1, t
    return t["value"][0]


# ------------------------------------------------------------------ run folder + figures
def test_run_folder_contract_and_rerender(bundle_root, user_file, outdir):
    res = gg.bench([str(user_file)], datasets=["dd", "clinvar_balanced"], vs=["AM"], out=outdir, n_boot=10,
                   formats=["png"])
    spec = json.loads((outdir / "figures.json").read_text())
    types = {f["type"] for f in spec["figures"]}
    assert {"bench_panels", "pct_of_best", "coverage"} <= types
    m = pl.read_csv(outdir / "methods.tsv", separator="\t")
    assert set(m["name"]) == {"avg_am_popeve", "AM"}
    assert m.filter(pl.col("name") == "avg_am_popeve")["source"][0] == "user"
    assert (outdir / "spec.yaml").exists()
    first = sorted(p.name for p in (outdir / "figures").glob("*.png"))
    assert first
    for p in (outdir / "figures").glob("*.png"):
        p.unlink()
    out = gg.render_figures(outdir, "py", ["png"])
    assert sorted(p.name for p in (outdir / "figures").glob("*.png")) == first
    assert len(out) >= 3
    assert res.figures


@pytest.mark.skipif(not HAS_R, reason="Rscript or R packages not available")
def test_r_backend_draws_every_figure(bundle_root, user_file, tmp_path):
    runs = [
        gg.bench([str(user_file)], datasets=["dd", "clinvar_balanced"], vs=["AM", "popEVE"], out=tmp_path / "b",
                 n_boot=10, figures=False, rank_boot=20),
        gg.compare([str(user_file), "AM", "popEVE", "sift"], datasets=["dd"], out=tmp_path / "c", figures=False),
        gg.decompose([str(user_file)], datasets=["dd", "gnomad"], vs=["AM", "mpc"], out=tmp_path / "d",
                     figures=False),
    ]
    for res in runs:
        py = gg.render_figures(res.outdir, "py", ["png"])
        r = gg.render_figures(res.outdir, "r", ["png"])
        assert r, f"R drew nothing for {res.kind}"
        assert set(r) == set(py), (res.kind, set(py) ^ set(r))
        for paths in r.values():
            assert all(p.exists() and p.stat().st_size > 1000 for p in paths)


def test_figures_none_writes_spec_only(bundle_root, tmp_path):
    res = gg.bench(["AM"], datasets=["dd"], vs="none", out=tmp_path / "o", figures="none", n_boot=5)
    assert (tmp_path / "o" / "figures.json").exists()
    assert not (tmp_path / "o" / "figures").exists()
    assert res.figures == {}


# ------------------------------------------------------------------ specs
def test_rerun_reproduces_a_run(bundle_root, user_file, tmp_path):
    a = gg.compare([str(user_file), "AM", "popEVE"], datasets=["dd", "clinvar_balanced"], out=tmp_path / "a",
                   figures=False)
    spec = yaml.safe_load((tmp_path / "a" / "spec.yaml").read_text())
    assert spec["command"] == "compare" and "out" not in spec["args"]
    b = gg.rerun(tmp_path / "a", out=tmp_path / "b")
    cols = ["dataset", "metric", "method", "rank"]
    assert a["ranking"].select(cols).sort(cols).equals(b["ranking"].select(cols).sort(cols))
    assert cli(["rerun", str(tmp_path / "a" / "spec.yaml"), "-o", str(tmp_path / "c")]) == 0
    assert (tmp_path / "c" / "ranking.tsv").exists()


def test_cli_config_file_with_overrides(bundle_root, tmp_path):
    cfg = tmp_path / "cfg.yaml"
    cfg.write_text(yaml.safe_dump({"methods": ["AM", "sift"], "datasets": ["dd"], "vs": "none",
                                   "metrics": ["auroc"], "n_boot": 5, "figures": False}))
    assert cli(["bench", "--config", str(cfg), "-o", str(tmp_path / "a")]) == 0
    t = pl.read_csv(tmp_path / "a" / "results.tsv", separator="\t")
    assert set(t["metric"]) == {"auroc"} and set(t["method"]) == {"AM", "sift"}
    # the command line wins over the file
    assert cli(["bench", "--config", str(cfg), "-m", "enrichment@0.9", "-o", str(tmp_path / "b")]) == 0
    t = pl.read_csv(tmp_path / "b" / "results.tsv", separator="\t")
    assert set(t["metric"]) == {"enrichment@0.9"}
    # a run's own spec.yaml is a valid --config
    assert cli(["bench", "--config", str(tmp_path / "b" / "spec.yaml"), "-o", str(tmp_path / "c")]) == 0
    with pytest.raises(SystemExit):
        cli(["compare", "--config", str(tmp_path / "b" / "spec.yaml"), "--bogus"])
    assert cli(["compare", "--config", str(tmp_path / "b" / "spec.yaml"), "-o", str(tmp_path / "d")]) == 2


# ------------------------------------------------------------------ multiverse
def test_multiverse(bundle_root, user_file, outdir):
    res = gg.multiverse([str(user_file), "AM", "popEVE", "sift", "cadd"], datasets=["dd", "clinvar_balanced",
                                                                                    "chd"],
                        metrics=["enrichment@0.95", "auroc"], n_boot=10, out=outdir, formats=["png"])
    combos = res["combos"]
    assert combos.height == 3 * 2 * 3
    rs = res["rank_summary"]
    assert set(rs["method"]) == {"avg_am_popeve", "AM", "popEVE", "sift", "cadd"}
    assert (rs["best"] <= rs["median"]).all() and (rs["median"] <= rs["worst"]).all()
    assert rs["n_combos"].max() == combos.filter("kept").height
    sens = res["axis_sensitivity"]
    assert set(sens["axis"]) == {"dataset", "metric", "merge"}
    assert sens["mean_d"].drop_nans().is_between(0, 2).all()
    pc = res["pcoa_combos"]
    assert pc.height == combos.filter("kept").height and {"pc1", "pc2"} <= set(pc.columns)
    assert res["pcoa_axes"]["var_explained"].sum() == pytest.approx(1.0)
    for name in ("rank_range", "axis_sensitivity", "pcoa"):
        assert (outdir / "figures" / f"{name}.png").exists()


def test_multiverse_distance_and_pcoa_units():
    from geneticsgym.analyses.multiverse import _pcoa, tau_distance

    a = {"m1": 1, "m2": 2, "m3": 3, "m4": 4, "m5": 5}
    assert tau_distance(a, a) == pytest.approx(0.0)
    assert tau_distance(a, {k: 6 - v for k, v in a.items()}) == pytest.approx(2.0)
    assert np.isnan(tau_distance(a, {"m1": 1, "m2": 2}))
    pts = np.array([[0, 0], [1, 0], [0, 2], [3, 1]], float)
    D = np.sqrt(((pts[:, None] - pts[None]) ** 2).sum(-1))
    meta = pl.DataFrame({"combo": list("abcd"), "dataset": list("abcd"), "metric": "m", "merge": "outer"})
    ranks = {c: {"x": i, "y": 1, "z": 2, "w": 3} for i, c in enumerate("abcd")}
    combos, _, axes, neg = _pcoa(D, meta, ranks, 2)
    E = np.sqrt(((combos.select("pc1", "pc2").to_numpy()[:, None] - combos.select("pc1", "pc2").to_numpy()[None])
                 ** 2).sum(-1))
    np.testing.assert_allclose(E, D, atol=1e-9)          # Euclidean input: exact embedding
    assert neg == pytest.approx(0.0, abs=1e-9)


# ------------------------------------------------------------------ metrics
def test_rank_bootstrap_and_new_metrics(bundle_root, tmp_path):
    res = gg.bench(["AM", "popEVE", "sift", "cadd"], datasets=["dd", "chd", "clinvar_balanced"], vs="none",
                   metrics=["enrichment@0.95", "enrichment_wg@0.95", "rate_ratio@0.95", "spearman"],
                   rank_boot=50, n_boot=5, out=tmp_path / "o", formats=["png"])
    rb = res["rank_bootstrap"]
    assert rb.height == 8 and set(rb["dataset"]) == {"median", "mean"} and rb["n_datasets"][0] == 3
    assert (rb["rank_lo"] <= rb["rank_hi"]).all()
    assert (tmp_path / "o" / "figures" / "rank_bootstrap.png").exists()
    assert _value(res, "dd", "AM", "enrichment_wg@0.95") > 1
    rr = _value(res, "dd", "AM", "rate_ratio@0.95")
    t = res["results"].filter((pl.col("dataset") == "dd") & (pl.col("method") == "AM")
                              & (pl.col("metric") == "rate_ratio@0.95"))
    assert rr == pytest.approx((t["tp"][0] / t["n_cases"][0]) / (t["fp"][0] / t["n_controls"][0]))
    assert 0 < _value(res, "dd", "AM", "spearman") < 1


def test_spearman_macro_on_grouped_user_benchmark(bundle_root, tmp_path):
    from geneticsgym.data.bundle import Bundle

    b = Bundle(bundle_root)
    u = b.scan_universe().select("chrom", "pos", "ref", "alt", "gene", "AM").collect().drop_nulls().head(3000)
    rng = np.random.default_rng(0)
    df = u.with_columns(value=pl.col("AM") + rng.normal(size=u.height),
                        group=(pl.int_range(pl.len()) % 5).cast(pl.Utf8).str.replace("^", "assay_"))
    path = tmp_path / "dms.tsv"
    df.select("chrom", "pos", "ref", "alt", "value", "group").write_csv(path, separator="\t")
    res = gg.bench(["AM", "sift"], datasets=[f"dms={path}"], metrics=["spearman", "spearman_macro"], vs="none",
                   figures=False, out=tmp_path / "o")
    t = res["results"].filter(pl.col("method") == "AM")
    macro = t.filter(pl.col("metric") == "spearman_macro")
    assert macro["n_groups"][0] == 5
    assert 0.2 < macro["value"][0] < 1


def test_custom_stat_lower_is_better_in_compare(bundle_root, tmp_path):
    stat = tmp_path / "s.py"
    stat.write_text("import numpy as np\n"
                    "def miss_rate(score, label):\n"
                    "    label = np.asarray(label, bool)\n"
                    "    return float(1 - label[score >= np.quantile(score, 0.9)].mean())\n")
    kw = dict(datasets=["dd"], metrics=[f"{stat}:miss_rate"], merge="outer", figures=False, n_boot=5)
    low = gg.compare(["AM", "sift"], stat_lower_is_better=True, out=tmp_path / "a", **kw)["ranking"]
    t = low.sort("rank")
    assert t["value"][0] <= t["value"][1]


# ------------------------------------------------------------------ sidecars and registries
def test_method_sidecar(bundle_root, user_file, tmp_path, capsys):
    import shutil

    f = tmp_path / "vep.tsv.gz"
    shutil.copy(user_file, f)
    (tmp_path / "vep.yaml").write_text(yaml.safe_dump({
        "name": "MyVEP", "label": "My VEP", "citation": "Doe 2026",
        "flags": {"population_sources": ["gnomad_v4"], "trained_on_clinical_labels": True}}))
    res = gg.bench([str(f)], datasets=["clinvar_balanced"], metrics=["auroc"], vs="none", figures=False,
                   out=tmp_path / "o", n_boot=5)
    t = res["results"]
    assert t["method"][0] == "MyVEP" and t["label"][0] == "My VEP"
    assert "ClinVar" in t["leakage"][0]
    assert cli(["methods", "info", str(f)]) == 0
    out = capsys.readouterr().out
    assert "Doe 2026" in out and "sidecar" in out and "leakage" in out
    assert cli(["methods", "info", "AM"]) == 0


def test_dataset_sidecar_registry_and_gene_filter(bundle_root, tmp_path, capsys):
    from geneticsgym.data.bundle import Bundle

    b = Bundle(bundle_root)
    lab = (b.scan_benchmarks().filter(pl.col("y__dd").is_not_null())
           .select("chrom", "pos", "ref", "alt", "ensg", pl.col("y__dd").cast(pl.Int8).alias("is_pos")).collect())
    path = tmp_path / "cohort.tsv"
    lab.write_csv(path, separator="\t")
    genes = lab["ensg"].unique().sort().head(30).to_list()
    (tmp_path / "genes.txt").write_text("\n".join(genes))
    (tmp_path / "cohort.yaml").write_text(yaml.safe_dump({"label": "My cohort", "n_cases": 1000,
                                                          "n_controls": 800, "genes": "genes.txt",
                                                          "description": "test cohort"}))
    assert cli(["datasets", "add", "mycohort", str(path)]) == 0
    assert cli(["datasets", "info", "mycohort"]) == 0
    out = capsys.readouterr().out
    assert "My cohort" in out and "30 genes" in out and "1000" in out
    res = gg.bench(["AM"], datasets=["mycohort"], metrics=["enrichment@0.95", "rate_ratio@0.95"], vs="none",
                   figures=False, out=tmp_path / "o", n_boot=5)
    t = res["results"]
    assert t["dataset_label"][0] == "My cohort"
    n_in = lab.filter(pl.col("ensg").is_in(genes)).height
    assert t.filter(pl.col("metric") == "enrichment@0.95")["n"][0] <= n_in
    assert np.isfinite(t.filter(pl.col("metric") == "rate_ratio@0.95")["value"][0])
    assert cli(["datasets", "list"]) == 0
    assert "mycohort" in capsys.readouterr().out
    assert cli(["datasets", "remove", "mycohort"]) == 0


# ------------------------------------------------------------------ explain / decompose / chives
def test_explain_utility_on_binary_benchmark(bundle_root, outdir):
    res = gg.explain(["AM"], vs=["popEVE", "cadd", "sift"], genes=0, utility_datasets=["clinvar_balanced"],
                     out=outdir, formats=["png"])
    u = res["utility"]
    assert "utility_clinvar_balanced" in u.columns
    assert u["utility_clinvar_balanced"].drop_nans().drop_nulls().len() == u.height
    assert (outdir / "figures" / "explain_utility_clinvar_balanced.png").exists()


def test_decompose_counts_match_rates(bundle_root, tmp_path):
    res = gg.decompose(["AM", "popEVE"], datasets=["dd"], vs="none", out=tmp_path / "o", formats=["png"])
    pt = res["partition"]
    np.testing.assert_allclose((pt["n_selected"] / pt["n"]).to_numpy(), pt["total"].to_numpy())
    cells = pt["n_gene_only"] + pt["n_within_only"] + pt["n_both"] + pt["n_neither"]
    assert (cells == pt["n_selected"]).all()
    assert (tmp_path / "o" / "figures" / "decompose_counts_dd.png").exists()


def test_track_all_matches_pairwise():
    from geneticsgym.analyses.explain import mean_gene_spearman, track_all

    rng = np.random.default_rng(1)
    n = 5_000
    g = rng.integers(-1, 40, n).astype(np.int32)
    S = rng.normal(size=(n, 4)).astype(np.float32)
    S[:, 1] = np.round(S[:, 1])
    S[rng.random(n) < 0.2, 2] = np.nan
    F = rng.normal(size=(n, 5)).astype(np.float32)
    F[:, 0] = np.round(F[:, 0] * 2)
    hole = rng.random(n) < 0.3
    F[hole, 1] = np.nan
    F[hole, 2] = np.nan
    F[rng.random(n) < 0.1, 3] = np.nan
    F[:, 4] = np.nan
    from geneticsgym.analyses import explain

    whole = {(i, j): (r, ng) for i, j, r, ng in track_all(S, F, g)}
    saved = explain._block_sizes
    explain._block_sizes = lambda n_rows, n_m, n_f: (1, 2)
    try:
        blocks = {(i, j): (r, ng) for i, j, r, ng in track_all(S, F, g)}
    finally:
        explain._block_sizes = saved
    for got in (whole, blocks):
        assert len(got) == 20
        for i in range(4):
            for j in range(5):
                r0, n0 = mean_gene_spearman(S[:, i], F[:, j], g)
                r1, n1 = got[(i, j)]
                assert n1 == n0 and (r1 == r0 or (r0 != r0 and r1 != r1))


def test_within_gene_rank():
    from geneticsgym.chives.train import within_gene_rank

    x = np.array([3.0, 1.0, np.nan, 2.0, 5.0, 5.0], dtype=np.float32)
    g = np.array([0, 0, 0, 0, 1, 1])
    r = within_gene_rank(x, g)
    np.testing.assert_allclose(r[[0, 1, 3]], [1.0, 1 / 3, 2 / 3])
    assert np.isnan(r[2])
    np.testing.assert_allclose(r[4:], [0.75, 0.75])


def test_population_analyses_inner_merge(bundle_root, tmp_path):
    pytest.importorskip("sklearn")
    from geneticsgym.analyses.population import inner_mask
    from geneticsgym.data.bundle import get_bundle
    from geneticsgym.methods.aligned import method_data
    from geneticsgym.methods.registry import resolve

    names = ["AM", "popEVE", "sift"]
    bundle = get_bundle()
    n_inner = int(inner_mask([method_data(m, bundle) for m in resolve(names, bundle)]).sum())
    outer = gg.explain(["AM"], vs=names[1:], genes=0, out=tmp_path / "o", figures=False)
    inner = gg.explain(["AM"], vs=names[1:], genes=0, merge="inner", shapley=True,
                       shapley_features=["rsasa", "foldx_ddg"], fit_cap=5_000, eval_cap=5_000,
                       out=tmp_path / "i", figures=False)
    assert inner.params["merge"] == "inner"
    assert (inner["utility"]["coverage"] <= outer["utility"]["coverage"] + 1e-12).all()
    assert inner["utility"]["coverage"].max() * bundle.full_manifest["n_rows"] <= n_inner + 1
    sh = inner["shapley"]
    assert set(sh["method"]) == set(names) and sh["value"].is_finite().all()
    alone = gg.explain(["AM"], vs=names[1:], merge="inner", shapley_only=True, shapley_features=["rsasa", "foldx_ddg"],
                       fit_cap=5_000, eval_cap=5_000, out=tmp_path / "s", figures=False)
    assert alone["shapley"].equals(sh) and "tracking" not in alone.tables

    tr = gg.chives_train(name="CHIVES_inner", methods="none", max_iter=10, mode="insample", fit_cap=20_000,
                         merge="inner", inner_methods=names, evaluate=False, register=False,
                         out=tmp_path / "c", figures=False)
    assert tr.params["merge"] == "inner"
    lo = gg.chives_lomo(methods=names, seeds=[0], fit_cap=20_000, max_iter=10, merge="inner",
                        out=tmp_path / "l", figures=False)
    assert lo.params["merge"] == "inner" and lo["lomo"]["alone"].is_finite().all()
    with pytest.raises(ValueError, match="merge"):
        gg.explain(["AM"], vs="none", merge="h2h", out=tmp_path / "x", figures=False)


def test_chives_lomo(bundle_root, outdir):
    pytest.importorskip("sklearn")
    res = gg.chives_lomo(methods=["AM", "popEVE", "sift"], seeds=[0, 1], fit_cap=30_000, max_iter=10, out=outdir,
                         formats=["png"])
    lo = res["lomo"]
    assert set(lo["method"]) == {"AM", "popEVE", "sift"}
    assert (lo["complete_lo"] <= lo["complete"]).all() and (lo["complete"] <= lo["complete_hi"]).all()
    np.testing.assert_allclose(lo["gap"].to_numpy(), (lo["complete"] - lo["without"]).to_numpy())
    assert res["lomo_complete"].height == 2
    assert (outdir / "figures" / "chives_lomo.png").exists()
