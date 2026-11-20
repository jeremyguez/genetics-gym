"""Faster code paths give the results of the ones they replace."""

import math

import numpy as np
import polars as pl
import pytest

import geneticsgym as gg


def test_gene_lexsort_matches_numpy():
    from geneticsgym.metrics import kernels

    rng = np.random.default_rng(3)
    n = kernels.MIN_ROWS + 50_000
    g = rng.integers(0, 700, n)
    v = np.round(rng.normal(size=n), 1)
    v[rng.random(n) < 0.05] = 0.0
    v[rng.random(n) < 0.05] = -0.0
    np.testing.assert_array_equal(kernels.gene_lexsort(v, g), np.lexsort((v, g)))


def _spearman_by_group_loop(y, s, group, min_rows):
    from scipy.stats import rankdata

    ok = np.isfinite(y) & np.isfinite(s) & (group >= 0)
    y, s, g = y[ok], s[ok], group[ok]
    order = np.argsort(g, kind="stable")
    y, s, g = y[order], s[order], g[order]
    bounds = np.flatnonzero(np.r_[True, g[1:] != g[:-1], True])
    out = []
    for a, b in zip(bounds[:-1], bounds[1:]):
        if b - a < min_rows:
            continue
        ry = rankdata(y[a:b]) - (b - a + 1) / 2
        rs = rankdata(s[a:b]) - (b - a + 1) / 2
        den = math.sqrt(float(ry @ ry) * float(rs @ rs))
        out.append(abs(float(ry @ rs) / den) if den > 0 else math.nan)
    return np.asarray(out, dtype=float)


def test_spearman_by_group_matches_loop():
    from geneticsgym.engine.evaluate import MIN_GROUP_ROWS, spearman_by_group

    rng = np.random.default_rng(4)
    n = 20_000
    group = rng.integers(-1, 900, n)
    y = (rng.random(n) < 0.3).astype(float)
    s = np.round(rng.normal(size=n), 1)
    s[rng.random(n) < 0.05] = np.nan
    y[group == 5] = 1.0
    new = spearman_by_group(y, s, group)
    old = _spearman_by_group_loop(y, s, group, MIN_GROUP_ROWS)
    assert new.shape == old.shape
    np.testing.assert_allclose(new, old, rtol=1e-12, atol=1e-15, equal_nan=True)


def test_stored_percentile_at_the_cutoff_is_selected():
    from geneticsgym.metrics.depletion import in_top_percentile

    pct = np.array([19 / 20, 38 / 40, 18 / 20, 0.9499], dtype=np.float32).astype(np.float64)
    assert in_top_percentile(pct, 0.95).tolist() == [True, True, False, False]


def test_balanced_clinvar_stays_balanced_in_the_inner_merge(bundle_root):
    from geneticsgym.data.bundle import get_bundle
    from geneticsgym.datasets.registry import resolve as dresolve
    from geneticsgym.engine.frame import inner_frame, s_col
    from geneticsgym.methods.aligned import method_data
    from geneticsgym.methods.registry import resolve

    bundle = get_bundle()
    names = ["AM", "popEVE", "sift", "cadd"]
    mdatas = [method_data(m, bundle) for m in resolve(names, bundle)]
    df = inner_frame(dresolve("clinvar_balanced", bundle)[0], mdatas, bundle, names)
    assert df.height > 0
    per_gene = df.group_by("gene").agg(pl.col("y").sum().alias("pos"), (~pl.col("y")).sum().alias("neg"))
    assert (per_gene["pos"] == per_gene["neg"]).all()
    assert all(df[s_col(n)].is_not_nan().all() and df[s_col(n)].is_not_null().all() for n in names)


def test_rank_bootstrap_reports_the_bootstrap_median(bundle_root, tmp_path):
    res = gg.bench(["AM", "popEVE", "sift", "cadd"], datasets=["dd", "chd", "clinvar_balanced"], vs="none",
                   metrics=["enrichment@0.95"], rank_boot=60, n_boot=5, out=tmp_path / "o", figures=False)
    rb = res["rank_bootstrap"]
    assert {"boot_median", "boot_mean"} <= set(rb.columns)
    assert ((rb["rank_lo"] <= rb["boot_median"]) & (rb["boot_median"] <= rb["rank_hi"])).all()
    again = gg.bench(["AM", "popEVE", "sift", "cadd"], datasets=["dd", "chd", "clinvar_balanced"], vs="none",
                     metrics=["enrichment@0.95"], rank_boot=60, n_boot=5, out=tmp_path / "p", figures=False)
    assert again["rank_bootstrap"].equals(rb)


def test_multiverse_combine_matches_a_joint_run(bundle_root, tmp_path):
    kw = dict(methods=["AM", "popEVE", "sift", "cadd", "polyphen"], metrics=["enrichment@0.95", "auroc"],
              n_boot=10, figures=False)
    a = gg.multiverse(datasets=["dd"], out=tmp_path / "a", **kw)
    b = gg.multiverse(datasets=["clinvar_balanced"], out=tmp_path / "b", **kw)
    joint = gg.multiverse(datasets=["dd", "clinvar_balanced"], out=tmp_path / "j", **kw)
    both = gg.multiverse_combine([a.outdir, b.outdir], out=tmp_path / "c", figures=False)
    assert both["combos"].sort("combo").select("combo", "kept").equals(
        joint["combos"].sort("combo").select("combo", "kept"))
    if "rank_summary" in joint.tables:
        assert both["rank_summary"].equals(joint["rank_summary"])
        ax_j = joint["axis_sensitivity"].sort("axis")
        ax_c = both["axis_sensitivity"].sort("axis")
        np.testing.assert_allclose(ax_c["mean_d"].to_numpy(), ax_j["mean_d"].to_numpy(), equal_nan=True)


@pytest.mark.parametrize("q", [0.95])
def test_topq_weights_unchanged_by_the_compiled_sort(q):
    from geneticsgym.metrics import depletion, kernels

    rng = np.random.default_rng(5)
    n = kernels.MIN_ROWS + 30_000
    g = rng.integers(-1, 400, n)
    s = np.round(rng.normal(size=n), 1)
    s[rng.random(n) < 0.1] = np.nan
    fast = depletion.topq_weights(s, q, g)
    saved = kernels._gene_lexsort
    kernels._gene_lexsort = lambda: None
    try:
        slow = depletion.topq_weights(s, q, g)
        pct_slow = depletion.within_gene_percentile(s, g)
    finally:
        kernels._gene_lexsort = saved
    np.testing.assert_array_equal(fast, slow)
    np.testing.assert_array_equal(depletion.within_gene_percentile(s, g), pct_slow)



def test_ascertainment_tables(bundle_root, tmp_path):
    res = gg.ascertainment(["AM", "popEVE", "sift", "cadd"], out=tmp_path / "a", figures=False)
    from geneticsgym.data.bundle import get_bundle

    g = res["gene_table"]
    lab = get_bundle().scan_benchmarks().filter(pl.col("gene").is_not_null()).select("y__clinvar").collect()
    assert int(g["clinvar_case"].sum()) == int(lab["y__clinvar"].sum())
    conc = res["concentration"]
    assert conc.group_by("dataset").agg(pl.col("cum_share").max())["cum_share"].to_list() == pytest.approx(
        [1.0] * conc["dataset"].n_unique())
    ma = res["method_attention"]
    assert set(ma["method"]) == {"AM", "popEVE", "sift", "cadd"} and ma["gain"].is_finite().all()


def test_paper_figure_targets_and_inputs(bundle_root, tmp_path):
    from geneticsgym import paper
    from geneticsgym.figures import paper_figures as PF
    from geneticsgym.figures import paper_inputs as PI

    assert PF.parse("fig4b") == ("fig4", "b") and PF.parse("ED5") == ("ed5", None) and PF.parse("edf9a") == ("ed9", "a")
    with pytest.raises(ValueError):
        PF.parse("fig3z")
    figs = paper.targets(["fig3", "supp2a"])
    assert paper.steps_for(figs) == ["fig3", "ed6"]
    idx = paper.run(tmp_path, version="current", panels=paper.steps_for(figs), figures=False,
                    data=bundle_root.parent, jobs=1)
    assert idx["status"].to_list() == ["done"] * idx.height
    root = tmp_path / "current"
    for fid in ("fig3", "supp2"):
        data = tmp_path / fid
        data.mkdir()
        PI.build(PF.FIGURES[fid], root, data)
        assert sorted(p.name for p in data.iterdir())
    dec = pl.read_csv(tmp_path / "supp2" / "num_denom_decomp.tsv", separator="\t")
    assert {"model", "metric", "n_total", "both", "gene_only", "within_only", "neither"} == set(dec.columns)
    lv = pl.read_csv(tmp_path / "fig3" / "enrich_levels_cd.tsv", separator="\t")
    assert list(lv.columns) == ["model", "variant", "gene_mean", "within_gene", "clinvar_training"]


def test_paper_balanced_clinvar_inputs_are_within_gene(bundle_root, tmp_path):
    from geneticsgym import paper
    from geneticsgym.figures import paper_figures as PF
    from geneticsgym.figures import paper_inputs as PI

    idx = paper.run(tmp_path, version="current", panels=["fig2", "ed3", "ed4"], figures=False,
                    data=bundle_root.parent, jobs=1)
    assert idx["status"].to_list() == ["done"] * idx.height
    root = tmp_path / "current"
    rb = pl.read_csv(root / "ed4" / "rank_bootstrap" / "rank_bootstrap.tsv", separator="\t")
    assert set(rb["within_gene"]) == {"clinvar_balanced"}
    for fid in ("fig2", "ed3", "supp3"):
        (tmp_path / fid).mkdir()
        PI.build(PF.FIGURES[fid], root, tmp_path / fid)
    f = pl.read_csv(tmp_path / "fig2" / "panelF_popfreq_year.tsv", separator="\t")
    assert set(f["dataset"]) <= set(PI.YEAR_TEST_DATASETS) and f["p_value"].is_between(0, 1).all()
    wg = pl.read_csv(root / "fig2" / "balanced_wg_outer" / "results.tsv", separator="\t")
    b = pl.read_csv(tmp_path / "fig2" / "benchmarks.tsv", separator="\t").filter(pl.col("dataset") == "clinvar_balanced")
    assert dict(zip(b["method"], b["value"])) == pytest.approx(dict(zip(wg["method"], wg["value"])))
    ma = pl.read_csv(tmp_path / "ed3" / "method_attention.tsv", separator="\t")
    assert "partial_rho_loeuf_given_pubs" in ma.columns
