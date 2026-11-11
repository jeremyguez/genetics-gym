import numpy as np
import polars as pl

from geneticsgym.analyses import ascertainment as A


def _genes(n=400, seed=1):
    rng = np.random.default_rng(seed)
    pubs = rng.poisson(5, n)
    case = rng.poisson(1 + pubs / 2)
    ctrl = rng.poisson(3, n)
    return pl.DataFrame({"gene": np.arange(n), "n_var": rng.integers(50, 500, n), "pubs_focused": pubs,
                         "LOEUF": pl.Series(rng.random(n)).scatter(rng.choice(n, n // 10, replace=False), None),
                         "x_case": case, "x_ctrl": ctrl,
                         "bal_case": np.minimum(case, ctrl), "bal_ctrl": np.minimum(case, ctrl)})


def test_baselines_estimate_and_gene_bootstrap_ci():
    g = _genes()
    t = A.baselines(g, {"x": "X", "bal": "Balanced"}, n_boot=500)
    assert t.columns == ["dataset", "score", "enrichment", "ci_low", "ci_high"]
    for r in t.iter_rows(named=True):
        score, desc = {"Publications": ("pubs_focused", True), "Constraint (LOEUF)": ("LOEUF", False)}[r["score"]]
        ds = {"X": "x", "Balanced": "bal"}[r["dataset"]]
        assert np.isclose(r["enrichment"], A.gene_score_enrichment(g, score, ds, desc))
        assert r["ci_low"] <= r["enrichment"] <= r["ci_high"]
    pubs = t.filter((pl.col("dataset") == "X") & (pl.col("score") == "Publications")).row(0, named=True)
    assert pubs["enrichment"] > 1 and pubs["ci_high"] > pubs["ci_low"]
    assert np.allclose(t.filter(pl.col("dataset") == "Balanced")[["enrichment", "ci_low", "ci_high"]].to_numpy(), 1)
    assert t.equals(A.baselines(g, {"x": "X", "bal": "Balanced"}, n_boot=500))


def test_paired_ratio_of_the_two_gene_scores():
    g = _genes()
    single, paired = A.bootstrap_baselines(g, {"x": "X", "bal": "Balanced"}, n_boot=500)
    assert single.equals(A.baselines(g, {"x": "X", "bal": "Balanced"}, n_boot=500))
    e = dict(zip(zip(single["dataset"], single["score"]), single["enrichment"]))
    x = paired.filter(pl.col("dataset") == "X").row(0, named=True)
    assert np.isclose(x["ratio"], e[("X", "Publications")] / e[("X", "Constraint (LOEUF)")])
    assert x["ci_low"] <= x["ratio"] <= x["ci_high"] and 0 <= x["p_value"] <= 1
    assert paired.filter(pl.col("dataset") == "Balanced")["p_value"].item() == 1


def test_top_fraction_selects_the_top_q_of_rows():
    g = _genes()
    for score, desc in (("pubs_focused", True), ("LOEUF", False)):
        frac = A.top_fraction(g, score, desc, q=0.05)
        has = g[score].is_not_null().to_numpy()
        nv = g["n_var"].to_numpy()
        assert np.isclose((frac * nv).sum(), 0.05 * nv[has].sum())
        assert not frac[~has].any()
