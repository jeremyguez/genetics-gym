import math

import numpy as np
import pytest

from geneticsgym.metrics import binary, curves
from geneticsgym.metrics.cutoffs import cutoffs_from_values
from geneticsgym.metrics.depletion import (
    depletion,
    gene_mean,
    partition_depletion,
    topq_weights,
    within_gene_percentile,
)
from geneticsgym.metrics.spec import parse_metric, parse_metrics


# ------------------------------------------------------------------ cutoffs
def test_cutoff_is_kth_largest():
    v = np.arange(1, 101, dtype=np.float32)
    c = cutoffs_from_values(v, [0.9, 0.5, 0.75])
    assert c[0.9] == 91.0           # k = 10: 91..100
    assert c[0.5] == 51.0
    assert c[0.75] == 76.0


def test_cutoff_uses_the_manuscript_float_convention():
    # k = ceil((1 - q) * n) in float64, as in the manuscript code: (1 - 0.95) * 100 = 5.000000000000004 -> k = 6
    v = np.arange(1, 101, dtype=np.float32)
    assert cutoffs_from_values(v, [0.95])[0.95] == 95.0


def test_cutoff_ignores_nan_and_handles_empty():
    v = np.array([np.nan, 1, 2, 3, np.nan], dtype=np.float32)
    assert cutoffs_from_values(v, [0.5])[0.5] == 2.0
    assert cutoffs_from_values(np.array([np.nan]), [0.5])[0.5] == math.inf


def test_cutoff_scope_override_then_dataset_then_genome():
    from geneticsgym.datasets.registry import Dataset, _package_datasets
    from geneticsgym.engine.cutoffs import cutoff_scope

    own = Dataset(name="g", label="g", kind="binary", meta={"cutoff_scope": "dataset"})
    plain = Dataset(name="d", label="d", kind="binary", meta={})
    assert (cutoff_scope(own), cutoff_scope(plain)) == ("dataset", "genome")
    assert (cutoff_scope(own, "genome"), cutoff_scope(plain, "dataset")) == ("genome", "dataset")
    with pytest.raises(ValueError):
        cutoff_scope(plain, "gene")
    pkg = _package_datasets()
    assert {k for k, v in pkg.items() if v.get("cutoff_scope") == "dataset"} == {"genebass", "fine_mapped"}


# ------------------------------------------------------------------ top-q weights
def test_topq_genome_exact_budget_with_ties():
    rng = np.random.default_rng(0)
    s = rng.integers(0, 20, size=1003).astype(float)       # heavy ties
    s[::17] = np.nan
    w = topq_weights(s, 0.9)
    n = np.isfinite(s).sum()
    assert w.sum() == pytest.approx(0.1 * n)
    assert np.all(w[~np.isfinite(s)] == 0)
    # monotone: a higher score never gets a lower weight
    order = np.argsort(np.where(np.isfinite(s), s, -np.inf))
    assert np.all(np.diff(w[order]) >= -1e-12)


def test_topq_selects_the_top_fraction():
    s = np.arange(100, dtype=float)
    w = topq_weights(s, 0.95)
    assert w.sum() == pytest.approx(5)
    np.testing.assert_allclose(w[95:], 1)
    np.testing.assert_allclose(w[:95], 0, atol=1e-12)


def test_topq_within_gene_budget_per_gene():
    rng = np.random.default_rng(1)
    gene = np.repeat(np.arange(30), rng.integers(5, 60, size=30))
    s = rng.integers(0, 8, size=gene.size).astype(float)
    w = topq_weights(s, 0.8, gene=gene)
    per_gene = np.bincount(gene, weights=w)
    counts = np.bincount(gene)
    np.testing.assert_allclose(per_gene, 0.2 * counts)


def test_topq_within_gene_chunked_matches_unchunked(monkeypatch):
    from geneticsgym.metrics import depletion as dep

    rng = np.random.default_rng(2)
    gene = np.sort(rng.integers(0, 200, size=20_000))
    s = rng.normal(size=gene.size)
    full = topq_weights(s, 0.9, gene=gene)
    wp_full = within_gene_percentile(s, gene)
    monkeypatch.setattr(dep, "CHUNK_ROWS", 1_000)
    np.testing.assert_allclose(topq_weights(s, 0.9, gene=gene), full)
    np.testing.assert_allclose(within_gene_percentile(s, gene), wp_full)


# ------------------------------------------------------------------ within-gene ranks
def test_within_gene_percentile_ties_share_upper_rank():
    s = np.array([1.0, 2.0, 2.0, 3.0, 5.0, np.nan])
    g = np.array([0, 0, 0, 0, 1, 1])
    wp = within_gene_percentile(s, g)
    np.testing.assert_allclose(wp[:5], [0.25, 0.75, 0.75, 1.0, 1.0])
    assert np.isnan(wp[5])


def test_gene_mean():
    s = np.array([1.0, 3.0, np.nan, 10.0])
    g = np.array([0, 0, 0, 2])
    np.testing.assert_allclose(gene_mean(s, g), [2.0, 2.0, 2.0, 10.0])


# ------------------------------------------------------------------ depletion
def test_depletion_formula_and_partition_is_additive():
    rng = np.random.default_rng(3)
    n = 5000
    exp = rng.uniform(0.1, 1.0, n)
    obs = rng.poisson(exp).astype(float)
    s = rng.normal(size=n)
    rho = obs.sum() / exp.sum()
    w = topq_weights(s, 0.9)
    d = depletion(w, obs, exp, rho)
    assert d == pytest.approx(1 - (w @ obs / (w @ exp)) / rho)
    in_g = rng.random(n) < 0.3
    in_w = rng.random(n) < 0.5
    part = partition_depletion(w, in_g, in_w, obs, exp, rho)
    cells = part["both"] + part["gene_only"] + part["within_only"] + part["neither"]
    assert cells == pytest.approx(part["total"], abs=1e-12)
    shares = sum(part[f"share_{c}"] for c in ("both", "gene_only", "within_only", "neither"))
    assert shares == pytest.approx(1.0)


def test_rank_bootstrap_groups_match_one_weight_per_row():
    from geneticsgym.analyses.bench import row_groups

    rng = np.random.default_rng(5)
    bits = rng.random((20_000, 9)) < np.array([0.1, 0.5, 0.05, 0.9, 0.3, 0.5, 0.95, 0.2, 0.7])
    first, size = row_groups(bits)
    assert size.sum() == bits.shape[0] and size.size < 600
    M = bits.astype(float)
    U = M[first]
    np.testing.assert_array_equal(size @ U, M.sum(0))
    packed = np.ascontiguousarray(np.packbits(bits, axis=1))
    _, inverse = np.unique(packed.view(np.dtype((np.void, packed.shape[1]))).ravel(), return_inverse=True)
    np.testing.assert_array_equal(U[inverse], M)
    per_row = rng.poisson(1.0, size=(4000, M.shape[0])) @ M
    grouped = rng.poisson(size, size=(4000, size.size)) @ U
    np.testing.assert_allclose(grouped.mean(0), per_row.mean(0), rtol=0.02)
    np.testing.assert_allclose(grouped.std(0), per_row.std(0), rtol=0.06)


def test_relative_oe_is_one_minus_depletion_with_flipped_ci_and_winner():
    from geneticsgym.engine.evaluate import evaluate
    from geneticsgym.metrics.depletion import paired_as_metric
    from geneticsgym.metrics.spec import parse_metric

    rng = np.random.default_rng(4)
    n = 4000
    exp = rng.uniform(0.1, 1.0, n)
    s = rng.normal(size=n)
    obs = rng.poisson(exp * np.exp(0.5 * s)).astype(float)
    gene = np.repeat(np.arange(n // 20), 20)
    d = evaluate(parse_metric("depletion@0.95"), None, s, gene=gene, obs=obs, exp=exp)
    oe = evaluate(parse_metric("oe@0.95"), None, s, gene=gene, obs=obs, exp=exp)
    w = topq_weights(s, 0.95)
    assert oe["value"] == pytest.approx((w @ obs / (w @ exp)) / (obs.sum() / exp.sum()))
    assert oe["value"] == pytest.approx(1 - d["value"]) and oe["value"] > 1
    assert (oe["ci_low"], oe["ci_high"]) == pytest.approx((1 - d["ci_high"], 1 - d["ci_low"]))
    assert evaluate(parse_metric("oe_wg@0.95"), None, s, gene=gene, obs=obs, exp=exp)["value"] > 1
    assert paired_as_metric("oe", 0.2, 0.5, 0.01, 0.99) == pytest.approx((0.8, 0.5, 0.99, 0.01))
    assert paired_as_metric("depletion", 0.2, 0.5, 0.01, 0.99) == (0.2, 0.5, 0.01, 0.99)


# ------------------------------------------------------------------ binary metrics
def test_enrichment_is_positive_likelihood_ratio():
    y = np.array([1, 1, 1, 0, 0, 0, 0, 0], dtype=bool)
    sel = np.array([1, 1, 0, 1, 0, 0, 0, 0], dtype=bool)
    c = binary.contingency(y, sel)
    assert (c.tp, c.fp, c.fn, c.tn) == (2, 1, 1, 4)
    assert binary.enrichment_value(c) == pytest.approx((2 / 3) / (1 / 5))
    lo, hi = binary.enrichment_ci(c)
    assert lo < binary.enrichment_value(c) < hi


def test_auroc_matches_mann_whitney():
    rng = np.random.default_rng(4)
    y = rng.random(400) < 0.3
    s = rng.normal(size=400) + y
    auc, lo, hi = curves.auroc(y, s)
    pos, neg = s[y], s[~y]
    mw = ((pos[:, None] > neg[None, :]).sum() + 0.5 * (pos[:, None] == neg[None, :]).sum()) / (pos.size * neg.size)
    assert auc == pytest.approx(mw)
    assert lo < auc < hi


def test_delong_paired_is_antisymmetric():
    rng = np.random.default_rng(5)
    y = rng.random(500) < 0.4
    a = rng.normal(size=500) + 1.5 * y
    b = rng.normal(size=500) + 0.2 * y
    auc_a, auc_b, p_a, p_b = curves.delong_paired(y, a, b)
    assert auc_a > auc_b
    assert p_a < 0.01 and p_b > 0.99
    assert curves.delong_paired(y, b, a)[2] == pytest.approx(p_b)


def test_auprc_perfect_and_random():
    y = np.array([0, 0, 1, 1], dtype=bool)
    assert curves.auprc_value(y, np.array([0.1, 0.2, 0.8, 0.9])) == pytest.approx(1.0)
    rng = np.random.default_rng(6)
    y = rng.random(20_000) < 0.1
    assert curves.auprc_value(y, rng.normal(size=y.size)) == pytest.approx(0.1, abs=0.02)


def _pauc_loop(y, s, x):
    r = curves.RankedLabels(y, s)
    tp, fp, P, N = r.curve()
    tpr, fpr = np.r_[0.0, tp / P], np.r_[0.0, fp / N]
    raw = 0.0
    for i in range(1, fpr.size):
        f0, f1, t0, t1 = fpr[i - 1], fpr[i], tpr[i - 1], tpr[i]
        if f0 >= x:
            break
        if f1 > x:
            t1, f1 = t0 + (t1 - t0) * (x - f0) / (f1 - f0), x
        raw += (f1 - f0) * (t0 + t1) / 2
    return 0.5 * (1 + (raw - x * x / 2) / (x - x * x / 2))


def test_pauc_vectorised_matches_trapezoid_loop():
    rng = np.random.default_rng(7)
    y = rng.random(3000) < 0.3
    s = np.round(rng.normal(size=y.size) + y, 1)
    for x in (0.01, 0.05, 0.2):
        assert curves.pauc_value(y, s, x) == pytest.approx(_pauc_loop(y, s, x))


def test_binary_spearman_from_curve_matches_scipy():
    from scipy.stats import spearmanr

    rng = np.random.default_rng(8)
    y = rng.random(2000) < 0.2
    s = np.round(rng.normal(size=y.size) + y, 1)
    r = curves.RankedLabels(y, s)
    assert curves._spearman_from_curve(*r.curve()) == pytest.approx(spearmanr(y, s).statistic)
    idx = rng.integers(0, y.size, y.size)
    assert curves._spearman_from_curve(*r.curve_idx(idx)) == pytest.approx(spearmanr(y[idx], s[idx]).statistic)


def test_index_bootstrap_equals_weight_bootstrap():
    rng = np.random.default_rng(9)
    y = rng.random(1000) < 0.3
    s = np.round(rng.normal(size=y.size), 1)
    r = curves.RankedLabels(y, s)
    for w, idx in zip(curves._boot_weights(y.size, 5, 1), curves._boot_indices(y.size, 5, 1)):
        for a, b in zip(r.curve(w), r.curve_idx(idx)):
            np.testing.assert_allclose(a, b)


def test_analytic_gate_rules():
    assert curves.analytic_ok("auprc", 100, 5000) and not curves.analytic_ok("auprc", 99, 5000)
    assert curves.analytic_ok("pauc", 10, 1000, 0.05) and not curves.analytic_ok("pauc", 10, 999, 0.05)
    assert not curves.analytic_ok("spearman", 10_000, 10_000)


@pytest.mark.parametrize("which", ["auprc", "pauc"])
def test_analytic_ci_matches_bootstrap(which):
    rng = np.random.default_rng(10)
    y = rng.random(20_000) < 0.25
    s = rng.normal(size=y.size) + 0.8 * y
    v, lo, hi = curves.curve_metric_ci(y, s, which, 0.05, n_boot=1000)
    vb, lob, hib = curves.curve_metric_ci(y, s, which, 0.05, n_boot=1000, analytic=False)
    assert v == vb
    assert (hi - lo) == pytest.approx(hib - lob, rel=0.15)


@pytest.mark.parametrize("which", ["auprc", "pauc"])
def test_paired_analytic_matches_bootstrap(which):
    rng = np.random.default_rng(11)
    y = rng.random(20_000) < 0.25
    z = rng.normal(size=y.size)
    a = z + 0.80 * y + 0.5 * rng.normal(size=y.size)
    b = z + 0.75 * y + 0.5 * rng.normal(size=y.size)
    va, vb, pa, pb = curves.paired_curve_test(y, a, b, which)
    _, _, qa, qb = curves.paired_curve_test(y, a, b, which, n_boot=1000, analytic=False)
    assert pa + pb == pytest.approx(1.0)
    assert (pa < pb) == (va > vb) == (qa < qb)
    assert min(pa, pb) == pytest.approx(min(qa, qb), abs=0.03)
    assert curves.paired_curve_test(y, b, a, which)[2] == pytest.approx(pb)


def test_small_sets_fall_back_to_bootstrap():
    rng = np.random.default_rng(12)
    y = rng.random(300) < 0.2
    a, b = rng.normal(size=300) + y, rng.normal(size=300)
    boot = curves.paired_curve_test(y, a, b, "auprc", n_boot=200, seed=3, analytic=False)
    assert curves.paired_curve_test(y, a, b, "auprc", n_boot=200, seed=3) == boot
    k = 201
    assert all(abs(p * k - round(p * k)) < 1e-9 for p in boot[2:])


# ------------------------------------------------------------------ metric specs
def test_parse_metrics():
    m = parse_metric("enrichment@0.99")
    assert m.name == "enrichment" and m.param == 0.99 and m.kind == "binary"
    assert parse_metric("enrichment").param == 0.95
    assert [x.key for x in parse_metrics("auroc,depletion_wg@0.9")] == ["auroc", "depletion_wg@0.9"]
    with pytest.raises(ValueError):
        parse_metric("nonsense")
