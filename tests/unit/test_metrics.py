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


# ------------------------------------------------------------------ metric specs
def test_parse_metrics():
    m = parse_metric("enrichment@0.99")
    assert m.name == "enrichment" and m.param == 0.99 and m.kind == "binary"
    assert parse_metric("enrichment").param == 0.95
    assert [x.key for x in parse_metrics("auroc,depletion_wg@0.9")] == ["auroc", "depletion_wg@0.9"]
    with pytest.raises(ValueError):
        parse_metric("nonsense")
