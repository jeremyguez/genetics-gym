"""Depletion of observed variation in a method's top-q set, and within-gene ranks.

Depletion of a selected set T: ``D = 1 - (O_T / E_T) / rho`` where ``rho`` is the
observed / expected ratio of the whole evaluated universe. D = 0 matches the
missense background, D = 1 is complete depletion. The relative observed / expected
``(O_T / E_T) / rho = 1 - D`` reads the same counts as an excess (``oe`` metrics,
e.g. de novo variants in cases against their mutation-rate expectation).

The top-q set uses fractional inclusion of the tie group that straddles the
budget, so every method selects exactly a fraction q (of the genome, or of
each gene) whatever its tie structure.
"""

from __future__ import annotations

import math

import numpy as np

from geneticsgym.metrics.kernels import gene_lexsort


def _tie_groups(key_sorted: np.ndarray, s_sorted: np.ndarray) -> np.ndarray:
    """Start flag of each (key, score) run in arrays sorted by key then score."""
    start = np.ones(s_sorted.size, dtype=bool)
    if s_sorted.size > 1:
        start[1:] = (key_sorted[1:] != key_sorted[:-1]) | (s_sorted[1:] != s_sorted[:-1])
    return start


CHUNK_ROWS = 4_000_000
WITHIN_GENE = ("depletion_wg", "oe_wg")
RELATIVE_OE = ("oe", "oe_wg")


def as_metric(name: str, d: float, lo: float, hi: float) -> tuple[float, float, float]:
    """A depletion and its CI expressed as metric ``name``: unchanged, or as relative O/E (1 - D)."""
    return (1.0 - d, 1.0 - hi, 1.0 - lo) if name in RELATIVE_OE else (d, lo, hi)


def paired_as_metric(name: str, da: float, db: float, pa: float, pb: float) -> tuple[float, float, float, float]:
    """``depletion_paired`` output for metric ``name``: a relative O/E wins where its depletion is lower."""
    return (1.0 - da, 1.0 - db, pb, pa) if name in RELATIVE_OE else (da, db, pa, pb)


def topq_weights(score: np.ndarray, q: float, gene: np.ndarray | None = None) -> np.ndarray:
    """Selection weight in [0, 1] of each row for the set above the q-quantile (top ``1 - q``).

    ``gene`` = None selects genome-wide; otherwise within each gene. Rows with a
    NaN score get weight 0 and do not count in the budget. The tie group that
    straddles the budget gets a shared fractional weight, so the weights add up
    to exactly ``(1 - q) * n`` (per gene with ``gene``).
    """
    s = np.asarray(score)
    w = np.zeros(s.size, dtype=np.float64)
    frac = 1.0 - q
    if gene is None:
        ok = np.isfinite(s)
        v = s[ok]
        budget = frac * v.size
        if v.size == 0 or budget <= 0:
            return w
        rank = min(v.size - 1, max(0, v.size - int(math.ceil(budget))))
        c = np.partition(v, rank)[rank]
        del v
        above = s > c
        tie = s == c
        n_above = int(np.count_nonzero(above))
        w_tie = min(1.0, max(0.0, (budget - n_above) / max(1, int(np.count_nonzero(tie)))))
        w[above] = 1.0
        w[tie] = w_tie
        return w
    for rows in _gene_chunks(np.asarray(gene), s.size):
        sub = s if rows is None else s[rows]
        g = np.asarray(gene) if rows is None else np.asarray(gene)[rows]
        part = _topq_within(sub, g, frac)
        if rows is None:
            w = part
        else:
            w[rows] = part
    return w


def _gene_chunks(gene: np.ndarray, n: int):
    """Row index sets covering whole genes, about ``CHUNK_ROWS`` rows each (None = everything at once)."""
    if n <= CHUNK_ROWS:
        yield None
        return
    valid = gene >= 0
    counts = np.bincount(gene[valid])
    cum = np.cumsum(counts)
    n_chunks = max(1, int(math.ceil(cum[-1] / CHUNK_ROWS))) if cum.size else 1
    bounds = np.searchsorted(cum, np.linspace(0, cum[-1], n_chunks + 1)[1:-1]) if cum.size else []
    edges = [0] + [int(b) + 1 for b in bounds] + [counts.size]
    for a, b in zip(edges[:-1], edges[1:]):
        if b > a:
            yield np.flatnonzero(valid & (gene >= a) & (gene < b))


def _topq_within(s: np.ndarray, gene: np.ndarray, frac: float) -> np.ndarray:
    w = np.zeros(s.size, dtype=np.float64)
    ok = np.flatnonzero(np.isfinite(s) & (gene >= 0))
    if ok.size == 0:
        return w
    g = gene[ok].astype(np.int64)
    neg = -s[ok].astype(np.float64)
    order = gene_lexsort(neg, g)
    gs, ss = g[order], neg[order]
    del g, neg
    gstart = np.ones(gs.size, dtype=bool)
    gstart[1:] = gs[1:] != gs[:-1]
    gidx = np.cumsum(gstart) - 1
    gfirst = np.flatnonzero(gstart)
    gcount = np.diff(np.append(gfirst, gs.size))
    tstart = _tie_groups(gs, ss)
    del ss
    tidx = np.cumsum(tstart) - 1
    tfirst = np.flatnonzero(tstart)
    tsize = np.diff(np.append(tfirst, gs.size))
    seen = (tfirst - gfirst[gidx[tfirst]])[tidx]
    budget = frac * gcount[gidx]
    w[ok[order]] = np.clip((budget - seen) / tsize[tidx], 0.0, 1.0)
    return w


def within_gene_percentile(score: np.ndarray, gene: np.ndarray, ties: str = "max") -> np.ndarray:
    """Within-gene rank / n_gene. ``ties="max"``: empirical CDF ``#(scores <= s) / n_gene`` (scores);
    ``ties="average"``: midrank, which keeps discrete features (e.g. BLOSUM62) centred within the gene."""
    if ties not in ("max", "average"):
        raise ValueError(f"ties must be 'max' or 'average', not {ties!r}")
    s = np.asarray(score)
    gene = np.asarray(gene)
    if s.size > CHUNK_ROWS:
        out = np.full(s.size, np.nan)
        for rows in _gene_chunks(gene, s.size):
            out[rows] = _wpct(s[rows], gene[rows], ties)
        return out
    return _wpct(s, gene, ties)


def _wpct(score: np.ndarray, gene: np.ndarray, ties: str = "max") -> np.ndarray:
    s = np.asarray(score, dtype=np.float64)
    out = np.full(s.size, np.nan)
    ok = np.flatnonzero(np.isfinite(s) & (np.asarray(gene) >= 0))
    if ok.size == 0:
        return out
    g = np.asarray(gene)[ok].astype(np.int64)
    order = gene_lexsort(s[ok], g)
    gs, ss = g[order], s[ok][order]
    gstart = np.ones(gs.size, dtype=bool)
    gstart[1:] = gs[1:] != gs[:-1]
    gidx = np.cumsum(gstart) - 1
    gfirst = np.flatnonzero(gstart)
    gcount = np.diff(np.append(gfirst, gs.size))
    tend = np.ones(gs.size, dtype=bool)
    tend[:-1] = (gs[1:] != gs[:-1]) | (ss[1:] != ss[:-1])
    last = np.flatnonzero(tend)
    tid = np.cumsum(np.concatenate(([True], tend[:-1]))) - 1
    rank = (last[tid] - gfirst[gidx] + 1).astype(np.float64)
    if ties == "average":
        first = np.flatnonzero(np.concatenate(([True], tend[:-1])))
        rank = (rank + first[tid] - gfirst[gidx] + 1) / 2
    out[ok[order]] = rank / gcount[gidx]
    return out


# Stored within-gene percentiles are float32: 19/20 reads back as 0.94999999. Genuine percentiles of one gene
# are at least 1/n_gene (> 2e-5) apart, so this tolerance restores ">= q" exactly.
PCT_TOL = 1e-6


def in_top_percentile(pct: np.ndarray, q: float) -> np.ndarray:
    """Rows whose within-gene percentile is at least q (NaN: False)."""
    return pct >= q - PCT_TOL


def gene_mean(score: np.ndarray, gene: np.ndarray) -> np.ndarray:
    """Per-row mean score of the row's gene (over the rows where the score is finite)."""
    s = np.asarray(score, dtype=np.float64)
    g = np.asarray(gene).astype(np.int64)
    ok = np.isfinite(s) & (g >= 0)
    ng = int(g.max()) + 1 if g.size else 0
    sums = np.bincount(g[ok], weights=s[ok], minlength=ng)
    cnts = np.bincount(g[ok], minlength=ng)
    means = np.divide(sums, cnts, out=np.full(ng, np.nan), where=cnts > 0)
    out = np.full(s.size, np.nan)
    valid = g >= 0
    out[valid] = means[g[valid]]
    return out


def depletion(w: np.ndarray, obs: np.ndarray, exp: np.ndarray, rho: float) -> float:
    o = float(np.dot(w, obs))
    e = float(np.dot(w, exp))
    if e <= 0 or rho <= 0:
        return math.nan
    return 1.0 - (o / e) / rho


def depletion_paired(wa: np.ndarray, wb: np.ndarray, obs: np.ndarray, exp: np.ndarray, rho: float,
                     gene: np.ndarray, rho_b: float | None = None) -> tuple[float, float, float, float]:
    """(D_a, D_b, p_a_wins, p_b_wins): one-sided test on D_a - D_b, delta method clustered on genes.
    ``rho_b``: background of method b when it differs from a's (each method on its own rows)."""
    from scipy.stats import norm

    oa, ea = float(np.dot(wa, obs)), float(np.dot(wa, exp))
    ob, eb = float(np.dot(wb, obs)), float(np.dot(wb, exp))
    if min(ea, eb, oa, ob) <= 0:
        return math.nan, math.nan, math.nan, math.nan
    rho_b = rho if rho_b is None else rho_b
    da = 1.0 - (oa / ea) / rho
    db = 1.0 - (ob / eb) / rho_b
    g = np.asarray(gene).astype(np.int64)
    ok = ((wa > 0) | (wb > 0)) & (g >= 0)
    infl = (wa * (obs - exp * oa / ea) / ea - wb * (obs - exp * ob / eb) / eb * (rho / rho_b))[ok] / rho
    r = np.bincount(g[ok], weights=infl)
    se = math.sqrt(float((r * r).sum()))
    if se <= 0:
        return da, db, math.nan, math.nan
    z = (da - db) / se
    return da, db, float(norm.sf(z)), float(norm.cdf(z))


def partition_depletion(w: np.ndarray, in_g: np.ndarray, in_w: np.ndarray, obs: np.ndarray, exp: np.ndarray,
                        rho: float) -> dict[str, float]:
    """Exact additive split D = sum_c (E_c / E_T) * D_c over the four (between, within) cells."""
    e_t = float(np.dot(w, exp))
    out = {"total": depletion(w, obs, exp, rho)}
    cells = {"both": in_g & in_w, "gene_only": in_g & ~in_w, "within_only": ~in_g & in_w,
             "neither": ~in_g & ~in_w}
    for name, mask in cells.items():
        wc = w * mask
        e_c = float(np.dot(wc, exp))
        o_c = float(np.dot(wc, obs))
        out[name] = 0.0 if e_c <= 0 else (e_c / e_t) * (1.0 - (o_c / e_c) / rho)
        out[f"share_{name}"] = e_c / e_t if e_t > 0 else math.nan
    return out


def depletion_ci(w: np.ndarray, obs: np.ndarray, exp: np.ndarray, rho: float,
                 gene: np.ndarray | None = None) -> tuple[float, float, float]:
    """Depletion with a delta-method 95% CI treating observed counts as Poisson.

    With ``gene`` given, the variance is clustered on genes, which accounts for
    the correlation of variants within a gene.
    """
    o = float(np.dot(w, obs))
    e = float(np.dot(w, exp))
    if e <= 0 or o <= 0:
        return depletion(w, obs, exp, rho), math.nan, math.nan
    d = 1.0 - (o / e) / rho
    if gene is None:
        var_o = float(np.dot(w * w, obs))
    else:
        g = np.asarray(gene).astype(np.int64)
        ok = (w > 0) & (g >= 0)
        r = np.bincount(g[ok], weights=(w * (obs - exp * o / e))[ok])
        var_o = float((r * r).sum())
    se = math.sqrt(var_o) / e / rho
    return d, d - 1.959963984540054 * se, d + 1.959963984540054 * se
