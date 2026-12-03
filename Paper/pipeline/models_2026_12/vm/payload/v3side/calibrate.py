#!/usr/bin/env python
"""ClinGen PP3/BP4 calibration of the Fig. 5 CHIVES "Both" score, after Pejaver et al. 2022.

Labelled set at a given ClinVar release: missense variants of the CHIVES universe, P/LP vs B/LB, >= 1
review star, allele frequency < 1% (as reported with the release), in genes with >= 1 missense P/LP.
Reference set: gnomAD v4 observed missense controls of the note-18 cohort in the same genes and absent
from that release.  Unlike Pejaver, the tools' training variants are not removed.  Prior probability of
pathogenicity 4.41%.  At each point t of a score grid the local posterior is computed from the
labelled variants in [t - e, t + e], e being the narrowest half-width holding >= 100 labelled variants
and >= 3% of the reference variants; the P/LP vs B/LB counts are reweighted to the prior.  1000
bootstraps of the labelled variants (half-widths kept fixed) give one-sided 95% bounds.  Evidence
levels use LR_k = 1124^(1/8, 1/4, 1/2, 1) (Supporting, Moderate, Strong, Very Strong): the PP3
threshold is the lowest score above which the lower bound stays at or above the posterior implied by
LR_k; the BP4 threshold is the highest score below which the upper bound stays at or below the
posterior implied by 1/LR_k.  CHIVES and REVEL scores are the max over genes.

Runs: CHIVES and REVEL on the 2019-12-31 (Pejaver's period; REVEL compared with its published
thresholds), 2024-01-07 and 2026-09-23 releases.  Validation (Pejaver's two checks): thresholds from
the 2024-01-07 release; likelihood ratio of each evidence interval on the variants first seen in
ClinVar after it (2026-09-23 labels), and fraction of reference variants in each interval.

Usage: calibrate.py SCORES_PARQUET LABELS_PARQUET OUT_DIR [--boot 1000]
"""
from __future__ import annotations

import argparse
import time
from pathlib import Path

import numpy as np
import polars as pl
from geneticsgym.methods.registry import read_sidecar

K = ['chrom', 'pos', 'ref', 'alt']
PRIOR = 0.0441
LEVELS = ['Supporting', 'Moderate', 'Strong', 'Very Strong']
LR = {lv: 1124 ** e for lv, e in zip(LEVELS, (1 / 8, 1 / 4, 1 / 2, 1))}
MIN_LABELLED = 100
REF_FRACTION = 0.03
N_GRID = 1000
REVEL_PUBLISHED = {('PP3', 'Supporting'): 0.644, ('PP3', 'Moderate'): 0.773, ('PP3', 'Strong'): 0.932,
                   ('PP3', 'Very Strong'): None, ('BP4', 'Supporting'): 0.290, ('BP4', 'Moderate'): 0.183,
                   ('BP4', 'Strong'): 0.016, ('BP4', 'Very Strong'): 0.003}
PLP, BLB = ['P', 'LP', 'P/LP'], ['B', 'LB', 'B/LB']

t0 = time.time()
log = lambda *a: print(f'[{time.time() - t0:7.1f}s]', *a, flush=True)


def posterior_of_lr(lr: float) -> float:
    o = lr * PRIOR / (1 - PRIOR)
    return o / (1 + o)


def label(rel: str) -> pl.Expr:
    c, s = pl.col(f'cls_{rel}'), pl.col(f'stars_{rel}')
    return (pl.when((s >= 1) & c.is_in(PLP)).then(1).when((s >= 1) & c.is_in(BLB)).then(0)
            .otherwise(None).cast(pl.Int8))


def half_widths(sorted_s: np.ndarray, grid: np.ndarray, k: int) -> np.ndarray:
    """Smallest e with at least k values of sorted_s in [t - e, t + e], for every t in grid (bisection)."""
    lo = np.zeros_like(grid)
    hi = np.full_like(grid, sorted_s[-1] - sorted_s[0] + 1.0)
    for _ in range(60):
        mid = (lo + hi) / 2
        n = np.searchsorted(sorted_s, grid + mid, 'right') - np.searchsorted(sorted_s, grid - mid, 'left')
        ok = n >= k
        hi = np.where(ok, mid, hi)
        lo = np.where(ok, lo, mid)
    return hi


def local_posterior(s: np.ndarray, y: np.ndarray, ref: np.ndarray, n_boot: int, seed: int) -> pl.DataFrame:
    o = np.argsort(s, kind='stable')
    s, y = s[o], y[o].astype(np.int64)
    ref = np.sort(ref)
    grid = np.unique(np.quantile(s, np.linspace(0, 1, N_GRID)))
    e = np.maximum(half_widths(s, grid, MIN_LABELLED), half_widths(ref, grid, int(np.ceil(REF_FRACTION * len(ref)))))
    lo = np.searchsorted(s, grid - e, 'left')
    hi = np.searchsorted(s, grid + e, 'right')
    c = (1 - PRIOR) / PRIOR

    def post(w: np.ndarray) -> np.ndarray:
        cp = np.concatenate([[0], np.cumsum(w * y)])
        cb = np.concatenate([[0], np.cumsum(w * (1 - y))])
        n_p, n_b = cp[hi] - cp[lo], cb[hi] - cb[lo]
        with np.errstate(invalid='ignore', divide='ignore'):
            return n_p / (n_p + n_b * c * cp[-1] / cb[-1])

    point = post(np.ones(len(s), dtype=np.int64))
    rng = np.random.default_rng(seed)
    boots = np.empty((n_boot, len(grid)))
    for b in range(n_boot):
        boots[b] = post(np.bincount(rng.integers(0, len(s), len(s)), minlength=len(s)))
    return pl.DataFrame({'t': grid, 'half_width': e, 'n_window': hi - lo, 'posterior': point,
                         'lower': np.nanpercentile(boots, 5, axis=0), 'upper': np.nanpercentile(boots, 95, axis=0)})


def thresholds(curve: pl.DataFrame) -> dict:
    t, lower, upper = curve['t'].to_numpy(), curve['lower'].to_numpy(), curve['upper'].to_numpy()
    out = {}
    for lv in LEVELS:
        ok = lower >= posterior_of_lr(LR[lv])
        bad = np.flatnonzero(~ok)
        out[('PP3', lv)] = (np.nan if not ok[-1] else t[bad[-1] + 1] if len(bad) else t[0])
        ok = upper <= posterior_of_lr(1 / LR[lv])
        bad = np.flatnonzero(~ok)
        out[('BP4', lv)] = (np.nan if not ok[0] else t[bad[0] - 1] if len(bad) else t[-1])
    return out


def evidence(s: np.ndarray, th: dict) -> np.ndarray:
    """Signed evidence level per variant: +1..+4 PP3 Supporting..Very Strong, -1..-4 BP4, 0 none."""
    lvl = np.zeros(len(s), dtype=np.int8)
    for i, lv in enumerate(LEVELS, 1):
        if np.isfinite(th[('PP3', lv)]):
            lvl[s >= th[('PP3', lv)]] = i
    for i, lv in enumerate(LEVELS, 1):
        if np.isfinite(th[('BP4', lv)]):
            lvl[s <= th[('BP4', lv)]] = -i
    return lvl


def auroc(s: np.ndarray, y: np.ndarray) -> float:
    r = pl.Series(s).rank('average').to_numpy()
    n1, n0 = y.sum(), (1 - y).sum()
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument('scores')
    ap.add_argument('labels')
    ap.add_argument('out')
    ap.add_argument('--boot', type=int, default=1000)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    lab = pl.read_parquet(a.labels).with_columns(pl.col('pos').cast(pl.Int64))
    sign = -1 if read_sidecar(a.scores).get('direction') == 'lower' else 1
    sc = (pl.scan_parquet(a.scores).select(K + ['ensg', 'score'])
          .with_columns(pl.col('pos').cast(pl.Int64), pl.col('score') * sign)
          .join(lab.lazy().select(K), on=K, how='semi').collect())
    genes_of = sc.select(K + ['ensg']).unique()
    d = lab.join(sc.group_by(K).agg(pl.col('score').max().alias('CHIVES')), on=K, how='inner')
    log(f'{d.height:,} variants of the labels table scored by CHIVES')

    def cohort(rel: str) -> tuple[pl.DataFrame, pl.DataFrame]:
        x = d.with_columns(y=label(rel)).filter(~(pl.col(f'af_{rel}') >= 0.01).fill_null(False))
        genes = genes_of.join(x.filter(pl.col('y') == 1).select(K), on=K, how='semi')['ensg'].unique()
        x = x.join(genes_of.filter(pl.col('ensg').is_in(genes.implode())).select(K).unique(), on=K, how='semi')
        return (x.filter(pl.col('y').is_not_null()),
                x.filter(pl.col('ctrl_gnomad') & pl.col(f'cls_{rel}').is_null()))

    cohorts = {rel: cohort(rel) for rel in ('20191231', '20240107', 'now')}
    curves, rows, val = [], [], []
    ths = {}
    for method in ('CHIVES', 'REVEL'):
        for rel, (x, r) in cohorts.items():
            x = x.filter(pl.col(method).is_not_null())
            s, y = x[method].to_numpy().astype(float), x['y'].to_numpy().astype(np.int64)
            ref = r.filter(pl.col(method).is_not_null())[method].to_numpy().astype(float)
            log(f'{method} {rel}: {y.sum():,} P/LP, {(1 - y).sum():,} B/LB, {len(ref):,} gnomAD reference, '
                f'AUROC {auroc(s, y):.3f}')
            cv = local_posterior(s, y, ref, a.boot, seed=1)
            curves.append(cv.with_columns(method=pl.lit(method), release=pl.lit(rel)))
            th = ths[(method, rel)] = thresholds(cv)
            lvl, lvl_ref = evidence(s, th), evidence(ref, th)
            for (side, lv), t in th.items():
                i = LEVELS.index(lv) + 1
                hit = lvl >= i if side == 'PP3' else lvl <= -i
                hit_ref = lvl_ref >= i if side == 'PP3' else lvl_ref <= -i
                rows.append({'method': method, 'release': rel, 'side': side, 'level': lv, 'threshold': t,
                             'published_REVEL': REVEL_PUBLISHED[(side, lv)] if method == 'REVEL' else None,
                             'target_LR': LR[lv] if side == 'PP3' else 1 / LR[lv],
                             'frac_PLP_reached': hit[y == 1].mean(), 'frac_BLB_reached': hit[y == 0].mean(),
                             'frac_gnomAD_reached': hit_ref.mean(),
                             'n_PLP': int(y.sum()), 'n_BLB': int((1 - y).sum()), 'n_gnomAD': len(ref)})

        # Validation: 2024 thresholds on variants first seen in ClinVar after the 2024-01-07 release.
        x, r = cohorts['now']
        x = x.filter((pl.col('first_release') == '20260923') & pl.col(method).is_not_null())
        s, y = x[method].to_numpy().astype(float), x['y'].to_numpy().astype(np.int64)
        ref = r.filter(pl.col(method).is_not_null())[method].to_numpy().astype(float)
        lvl, lvl_ref = evidence(s, ths[(method, '20240107')]), evidence(ref, ths[(method, '20240107')])
        rng = np.random.default_rng(2)
        boot_idx = [rng.integers(0, len(s), len(s)) for _ in range(a.boot)]
        log(f'{method} validation: {y.sum():,} P/LP, {(1 - y).sum():,} B/LB new since 2024')
        for i in range(-4, 5):
            def lr(idx):
                yy, ll = y[idx], lvl[idx]
                a1, a0 = ((ll == i) & (yy == 1)).sum(), ((ll == i) & (yy == 0)).sum()
                if a1 + a0 == 0:
                    return np.nan
                return (a1 / yy.sum()) / (a0 / (1 - yy).sum()) if a0 > 0 else np.inf
            b = np.array([lr(idx) for idx in boot_idx])
            side = 'PP3' if i > 0 else 'BP4' if i < 0 else 'none'
            target = LR[LEVELS[i - 1]] if i > 0 else 1 / LR[LEVELS[-i - 1]] if i < 0 else None
            val.append({'method': method, 'side': side, 'level': LEVELS[abs(i) - 1] if i else 'none',
                        'n_PLP': int(((lvl == i) & (y == 1)).sum()), 'n_BLB': int(((lvl == i) & (y == 0)).sum()),
                        'LR': lr(np.arange(len(s))), 'LR_lo95': np.nanpercentile(b, 2.5) if np.isfinite(b).any() else np.nan,
                        'LR_hi95': np.nanpercentile(b, 97.5) if np.isfinite(b).any() else np.nan,
                        'target_LR': target, 'frac_gnomAD': (lvl_ref == i).mean()})

    pl.concat(curves).write_csv(out / 'posterior_curves.tsv', separator='\t')
    th = pl.DataFrame(rows)
    th.write_csv(out / 'thresholds.tsv', separator='\t', float_precision=4)
    v = pl.DataFrame(val).with_columns(
        meets=pl.when(pl.col('LR').is_nan()).then(None)
        .when(pl.col('side') == 'PP3').then(pl.col('LR') >= pl.col('target_LR'))
        .when(pl.col('side') == 'BP4').then(pl.col('LR') <= pl.col('target_LR')))
    v.write_csv(out / 'validation.tsv', separator='\t', float_precision=4)
    with pl.Config(tbl_rows=100, tbl_cols=20, tbl_width_chars=250, float_precision=4):
        print(th)
        print(v)
    log('done')


if __name__ == '__main__':
    main()
