#!/usr/bin/env python
"""Likelihood ratios of the calibrated evidence intervals with a population benign reference.

As in Supplementary Note 4.8: for the intervals of the 2026 calibration (results/thresholds.tsv), the
likelihood ratio LR = P(interval | P/LP) / P(interval | benign) is computed with ClinVar B/LB as the
benign set, and with the gnomAD-observed reference variants of the same genes treated as unlabelled
with a pathogenic fraction pi (4.41%; 2% and 10% as bounds):
    P(interval | benign_pop) = (P(interval | U) - pi * P(interval | P/LP)) / (1 - pi).
Same labelled and reference sets as calibrate.py (ClinVar 2026-09-23).

Usage: population_check.py SCORES_PARQUET LABELS_PARQUET RESULTS_DIR
"""
import sys
from pathlib import Path

import numpy as np
import polars as pl

from calibrate import K, LEVELS, LR, evidence, label
from geneticsgym.methods.registry import read_sidecar

PIS = (0.02, 0.0441, 0.10)

scores, labels, res = sys.argv[1], sys.argv[2], Path(sys.argv[3])
lab = pl.read_parquet(labels).with_columns(pl.col('pos').cast(pl.Int64))
sign = -1 if read_sidecar(scores).get('direction') == 'lower' else 1  # as calibrate.py
sc = (pl.scan_parquet(scores).select(K + ['ensg', 'score'])
      .with_columns(pl.col('pos').cast(pl.Int64), pl.col('score') * sign)
      .join(lab.lazy().select(K), on=K, how='semi').collect())
genes_of = sc.select(K + ['ensg']).unique()
d = lab.join(sc.group_by(K).agg(pl.col('score').max().alias('CHIVES')), on=K, how='inner')
x = d.with_columns(y=label('now')).filter(~(pl.col('af_now') >= 0.01).fill_null(False))
genes = genes_of.join(x.filter(pl.col('y') == 1).select(K), on=K, how='semi')['ensg'].unique()
x = x.join(genes_of.filter(pl.col('ensg').is_in(genes.implode())).select(K).unique(), on=K, how='semi')
labelled, ref = x.filter(pl.col('y').is_not_null()), x.filter(pl.col('ctrl_gnomad') & pl.col('cls_now').is_null())

th_all = pl.read_csv(res / 'thresholds.tsv', separator='\t', schema_overrides={'release': pl.String})
rows = []
for method in ('CHIVES', 'REVEL'):
    t = th_all.filter((pl.col('method') == method) & (pl.col('release') == 'now'))
    th = {(r['side'], r['level']): (r['threshold'] if r['threshold'] is not None else np.nan)
          for r in t.iter_rows(named=True)}
    m = labelled.filter(pl.col(method).is_not_null())
    s, y = m[method].to_numpy().astype(float), m['y'].to_numpy()
    u = ref.filter(pl.col(method).is_not_null())[method].to_numpy().astype(float)
    lvl, lvl_u = evidence(s, th), evidence(u, th)
    for i in range(-4, 5):
        p_plp, p_blb, p_u = (lvl[y == 1] == i).mean(), (lvl[y == 0] == i).mean(), (lvl_u == i).mean()
        if p_plp + p_blb == 0:
            continue
        row = {'method': method, 'side': 'PP3' if i > 0 else 'BP4' if i < 0 else 'none',
               'level': LEVELS[abs(i) - 1] if i else 'none',
               'target_LR': LR[LEVELS[i - 1]] if i > 0 else 1 / LR[LEVELS[-i - 1]] if i < 0 else None,
               'LR_clinvar_BLB': p_plp / p_blb if p_blb > 0 else np.inf}
        for pi in PIS:
            p_ben = (p_u - pi * p_plp) / (1 - pi)
            row[f'LR_population_pi{pi:g}'] = p_plp / p_ben if p_ben > 0 else np.inf
        rows.append(row)
out = pl.DataFrame(rows)
out.write_csv(res / 'population_check.tsv', separator='\t', float_precision=4)
with pl.Config(tbl_rows=40, tbl_width_chars=200, float_precision=3):
    print(out)
