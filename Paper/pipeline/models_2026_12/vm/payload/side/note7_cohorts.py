"""Supplementary Note 7.5: CHIVES (featmodel_vsm of `ggym paper`) and the published methods on the six de novo and
case-control cohorts, balanced ClinVar and gnomAD, on the rows scored by all of them (inner merge, as Fig. 5), at
the top 5% and 10%.

Usage: GGYM_DATA=<root> python note7_cohorts.py PAPER_ROOT OUT_DIR   (PAPER_ROOT = OUT/current)
"""

import sys
from pathlib import Path

import geneticsgym as gg

paper, out = Path(sys.argv[1]), Path(sys.argv[2])
chives = f"CHIVES={paper / 'fig5' / 'featmodel_vsm' / 'featmodel_vsm_scores.parquet'}:score"
gg.bench([chives], datasets=["dd", "chd", "asd", "schema", "epi25", "asc", "clinvar_balanced", "gnomad"], vs="all",
         merge="inner", out=out, figures=False,
         metrics=["enrichment@0.95", "enrichment@0.9", "enrichment_wg@0.95", "enrichment_wg@0.9", "depletion@0.95",
                  "depletion_wg@0.95"])
