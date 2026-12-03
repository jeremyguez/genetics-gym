"""note7_cohorts.py at the top 1%: CHIVES (featmodel_vsm of `ggym paper`) and the published methods on the six de
novo and case-control cohorts and balanced ClinVar, on the rows scored by all of them (inner merge).

Usage: GGYM_DATA=<root> python note7_q99.py PAPER_ROOT OUT_DIR   (PAPER_ROOT = OUT/current)
"""

import sys
from pathlib import Path

import geneticsgym as gg

paper, out = Path(sys.argv[1]), Path(sys.argv[2])
chives = f"CHIVES={paper / 'fig5' / 'featmodel_vsm' / 'featmodel_vsm_scores.parquet'}:score"
gg.bench([chives], datasets=["dd", "chd", "asd", "schema", "epi25", "asc", "clinvar_balanced"], vs="all",
         merge="inner", out=out, figures=False, metrics=["enrichment@0.99", "enrichment_wg@0.99"])
