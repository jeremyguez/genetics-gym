"""Supplementary Note 5.5: depletion of the top 5% under the sample-level (gnomad) and site-level (gnomad_v1)
definitions of the held-out gnomAD benchmark, inner merge, for the 18 methods and for the 17 without REVEL (the
latter reproduces the previous version of the note).

Usage: GGYM_DATA=<root> python note5_sites.py OUT_DIR
"""

import sys
from pathlib import Path

import geneticsgym as gg

OUT = Path(sys.argv[1])
for name, methods in {"m18": "all", "m17": "all,-REVEL"}.items():
    if (OUT / name / "results.tsv").exists():
        continue
    gg.bench(methods, datasets=["gnomad", "gnomad_v1"], metrics=["depletion@0.95", "depletion_wg@0.95"],
             merge="inner", vs="none", out=OUT / name, figures=False)
