"""Extended Data Fig. 9 of manuscript v3 (features used alone): panel a is panel c of the v2.3 layout, panel b is
new (DDD versus SCHEMA, results/MODEL/ed9_features from feature_alone_cohorts.py, run on a VM).

The tables of the model's former figure (figures/MODEL/v23/_work/ed9/data) and the R helpers are copied into
figures/MODEL/v23/_work/ed9_features; the former render is kept as figures/MODEL/v23/ed9_with_year.png.

Usage: python draw_ed9_features.py MODEL
"""

import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def main(model: str):
    v23 = ROOT / "figures" / model / "v23"
    old, work = v23 / "_work/ed9", v23 / "_work/ed9_features"
    if work.exists():
        shutil.rmtree(work)
    shutil.copytree(old / "data", work / "data")
    for f in ("methods_meta.R",):
        shutil.copy(old / f, work / f)
    shutil.copy(HERE / "ed9_features.R", work / "ed9_features.R")
    shutil.copy(ROOT / "results" / model / "ed9_features/feature_alone_enrichment.tsv", work / "data")
    with (work / "ed9_features.log").open("w") as log:
        r = subprocess.run(["Rscript", "ed9_features.R"], cwd=work, stdout=log, stderr=subprocess.STDOUT)
    print((work / "ed9_features.log").read_text()[-2500:])
    r.check_returncode()
    for ext in ("png", "pdf"):
        keep = v23 / f"ed9_with_year.{ext}"
        if not keep.exists():
            shutil.copy(v23 / f"ed9.{ext}", keep)
        shutil.copy(work / f"figure.{ext}", v23 / f"ed9.{ext}")
    print("wrote", v23 / "ed9.png")


if __name__ == "__main__":
    main(sys.argv[1])
