"""gnomAD depletion of the leave-one-out models of lomo_all (Fig. 5e / Extended Data Fig. 10a) and of CHIVES at the
top 10%, 5% and 1%, within gene and genome-wide, on the rows scored by the 18 methods (inner merge), as
minimal_eval.py does at the top 5% only. Each score file is fetched from GCS, evaluated, then deleted.

Usage: GGYM_DATA=<root> GGYM_PAPER_METHODS=all python lomo_all_q.py OUT_TSV MODEL[=PATH] ...
  MODEL alone: lomo_all/MODEL/MODEL_scores.parquet, fetched from GCS when missing.
"""

import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import polars as pl

from geneticsgym import config, resources
from geneticsgym.analyses.population import load_universe
from geneticsgym.data.bundle import get_bundle
from geneticsgym.methods import registry as mreg
from geneticsgym.methods.aligned import load_universes, method_data
from geneticsgym.metrics.depletion import depletion, topq_weights
from geneticsgym.paper import paper_methods

HERE = Path(__file__).resolve().parent
GCS = "gs://genetics-gym-final/extra_methods/main_2026_11_af/loeuf_v2/redundancy/lomo_all"
QS = (0.9, 0.95, 0.99)


def main(out: Path, specs: list[str]) -> None:
    resources.configure()
    bundle = get_bundle(None)
    mds = [method_data(m, bundle) for m in mreg.resolve(paper_methods(), bundle)]
    arr = load_universes(mds)
    pool = np.logical_and.reduce([np.isfinite(a) for a in arr.values()])
    del arr
    uni = load_universe(bundle, "gnomad")
    rho = uni.rho(pool)
    print(f"{pool.sum():,} inner rows, rho {rho:.5f}", flush=True)
    rows = []
    for spec in specs:
        name, _, path = spec.partition("=")
        p = Path(path) if path else HERE / "lomo_all" / name / f"{name}_scores.parquet"
        fetched = False
        if not p.exists():
            p.parent.mkdir(parents=True, exist_ok=True)
            subprocess.run(["gcloud", "storage", "cp", f"{GCS}/{name}/{p.name}", str(p)], check=True,
                           capture_output=True)
            fetched = True
        md = method_data(mreg.resolve([f"{name}={p}:score"], bundle)[0], bundle)
        s = np.where(pool, md.universe(), np.nan)
        for q in QS:
            for level, gene in (("wg", uni.gene), ("gw", None)):
                d = depletion(topq_weights(s, q, gene), uni.obs, uni.exp, rho)
                rows.append({"model": name, "q": q, "level": level, "depletion": d})
        print(name, " ".join(f"{r['level']}@{r['q']}={r['depletion']:.4f}" for r in rows[-6:]), flush=True)
        if fetched:
            p.unlink()
            for c in (config.cache_root() / "methods").glob(f"{name}-*"):
                shutil.rmtree(c)
        pl.DataFrame(rows).write_csv(out, separator="\t")


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2:])
