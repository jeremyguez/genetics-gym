"""Leave one group out on the Fig. 5 benchmarks: for each group of GROUPS_JSON (the colour groups of the dendrogram,
or any sets of methods and residue features), CHIVES without the group's columns, trained as the Fig. 5 models and
tested against CHIVES as in minimal_eval.py (top 5%: gnomAD depletion genome-wide and within gene, DDD, CHD, SCHEMA,
balanced ClinVar).

Usage: GGYM_DATA=<bundle> GGYM_PAPER_METHODS=all python logo_eval.py GROUPS_JSON CURRENT_FIG5 OUT train K
       (model K of models.tsv; run them side by side), then ... OUT evaluate
"""

import json
import sys
from pathlib import Path

import polars as pl

from geneticsgym.chives.train import PRESETS
from geneticsgym.data.bundle import get_bundle
from geneticsgym.methods import registry as mreg
from geneticsgym.paper import paper_methods

from minimal_eval import evaluate, train


def models(groups_json: Path) -> pl.DataFrame:
    groups = json.loads(groups_json.read_text())["groups"]
    methods = [m.name for m in mreg.resolve(paper_methods(), get_bundle(None))]
    feats = PRESETS["chives_v1"]
    unknown = {c for cols in groups.values() for c in cols} - set(methods + feats)
    if unknown:
        raise ValueError(f"not a method or residue feature of the run: {sorted(unknown)}")
    rows = []
    for k, (g, cols) in enumerate(groups.items(), 1):
        rows.append({"model": f"logo{k}", "group": g, "left_out": ",".join(cols),
                     "methods": ",".join(m for m in methods if m not in cols),
                     "features": ",".join(f for f in feats if f not in cols) or "none"})
    return pl.DataFrame(rows)


def main(groups_json: Path, cur: Path, out: Path, action: str, k: int | None) -> None:
    out.mkdir(parents=True, exist_ok=True)
    m = models(groups_json)
    m.write_csv(out / "models.tsv", separator="\t")
    if action == "train":
        r = m.row(k - 1, named=True)
        print(f"{r['model']}: without {r['group']} ({r['left_out']})", flush=True)
        train(r["model"], out, r["methods"], r["features"])
    else:
        evaluate(m["model"].to_list(), out, cur, out)
    print("done", flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4],
         int(sys.argv[5]) if len(sys.argv) > 5 else None)
