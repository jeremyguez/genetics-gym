"""Supplementary comparison with the seven clinically trained predictors not in the main set (REVEL is now one of
the 18 published methods). CHIVES-supp (the 18 + the 7) and CHIVES-supp-noAF (without the three that take the
gnomAD allele frequency as input) are trained like CHIVES in `ggym paper fig5`: in sample, gnomAD old target, the
7 residue features, seed 2, on the rows scored by the 18, so they see the same training rows as CHIVES.

  python extra18.py train EXTRA_DIR OUT_DIR             the two models, and the 7 methods on every dataset (outer)
  python extra18.py evaluate EXTRA_DIR OUT_DIR PAPER    with the house models of `ggym paper` (PAPER = OUT/current):
                                                        Fig. 5 evaluation of all of them on the rows scored by all
                                                        (inner), and the models on every dataset (outer)
Finished steps are skipped.
"""

import sys
from pathlib import Path

import geneticsgym as gg
from geneticsgym.paper import CHIVES_MODELS, CHIVES_SEED

MODE, EXTRA, OUT = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
NAMES = ["VEST4", "BayesDel_noAF", "BayesDel_addAF", "ClinPred", "MetaRNN", "VARITY_R", "VARITY_R_LOO"]
EXTRA_METHODS = [f"{n}={EXTRA / f'{n}.parquet'}:score" for n in NAMES]
# take the variant's own gnomAD allele frequency as input: circular with the gnomAD target of CHIVES
AF_INPUT = {"BayesDel_addAF", "ClinPred", "MetaRNN"}
NO_AF = [m for n, m in zip(NAMES, EXTRA_METHODS) if n not in AF_INPUT]
SUPP = {"CHIVES_supp": ["all", *EXTRA_METHODS], "CHIVES_supp_noAF": ["all", *NO_AF]}
DATASETS = "dd,asd,chd,asc,schema,epi25,clinvar,genebass,fine_mapped,clinvar_balanced"


def step(name, fn):
    out = OUT / name
    if (out / "DONE").exists():
        print(f"{name}: done, skipped", flush=True)
        return
    print(f"{name}: start", flush=True)
    fn(out)
    (out / "DONE").touch()
    print(f"{name}: done", flush=True)


if MODE == "train":
    for name, methods in SUPP.items():
        step(name, lambda out, n=name, m=methods: gg.chives_train(
            name=n, methods=m, mode="insample", target="gnomad_old", register=False, evaluate=False, merge="inner",
            inner_methods="all", fit_cap=10_000_000, depletion_dataset="gnomad", seed=CHIVES_SEED, out=out,
            figures=False))
    step("bench_outer_extra", lambda out: gg.bench(
        EXTRA_METHODS, datasets=DATASETS, metrics="enrichment@0.95", vs="none", merge="outer", out=out,
        figures=False))
    step("gnomad_outer_extra", lambda out: gg.bench(
        EXTRA_METHODS, datasets="gnomad", metrics="depletion@0.95,depletion_wg@0.95", vs="none", merge="outer",
        out=out, figures=False))
elif MODE == "evaluate":
    paper = Path(sys.argv[4])
    house = [f"{n}={paper / 'fig5' / n / f'{n}_scores.parquet'}:score" for n in CHIVES_MODELS]
    supp = [f"{n}={OUT / n / f'{n}_scores.parquet'}:score" for n in SUPP]
    step("fig5_extra_evaluation", lambda out: gg.bench(
        [*house, *supp, *EXTRA_METHODS], datasets=["gnomad", "dd", "chd", "schema", "clinvar_balanced"], vs="all",
        merge="inner", out=out, figures=False,
        metrics=["enrichment@0.95", "depletion@0.95", "depletion_wg@0.95", "enrichment_wg@0.95"]))
    models = [house[-1], *supp]
    step("bench_outer_models", lambda out: gg.bench(
        models, datasets=DATASETS, metrics="enrichment@0.95", vs="none", merge="outer", out=out, figures=False))
    step("gnomad_outer_models", lambda out: gg.bench(
        models, datasets="gnomad", metrics="depletion@0.95,depletion_wg@0.95", vs="none", merge="outer", out=out,
        figures=False))
else:
    raise SystemExit(__doc__)
