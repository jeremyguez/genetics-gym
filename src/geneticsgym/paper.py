"""Reproduce the GeneticsGym manuscript: every in-scope panel, one run folder per step.

Two data versions:
  current  ClinVar 2026-09-23 (+ common gnomAD variants as benign), gnomAD new v2 depletion,
           CHIVES trained on gnomAD old v2 (the revised manuscript)
  v2.2     the datasets of manuscript v2.2: ClinVar 2024, gnomAD v1 site-level counts,
           CHIVES trained on the v1 gnomAD v2 + UK Biobank counts

Each step writes a normal run folder (tables, figures, spec.yaml) under
``OUT/<version>/<panel>/<step>``; finished steps are skipped on a new call, so an
interrupted reproduction resumes where it stopped. ``OUT/<version>/index.tsv`` lists
the steps with their status and duration.

On a machine with 16+ threads and 64+ GB, independent steps run side by side, each in its own
process with the threads it can use (``STEP_NEEDS``) and a matching share of the memory, longest
steps first; elsewhere they run one after the other. Step logs are in ``OUT/<version>/logs``.

``quick`` keeps every step but shrinks the gnomAD analyses of Fig. 4 and 5 (tracking on
1,000 genes, Shapley and CHIVES fits on 500,000 variants), to check an installation in
minutes; it writes to ``OUT/<version>-quick``.

``q`` is the score quantile of every top-of-the-ranking metric (0.95: the top 5%, as in the manuscript); another
value writes to ``OUT/<version>-top<100 (1 - q)>`` and reuses the steps that do not depend on it (CHIVES fits,
multiverse, Spearman correlations) from the 0.95 run when they are done there.
"""

from __future__ import annotations

import json
import multiprocessing as mp
import os
import sys
import time
import traceback
from collections.abc import Callable
from contextlib import contextmanager
from dataclasses import dataclass, field
from functools import partial
from pathlib import Path
from queue import Empty

import polars as pl
import yaml

from geneticsgym.log import info, warn

VERSIONS = {
    "current": {"clinvar": "clinvar", "clinvar_bal": "clinvar_balanced", "gnomad": "gnomad",
                "chr20": "gnomad_chr20", "target": "gnomad_old"},
    "v2.2": {"clinvar": "clinvar_2024", "clinvar_bal": "clinvar_2024_balanced", "gnomad": "gnomad_v1",
             "chr20": "gnomad_chr20_v1", "target": "gnomad_v2_ukb"},
}
CHIVES_SEED = 2
CHIVES_MODELS = {"featmodel": {"methods": "none"},
                 "featmodel10": {"methods": "none", "loeuf": True, "shet": True},
                 "vsmmodel": {"methods": "all", "features": "none"},
                 "featmodel_vsm": {"methods": "all"}}


def paper_methods() -> str:
    """Method set of the panels: the published methods (``all``), or the method tokens of GGYM_PAPER_METHODS
    (e.g. ``all,REVEL,-cpt`` with REVEL registered by ``ggym methods add``) for alternative versions of the
    manuscript. It also defines the rows of the inner merges and the inputs of the CHIVES models."""
    return os.environ.get("GGYM_PAPER_METHODS", "all")


@dataclass
class Panel:
    name: str
    title: str
    heavy: bool
    steps: Callable[[dict], dict[str, Callable[..., object]]] = field(repr=False)
    after: dict[str, tuple[str, ...]] = field(default_factory=dict)
    per_variant: tuple[str, ...] = ()  # steps that take ``per_variant`` (bench, compare, multiverse)
    q_free: tuple[str, ...] = ()  # steps that do not depend on ``q``


def _m(v: dict, *metrics: str) -> str:
    """Top-of-the-ranking metrics at the run's quantile, e.g. ``enrichment@0.95,oe@0.95``."""
    return ",".join(f"{m}@{v['q']:g}" for m in metrics)


def _core9(v: dict, clinvar: str) -> str:
    return f"dd,asd,chd,asc,schema,epi25,{v[clinvar]},genebass,fine_mapped"


def _fig1(v):
    import geneticsgym as gg

    ms = paper_methods()
    return {"multiverse": lambda out, **kw: gg.multiverse(ms, datasets=_core9(v, "clinvar"), out=out, **kw),
            "multiverse_balanced": lambda out, **kw: gg.multiverse(ms, datasets=_core9(v, "clinvar_bal"),
                                                                   out=out, **kw)}


def _fig2(v):
    import geneticsgym as gg

    ms = paper_methods()
    ds = _core9(v, "clinvar") + f",{v['clinvar_bal']},{v['chr20']}"
    benchmarks = {f"benchmarks_{merge}": partial(gg.bench, ms, datasets=ds + ",dd_oe,asd_oe,chd_oe",
                                                 metrics=_m(v, "enrichment", "rate_ratio", "oe"), vs="none",
                                                 merge=merge)
                  for merge in ("outer", "inner")}
    # balanced ClinVar is read at the top of each method's within-gene percentile (Fig. 2d, Supplementary Figs 3, 4)
    balanced_wg = {f"balanced_wg_{merge}": partial(gg.bench, ms, datasets=v["clinvar_bal"],
                                                   metrics=_m(v, "enrichment_wg"), vs="none", merge=merge)
                   for merge in ("outer", "inner")}
    return {**benchmarks, **balanced_wg,
            "h2h_wg": lambda out, **kw: gg.compare(ms, datasets=v["clinvar_bal"], metrics=_m(v, "enrichment_wg"),
                                                   out=out, **kw),
            "enrichment": lambda out, **kw: gg.bench(ms, datasets=ds, metrics=_m(v, "enrichment"), vs="none",
                                                     out=out, **kw),
            "h2h": lambda out, **kw: gg.compare(ms, datasets=ds, metrics=_m(v, "enrichment"), out=out, **kw),
            "rank_outer": lambda out, **kw: gg.compare(ms, datasets=f"dd,{v['clinvar']},{v['clinvar_bal']}",
                                                       metrics=_m(v, "enrichment"), merge="outer", out=out, **kw),
            "rank_inner": lambda out, **kw: gg.compare(ms, datasets=f"dd,{v['clinvar']},{v['clinvar_bal']}",
                                                       metrics=_m(v, "enrichment"), merge="inner", out=out, **kw)}


def _fig3(v):
    import geneticsgym as gg

    ms = paper_methods()
    return {"ddd": lambda out, **kw: gg.decompose(ms, datasets="dd", q=v["q"], vs="none", out=out, **kw)}


def _ed3(v):
    import geneticsgym as gg

    ms = paper_methods()
    return {"ascertainment": lambda out, **kw: gg.ascertainment(ms, clinvar=v["clinvar"], balanced=v["clinvar_bal"],
                                                                q=v["q"], out=out, **kw)}


def _ed4(v):
    import geneticsgym as gg

    ms = paper_methods()
    return {"ddd_rate_ratio_auc": lambda out, **kw: gg.bench(ms, datasets="dd", metrics=_m(v, "rate_ratio") + ",auroc",
                                                             vs="none", out=out, **kw),
            "rank_bootstrap": lambda out, **kw: gg.bench(ms, datasets=_core9(v, "clinvar_bal"),
                                                         metrics=_m(v, "enrichment"), vs="none", rank_boot=1000,
                                                         rank_boot_within=[v["clinvar_bal"]], out=out, **kw)}


def _ed6(v):
    import geneticsgym as gg

    ms = paper_methods()
    return {"clinvar": lambda out, **kw: gg.decompose(ms, datasets=f"{v['clinvar']},{v['clinvar_bal']}",
                                                      q=v["q"], vs="none", out=out, **kw)}


def _ed7(v):
    import geneticsgym as gg

    ms = paper_methods()
    return {"proteingym": lambda out, **kw: gg.bench(ms, datasets="proteingym", vs="none", out=out, **kw),
            "clinvar": lambda out, **kw: gg.bench(ms, datasets=f"{v['clinvar']},{v['clinvar_bal']}",
                                                  metrics="spearman,spearman_macro", vs="none", out=out, **kw),
            "ddd": lambda out, **kw: gg.bench(ms, datasets="dd", metrics="spearman,spearman_macro", vs="none",
                                              out=out, **kw)}


def _ed9(v):
    import geneticsgym as gg

    ms = paper_methods()
    return {"multiverse": lambda out, **kw: gg.multiverse(ms, datasets=v["chr20"], out=out, **kw),
            "ten_datasets": lambda out, **kw: gg.multiverse_combine(
                [Path(out).parents[1] / "fig1" / "multiverse", Path(out).parents[1] / "ed9" / "multiverse"],
                out=out, **kw)}


QUICK = {"genes": 1000, "shapley_cap": 500_000, "fit_cap": 500_000}
FULL = {"genes": 0, "shapley_cap": 4_000_000, "fit_cap": 10_000_000}


def _fig4(v):
    import geneticsgym as gg

    ms = paper_methods()
    g, z = v["gnomad"], v["size"]
    return {"depletion": lambda out, **kw: gg.bench(ms, datasets=g, metrics=_m(v, "depletion", "depletion_wg"),
                                                    merge="inner", vs="none", out=out, **kw),
            "partition": lambda out, **kw: gg.decompose(ms, datasets=g, q=v["q"], merge="inner", vs="none", out=out,
                                                        **kw),
            "features": lambda out, **kw: gg.explain(ms, features=["fig4"], vs="none", genes=z["genes"], q=v["q"],
                                                     merge="inner", utility_datasets=[v["clinvar_bal"]],
                                                     depletion_dataset=g, out=out, **kw),
            "shapley": lambda out, **kw: gg.explain(ms, vs="none", shapley_only=True, fit_cap=z["shapley_cap"],
                                                    eval_cap=z["shapley_cap"], q=v["q"], merge="inner",
                                                    depletion_dataset=g, out=out, **kw)}


def _fig5(v):
    import geneticsgym as gg

    ms = paper_methods()
    z = v["size"]
    steps = {name: partial(gg.chives_train, name=name, mode="insample", target=v["target"], register=False,
                           evaluate=False, merge="inner", fit_cap=z["fit_cap"], depletion_dataset=v["gnomad"],
                           inner_methods=ms, seed=CHIVES_SEED,
                           **{**cfg, **({"methods": ms} if cfg.get("methods") == "all" else {})})
             for name, cfg in CHIVES_MODELS.items()}
    steps["evaluation"] = partial(_fig5_evaluation, v)
    if v["target"] == "gnomad_old":
        steps["unseen"] = partial(_fig5_unseen, v)
    steps["lomo"] = partial(gg.chives_lomo, ms, target=v["target"], merge="inner", seeds=(0, 1, 2),
                            fit_cap=z["fit_cap"], depletion_dataset=v["gnomad"], q=v["q"])
    return steps


def _chives_scores(out) -> list[str]:
    root = Path(out).parent
    return [f"{name}={root / name / f'{name}_scores.parquet'}:score" for name in CHIVES_MODELS]


def _fig5_evaluation(v, out, **kw):
    """The four house models and the published methods, evaluated once on the inner rows."""
    import geneticsgym as gg

    evals = [v["gnomad"], "dd", "chd", "schema", v["clinvar_bal"]]
    return gg.bench(_chives_scores(out), datasets=evals, vs=paper_methods(), merge="inner", out=out,
                    metrics=_m(v, "enrichment", "depletion", "depletion_wg", "enrichment_wg").split(","), **kw)


def _fig5_unseen(v, out, **kw):
    """Supplementary Note 3.8: SCHEMA and Epi25 in full and on their variants unseen in the old cohort (the CHIVES
    training cohort, which overlaps their controls more than their cases)."""
    import geneticsgym as gg

    evals = ["schema", "schema_unseen", "epi25", "epi25_unseen"]
    return gg.bench(_chives_scores(out), datasets=evals, vs=paper_methods(), merge="inner", out=out,
                    metrics=_m(v, "enrichment").split(","), **kw)


PANELS = [
    Panel("fig1", "Fig. 1, ED1: multiverse ranking (full and balanced ClinVar)", False, _fig1,
          per_variant=("multiverse", "multiverse_balanced"), q_free=("multiverse", "multiverse_balanced")),
    Panel("fig2", "Fig. 2, ED2, ED4d, ED5: enrichment, head-to-head win matrices, ranks by merge", False, _fig2,
          per_variant=("enrichment", "h2h", "rank_outer", "rank_inner", "benchmarks_outer", "benchmarks_inner",
                       "balanced_wg_outer", "balanced_wg_inner", "h2h_wg")),
    Panel("fig3", "Fig. 3, ED6d, Supp. Fig. 2: DDD between- vs within-gene decomposition, numerator / denominator", False, _fig3),
    Panel("ed3", "ED3: gene-level ascertainment of ClinVar (publications, LOEUF; full bundle)", True, _ed3),
    Panel("ed4", "ED4a-c: DDD rate ratio and AUROC, bootstrap median ranks", False, _ed4,
          per_variant=("ddd_rate_ratio_auc", "rank_bootstrap")),
    Panel("ed6", "ED6: ClinVar decomposition (full and balanced)", False, _ed6),
    Panel("ed7", "ED7: ProteinGym vs ClinVar, and the DDD Spearman (ED7a-b)", False, _ed7,
          per_variant=("proteingym", "clinvar", "ddd"), q_free=("proteingym", "clinvar", "ddd")),
    Panel("ed9", "ED8: binary gnomAD chr20 multiverse, and the ten datasets together (from Fig. 1)", False, _ed9,
          after={"ten_datasets": ("multiverse", "fig1/multiverse")}, per_variant=("multiverse",),
          q_free=("multiverse", "ten_datasets")),
    Panel("fig4", "Fig. 4 (inner): gnomAD depletion, partition, feature tracking, utility, Shapley 4M / 4M",
          True, _fig4, per_variant=("depletion",)),
    Panel("fig5", "Fig. 5 (inner): CHIVES house models vs the published methods, leave-one-method-out, "
          "SCHEMA / Epi25 on variants unseen in the old cohort (Supp. Note 3.8)", True, _fig5,
          after={"evaluation": tuple(CHIVES_MODELS), "unseen": tuple(CHIVES_MODELS)},
          per_variant=("evaluation", "unseen"), q_free=tuple(CHIVES_MODELS)),
]
# Threads a step can use (an int, or a share of the budget below 1) and its start priority: the longest
# steps start first, the short ones fill the threads left. Unlisted steps: 8 threads, priority 0.
STEP_NEEDS = {("fig5", "lomo"): (0.4, 100), ("fig4", "shapley"): (0.35, 90), ("fig4", "features"): (0.15, 80),
              **{("fig5", m): (8, 70) for m in CHIVES_MODELS}, ("fig5", "evaluation"): (24, 60),
              ("ed4", "rank_bootstrap"): (8, 50), ("fig1", "multiverse"): (16, 40),
              ("fig1", "multiverse_balanced"): (16, 40), ("ed7", "clinvar"): (8, 30),
              ("fig4", "depletion"): (17, 20), ("fig4", "partition"): (17, 20)}
PARALLEL_MIN_THREADS = 16
PARALLEL_MIN_MEMORY = 64 * 1024**3
STEP_MIN_MEMORY = 24 * 1024**3


def step_threads(key: tuple[str, str], total: int) -> int:
    need = STEP_NEEDS.get(key, (8, 0))[0]
    return max(1, min(total, round(need * total) if need < 1 else int(need)))


def parallel_ok() -> bool:
    """Steps run side by side only on a machine large enough; otherwise one after the other."""
    from geneticsgym import resources

    b = resources.budget()
    return b.threads >= PARALLEL_MIN_THREADS and b.max_memory >= PARALLEL_MIN_MEMORY


def _profile(version: str, quick: bool, q: float = 0.95) -> dict:
    return dict(VERSIONS[version], size=QUICK if quick else FULL, q=q)


def root_dir(out: str | Path, version: str, quick: bool = False, per_variant: str = "none",
             q: float = 0.95) -> Path:
    return Path(out) / (version + ("-quick" if quick else "") + ("-per-variant-max" if per_variant == "max" else "")
                        + (f"-top{round((1 - q) * 100):g}" if q != 0.95 else ""))


def _run_step(version: str, quick: bool, panel: str, step: str, d: Path, figures: bool, data,
              per_variant: str = "none", q: float = 0.95) -> None:
    known = {p.name: p for p in PANELS}
    kw = {"per_variant": per_variant} if per_variant != "none" and step in known[panel].per_variant else {}
    known[panel].steps(_profile(version, quick, q))[step](out=d, figures=figures, data=data, **kw)


def _child(version, quick, panel, step, d, figures, data, threads, memory, log_path, queue,
           per_variant="none", q=0.95) -> None:
    from geneticsgym import resources

    resources.configure(threads=threads, max_memory=memory)
    fh = open(log_path, "w", buffering=1)
    sys.stdout = sys.stderr = fh
    t0 = time.time()
    try:
        _run_step(version, quick, panel, step, d, figures, data, per_variant, q)
        status = "done"
    except Exception as e:  # noqa: BLE001 - reported to the parent, which carries on
        status = f"failed: {type(e).__name__}: {e}"
        traceback.print_exc()
    queue.put((panel, step, status, round(time.time() - t0, 1)))


def run(out: str | Path, version: str = "current", panels: list[str] | None = None, heavy: bool = True,
        figures: bool = True, data=None, force: bool = False, quick: bool = False,
        jobs: int | None = None, per_variant: str = "none", q: float = 0.95) -> pl.DataFrame:
    """``per_variant="max"``: the steps that take it count each variant once; the others run unchanged, and are
    reused from the ``none`` run (linked) when it has them done. Written to ``OUT/<version>-per-variant-max``.
    ``q`` other than 0.95: likewise for the steps that do not depend on it, written to ``OUT/<version>-top<N>``."""
    from geneticsgym.engine.pervariant import check

    if version not in VERSIONS:
        raise ValueError(f"version must be one of {', '.join(VERSIONS)}")
    per_variant = check(per_variant)
    if not 0 < q < 1:
        raise ValueError("q must be between 0 and 1")
    v = _profile(version, quick, q)
    root = root_dir(out, version, quick, per_variant, q)
    root.mkdir(parents=True, exist_ok=True)
    known = {p.name: p for p in PANELS}
    wanted = panels or [p.name for p in PANELS if heavy or not p.heavy]
    unknown = [p for p in wanted if p not in known]
    if unknown:
        raise ValueError(f"unknown panel(s) {', '.join(unknown)}; known: {', '.join(known)}")
    index_path = root / "index.tsv"
    rows = {(r["panel"], r["step"]): r for r in pl.read_csv(index_path, separator="\t").to_dicts()} \
        if index_path.exists() else {}

    def record(panel: str, step: str, status: str, seconds: float) -> None:
        spec = root / panel / step / "spec.yaml"
        command = yaml.safe_load(spec.read_text()).get("command", "") if spec.exists() else ""
        rows[(panel, step)] = {"panel": panel, "step": step, "status": status, "seconds": seconds,
                               "folder": f"{panel}/{step}", "ggym_command": command,
                               "rerun": f"ggym rerun {root / panel / step}" if command else ""}
        pl.DataFrame(list(rows.values())).write_csv(index_path, separator="\t")
        if not status.startswith("done"):
            warn(f"  {panel}/{step} {status}")
        info(f"  {panel}/{step}: {status} ({seconds:.0f}s)")

    def deps(name: str, step: str) -> list[tuple[str, str]]:
        return [tuple(s.split("/")) if "/" in s else (name, s) for s in known[name].after.get(step, ())]

    def affected(name: str, step: str) -> bool:
        """The step, or a step it reads, takes ``per_variant``."""
        return step in known[name].per_variant or any(affected(*d) for d in deps(name, step) if d[0] in known)

    # heavy panels first: their steps are the longest
    todo, after = [], {}
    for name in sorted(wanted, key=lambda n: not known[n].heavy):
        panel = known[name]
        for step in panel.steps(v):
            d = root / name / step
            if (d / "run.json").exists() and not force:
                info(f"  {name}/{step}: done, skipped")
                continue
            if d.is_symlink():
                d.unlink()
            base = root_dir(out, version, quick) / name / step
            pv_free = per_variant == "none" or not affected(name, step)
            q_free = q == 0.95 or step in known[name].q_free
            if (per_variant != "none" or q != 0.95) and pv_free and q_free and (base / "run.json").exists() \
                    and not force:
                d.parent.mkdir(parents=True, exist_ok=True)
                d.symlink_to(base.resolve(), target_is_directory=True)
                record(name, step, "done (reused from the default run, which it does not differ from)", 0.0)
                continue
            todo.append((name, step))
            after[(name, step)] = deps(name, step)

    if jobs is None:
        jobs = len(todo) if parallel_ok() else 1
    jobs = min(jobs, max(1, len(todo)))
    t_all = time.time()
    if jobs <= 1:
        for panel, step in todo:
            info(f"=== {panel}/{step}")
            t0 = time.time()
            try:
                _run_step(version, quick, panel, step, root / panel / step, figures, data, per_variant, q)
                status = "done"
            except Exception as e:  # noqa: BLE001 - one failed step must not stop the others
                status = f"failed: {type(e).__name__}: {e}"
                warn(f"  {panel}/{step} failed:\n{traceback.format_exc()}")
            record(panel, step, status, round(time.time() - t0, 1))
    else:
        _run_parallel(todo, after, jobs, version, quick, root, figures, data, record, per_variant, q)
    from geneticsgym.data.bundle import get_bundle
    from geneticsgym.data.split import missing

    b = get_bundle(data)
    (root / "paper.json").write_text(json.dumps({"version": version, "quick": quick, "per_variant": per_variant,
                                                 "q": q,
                                                 "datasets": VERSIONS[version],
                                                 "panels": wanted, "missing": missing(b),
                                                 "methods": b.core_manifest["methods"] if b.has_core else []},
                                                indent=2))
    info(f"Manuscript panels written to {root} in {time.time() - t_all:.0f}s")
    return pl.DataFrame(list(rows.values()))


def _run_parallel(todo, after, jobs, version, quick, root, figures, data, record, per_variant="none",
                  q=0.95) -> None:
    """Steps in fresh processes, at most ``jobs`` at once, each with the threads it declares and a matching
    share of the memory; longest steps first, shorter ones filling the threads left."""
    from geneticsgym import parallel, resources

    b = resources.budget()
    info(f"{len(todo)} steps side by side within {b.describe()}; logs in {root / 'logs'}")
    (root / "logs").mkdir(exist_ok=True)
    ctx = mp.get_context("spawn")
    queue = ctx.Queue()
    pending = sorted(todo, key=lambda k: -STEP_NEEDS.get(k, (8, 0))[1])
    running: dict = {}

    def fail_dependents(key) -> None:
        for k in [k for k in pending if key in after[k]]:
            pending.remove(k)
            record(*k, "failed: a step it depends on failed", 0.0)
            fail_dependents(k)

    while pending or running:
        free = b.threads - sum(t for _, _, t in running.values())
        for key in list(pending):
            if len(running) >= jobs:
                break
            if any(dep in pending or dep in running for dep in after[key]):
                continue
            threads = step_threads(key, b.threads)
            if running and threads > free:
                continue
            memory = min(b.max_memory, max(STEP_MIN_MEMORY, b.max_memory * threads // b.threads))
            panel, step = key
            log_path = root / "logs" / f"{panel}_{step}.log"
            with parallel._main_hidden(), _child_env(threads, memory):
                proc = ctx.Process(target=_child, args=(version, quick, panel, step, root / panel / step, figures,
                                                        data, threads, memory, str(log_path), queue, per_variant,
                                                        q))
                proc.start()
            running[key] = (proc, time.time(), threads)
            free -= threads
            pending.remove(key)
            info(f"  started {panel}/{step} ({threads} threads, {resources.format_size(memory)})")
        if not running:
            for key in list(pending):
                pending.remove(key)
                record(*key, "failed: a step it depends on failed", 0.0)
            return
        try:
            panel, step, status, seconds = queue.get(timeout=5)
        except Empty:
            for key, (proc, t0, _) in list(running.items()):
                if not proc.is_alive() and proc.exitcode not in (None, 0):
                    running.pop(key)
                    record(*key, f"failed: process exited with code {proc.exitcode}", round(time.time() - t0, 1))
                    fail_dependents(key)
            continue
        proc, _, _ = running.pop((panel, step))
        proc.join()
        record(panel, step, status, seconds)
        if status != "done":
            fail_dependents((panel, step))


@contextmanager
def _child_env(threads: int, memory: int):
    """Budget of a step process, in the environment it starts with: libraries read their thread settings
    at import, before the step can configure anything."""
    from geneticsgym import resources

    env = {"GGYM_THREADS": str(threads), "GGYM_MAX_MEMORY": str(memory),
           **{k: str(threads) for k in resources._THREAD_ENV_VARS}}
    saved = {k: os.environ.get(k) for k in env}
    os.environ.update(env)
    try:
        yield
    finally:
        for k, val in saved.items():
            if val is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = val


def targets(tokens: list[str] | None) -> list[tuple[str, str | None]]:
    """Figure targets of ``ggym paper``: ``fig1`` (whole figure), ``fig1a`` (one panel), ``ed5b``..."""
    from geneticsgym.figures import paper_figures as PF

    return [PF.parse(t) for t in tokens] if tokens else [(f, None) for f in PF.FIGURES]


def steps_for(figs: list[tuple[str, str | None]]) -> list[str]:
    """The ``ggym paper`` panels whose steps these figures read."""
    from geneticsgym.figures import paper_figures as PF

    need = {p for f, _ in figs for p, _ in PF.FIGURES[f].steps}
    return [p.name for p in PANELS if p.name in need]


def draw(out: str | Path, version: str, figs: list[tuple[str, str | None]], quick: bool = False,
         per_variant: str = "none", q: float = 0.95) -> list[Path]:
    """Draw the manuscript figures (or panels) from the finished steps under ``OUT/<version>``."""
    from geneticsgym.figures import paper_figures as PF

    root = root_dir(out, version, quick, per_variant, q)
    meta = json.loads((root / "paper.json").read_text()) if (root / "paper.json").exists() else {}
    written = []
    for fid, panel in figs:
        missing = [f"{p}/{s}" for p, s in PF.FIGURES[fid].steps if not (root / p / s / "run.json").exists()]
        if missing:
            warn(f"{fid}{panel or ''}: steps not done ({', '.join(missing)}); figure skipped")
            continue
        try:
            written += PF.render(fid, panel, root, root / "figures",
                                 note=PF.missing_note(fid, meta.get("missing") or {}),
                                 n_methods=len(meta.get("methods") or []) or None, q=q)
        except Exception as e:  # noqa: BLE001 - one figure must not stop the others
            warn(f"{fid}{panel or ''}: {e}")
    return written

