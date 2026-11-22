"""``ggym`` command-line interface.

Heavy libraries (polars, numpy, scikit-learn) are imported only after the
thread / memory budget is set, because they read it at import time.
"""

from __future__ import annotations

import argparse
import sys

from geneticsgym import __version__, config, resources
from geneticsgym.log import set_quiet

EPILOG = """Quick start:
  ggym data download                      # core bundle (~0.5 GB)
  ggym bench my_scores.parquet            # your method vs the default comparators
  ggym compare my_scores.parquet all -d dd
  ggym decompose my_scores.parquet -d dd
  ggym multiverse all                     # how rankings depend on dataset, metric and merge
Run `ggym <command> -h` for details. Full manual: README.md
"""
ANALYSES = ("bench", "compare", "multiverse", "decompose", "explain", "report", "ascertainment")
_SUBPARSERS: dict[str, argparse.ArgumentParser] = {}


BOOTSTRAP_ONLY_HELP = ("always use the bootstrap for AUPRC / pAUC (default: analytic influence-function "
                       "test when min(cases, controls) >= 100 for AUPRC and controls x FPR >= 50 for pAUC; "
                       "the bootstrap reproduces the paper bit for bit)")


def _common(p: argparse.ArgumentParser, figures: bool = True) -> None:
    g = p.add_argument_group("run options")
    g.add_argument("-o", "--out", help="output folder (default: ggym_out/<command>-<time>)")
    g.add_argument("--config", help="YAML spec with the options of this command (e.g. a run's spec.yaml); "
                   "options given on the command line win")
    if figures:
        g.add_argument("--figures", choices=["py", "r", "both", "none"], default=None,
                       help="figure backend: py (matplotlib, default), r (ggplot2, manuscript rendering), both, "
                       "none (config key `figures`, env GGYM_FIGURES)")
        g.add_argument("--no-figures", action="store_true", help="tables only (same as --figures none)")
        g.add_argument("--formats", help="figure formats, comma-separated (default png,pdf)")
    g.add_argument("-t", "--threads", type=int, help="CPU threads (default: all but one; env GGYM_THREADS)")
    g.add_argument("--max-memory", help="memory budget, e.g. 12G (default: 80%% of available; env GGYM_MAX_MEMORY)")
    g.add_argument("--data", help="data folder (default: $GGYM_DATA or ~/.cache/geneticsgym/data)")
    g.add_argument("-q", "--quiet", action="store_true", help="no progress messages")


def _method_opts(p: argparse.ArgumentParser) -> None:
    p.add_argument("--direction", choices=["higher", "lower"], default="higher",
                   help="for score files given on the command line: which end is deleterious (default higher; "
                   "a sidecar YAML can set it)")
    p.add_argument("--trained-on", default=None,
                   help="comma-separated training sources of your method (e.g. clinvar,gnomad) for leakage notes")


PER_VARIANT_HELP = ("none: every (variant, gene) row counts, so a variant mapped to k genes counts k times; max: "
                    "variant-level metrics count each variant once, with each method's maximum over its genes "
                    "(default: config key `per_variant`, else none)")


def _per_variant_opt(p: argparse.ArgumentParser) -> None:
    p.add_argument("--per-variant", choices=["none", "max"], default=None, help=PER_VARIANT_HELP)


def _cutoff_scope_opt(p: argparse.ArgumentParser) -> None:
    p.add_argument("--cutoff-scope", choices=["genome", "dataset"], default=None,
                   help="where top-q cutoffs are taken, for every dataset: genome (over all the variants a method "
                   "scores) or dataset (over the benchmark's own variants). Default: each dataset's own "
                   "(dataset for genebass and fine_mapped, genome otherwise)")


def _stat_opts(p: argparse.ArgumentParser) -> None:
    p.add_argument("--stat-lower-is-better", action="store_true",
                   help="custom statistics (file.py:func, plugin:name): lower values are better")
    p.add_argument("--stat-needs-cutoffs", action="store_true",
                   help="custom statistics receive a third argument: the method's genome-wide cutoff")


def _add(sub, name: str, **kw) -> argparse.ArgumentParser:
    p = sub.add_parser(name, **kw)
    _SUBPARSERS[name] = p
    return p


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="ggym", description="GeneticsGym: benchmark, compare and decompose "
                                 "missense variant effect predictors.", epilog=EPILOG,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version=f"genetics-gym {__version__}")
    sub = ap.add_subparsers(dest="cmd", metavar="command")

    p = _add(sub, "bench", help="score methods on benchmarks (quick tier)",
             description="Evaluate methods on benchmarks. By default each method is scored on every "
             "variant it covers (outer merge) and compared with a short list of strong published "
             "predictors (--vs).")
    p.add_argument("methods", nargs="*", help="score files (path[:column], name=path) or method names")
    p.add_argument("-d", "--datasets", default="core", help="benchmarks (default: core = the 9 labelled sets)")
    p.add_argument("-m", "--metrics", help="metrics, e.g. enrichment@0.95,auroc,auprc,pauc@0.05,rate_ratio@0.95,"
                   "spearman_macro,file.py:func,plugin:name")
    p.add_argument("--vs", default="default", help="comparators: default | all | none | names (default: default)")
    p.add_argument("--merge", choices=["outer", "inner"], default="outer")
    p.add_argument("--boot", type=int, default=200, help="bootstrap replicates for AUPRC / pAUC CIs")
    p.add_argument("--bootstrap-only", action="store_true", help=BOOTSTRAP_ONLY_HELP)
    p.add_argument("--rank-boot", type=int, default=0,
                   help="also rank methods on every binary dataset by enrichment and give the median rank with a "
                   "95%% interval over this many paired variant-level bootstraps (e.g. 1000)")
    p.add_argument("--rank-boot-within", default=None,
                   help="comma-separated datasets ranked by within-gene enrichment in --rank-boot "
                   "(e.g. clinvar_balanced)")
    p.add_argument("--seed", type=int, default=0)
    _per_variant_opt(p)
    _cutoff_scope_opt(p)
    _method_opts(p)
    _stat_opts(p)
    _common(p)

    p = _add(sub, "compare", help="rank methods head-to-head (quick tier)",
             description="Pairwise comparisons on shared variants with one-sided paired tests and a "
             "Copeland ranking (default), or ranking by value with --merge outer|inner.")
    p.add_argument("methods", nargs="*", default=["all"], help="methods (default: all published)")
    p.add_argument("-d", "--datasets", default="dd")
    p.add_argument("-m", "--metrics", default="enrichment@0.95")
    p.add_argument("--merge", choices=["h2h", "outer", "inner"], default="h2h")
    p.add_argument("--alpha", type=float, default=0.05)
    p.add_argument("--vs", default=None, help="extra comparators added to the method list")
    p.add_argument("--boot", type=int, default=200)
    p.add_argument("--bootstrap-only", action="store_true", help=BOOTSTRAP_ONLY_HELP)
    _per_variant_opt(p)
    _cutoff_scope_opt(p)
    _method_opts(p)
    _stat_opts(p)
    _common(p)

    p = _add(sub, "multiverse", help="rank sensitivity over datasets x metrics x merges",
             description="Rank the methods under every (dataset, metric, merge) combination, keep the combos "
             "with no missing value and at least one significant pair, and report each method's best / median / "
             "worst rank, which choice moves the ranking most (1 - Kendall tau_b) and a PCoA of the combos.")
    p.add_argument("methods", nargs="*", default=["all"], help="methods (default: all published)")
    p.add_argument("-d", "--datasets", default="core")
    p.add_argument("-m", "--metrics", default=None,
                   help="default: enrichment@0.9,enrichment@0.95,enrichment@0.99,auroc,auprc,pauc@0.05; count "
                   "benchmarks: their own metric at 0.9, 0.95, 0.99 (depletion for gnomad, oe for dd_oe, asd_oe, "
                   "chd_oe)")
    p.add_argument("--merges", default="h2h,outer,inner")
    p.add_argument("--vs", default=None)
    p.add_argument("--alpha", type=float, default=0.05)
    p.add_argument("--boot", type=int, default=200)
    p.add_argument("--bootstrap-only", action="store_true", help=BOOTSTRAP_ONLY_HELP)
    p.add_argument("--keep-all", action="store_true", help="keep combos without a significant pair")
    p.add_argument("--combine", nargs="+", metavar="RUN",
                   help="one multiverse over the combos of finished multiverse runs (their folders); nothing is "
                   "re-evaluated")
    _per_variant_opt(p)
    _cutoff_scope_opt(p)
    _method_opts(p)
    _common(p)

    p = _add(sub, "ascertainment", help="gene-level ascertainment of ClinVar vs the other datasets (full bundle)")
    p.add_argument("methods", nargs="*", default=["all"], help="methods (default: all published)")
    p.add_argument("--clinvar", default="clinvar", help="ClinVar dataset (default: clinvar)")
    p.add_argument("--balanced", default="clinvar_balanced", help="its gene-balanced version")
    p.add_argument("--q", type=float, default=0.95)
    _common(p)

    p = _add(sub, "decompose", help="between-gene vs within-gene signal (quick tier)")
    p.add_argument("methods", nargs="*")
    p.add_argument("-d", "--datasets", default="dd", help="binary benchmarks, or gnomad (full bundle)")
    p.add_argument("--q", type=float, default=0.95, help="top-q operating point (default 0.95 = top 5%%)")
    p.add_argument("--vs", default="all", help="comparators (default: all published)")
    p.add_argument("--merge", choices=["outer", "inner"], default="outer")
    _method_opts(p)
    _common(p)

    p = _add(sub, "explain", help="which features a method tracks, and which it misses (full bundle)")
    p.add_argument("methods", nargs="*")
    p.add_argument("-f", "--features", help="features, or a preset: default (the eight residue-level descriptors), "
                   "fig4 (the 44 of the manuscript's Fig. 4d), all")
    p.add_argument("--vs", default="all")
    p.add_argument("--genes", type=int, default=2000, help="genes sampled for tracking (default 2000; 0 = all)")
    p.add_argument("--utility-datasets", default=None,
                   help="binary benchmarks on which to also score each feature used alone "
                   "(within-gene top 5%% enrichment), e.g. clinvar_balanced")
    p.add_argument("--shapley", action="store_true", help="also run the Shapley attribution of depletion")
    p.add_argument("--shapley-only", action="store_true", help="only the Shapley attribution")
    p.add_argument("--shapley-features", help="features for Shapley (default: the seven residue features of the "
                   "manuscript's Fig. 4f and phyloP, 255 model fits; cost doubles per feature)")
    p.add_argument("--fit-cap", type=int, default=4_000_000, help="training rows per Shapley model fit")
    p.add_argument("--eval-cap", type=int, default=4_000_000,
                   help="rows, disjoint from the training rows, on which Shapley depletion is evaluated (0 = all)")
    p.add_argument("--merge", choices=["outer", "inner"], default="outer",
                   help="inner: every analysis on the rows scored by all the methods (manuscript Fig. 4)")
    p.add_argument("--seed", type=int, default=0)
    _method_opts(p)
    _common(p)

    p = _add(sub, "report", help="one HTML page with bench, compare and decompose for your method")
    p.add_argument("methods", nargs="*")
    p.add_argument("--vs", default="default")
    p.add_argument("-d", "--datasets", default="core")
    p.add_argument("--full", dest="with_full", action="store_true", default=None,
                   help="include gnomAD analyses (needs the full bundle)")
    _per_variant_opt(p)
    _method_opts(p)
    _common(p)

    p = sub.add_parser("chives", help="train a CHIVES-style model (manual tier, full bundle)")
    csub = p.add_subparsers(dest="chives_cmd", metavar="action")
    t = csub.add_parser("train", help="train on gnomAD v2 + UK Biobank observed / expected counts")
    _SUBPARSERS["chives_train"] = t
    t.add_argument("--name", default="CHIVES")
    t.add_argument("--methods", default="default", help="method scores used as features (default: default; "
                   "'none' for features only; user files accepted)")
    t.add_argument("--features", default="chives_v1", help="chives_v1 (8 features), none, or a list")
    t.add_argument("--feature-transform", choices=["raw", "within_gene_rank"], default="raw",
                   help="residue features on their scale (default) or as their rank within the gene")
    t.add_argument("--loeuf", nargs="?", const="v4", default=False, choices=["v4", "v2"],
                   help="add gene LOEUF: gnomAD v4 (default) or v2 (gnomAD v2.1.1, no individual of the gnomAD v4 "
                   "benchmark)")
    t.add_argument("--shet", action="store_true", help="add gene s_het")
    t.add_argument("--target", choices=["gnomad_old", "gnomad_v2_ukb", "gnomad", "gnomad_v1"], default="gnomad_old",
                   help="training counts: gnomAD old v2, the v4 samples of UK Biobank and gnomAD v2 (default, "
                   "disjoint samples from the gnomAD benchmark); gnomad_v2_ukb (the v1 site-level version); "
                   "or the benchmark counts themselves (gnomad, gnomad_v1: in sample)")
    t.add_argument("--mode", choices=["oof", "insample"], default="oof",
                   help="oof: each gene scored by a fit that never saw it (default); insample: one fit on all genes")
    t.add_argument("--folds", type=int, default=3, help="gene folds for --mode oof (default 3)")
    t.add_argument("--fit-cap", type=int, default=10_000_000)
    t.add_argument("--max-iter", type=int, default=60)
    t.add_argument("--learning-rate", type=float, default=0.1)
    t.add_argument("--max-leaf-nodes", type=int, default=31)
    t.add_argument("--seed", type=int, default=0)
    t.add_argument("--eval-datasets", default="gnomad,dd,chd,schema,clinvar_balanced")
    t.add_argument("--merge", choices=["outer", "inner"], default="outer",
                   help="inner: train and evaluate on the rows scored by every method of --inner-methods "
                   "(manuscript Fig. 5)")
    t.add_argument("--inner-methods", default="all", help="methods defining the inner rows (default: all)")
    t.add_argument("--no-eval", action="store_true")
    t.add_argument("--no-register", action="store_true")
    t.add_argument("--vs", default="default")
    _common(t)
    lo = csub.add_parser("lomo", help="leave-one-method-out ablation of an in-sample model (Fig. 5d)")
    _SUBPARSERS["chives_lomo"] = lo
    lo.add_argument("--methods", default="all")
    lo.add_argument("--features", default="chives_v1")
    lo.add_argument("--feature-transform", choices=["raw", "within_gene_rank"], default="within_gene_rank")
    lo.add_argument("--target", choices=["gnomad_old", "gnomad_v2_ukb", "gnomad", "gnomad_v1"], default="gnomad_old")
    lo.add_argument("--merge", choices=["outer", "inner"], default="outer",
                    help="inner: rows scored by every method (manuscript Fig. 5d)")
    lo.add_argument("--seeds", default="0,1,2", help="the complete model is refitted under each (noise floor); "
                    "the leave-outs use the first")
    lo.add_argument("--fit-cap", type=int, default=10_000_000)
    lo.add_argument("--max-iter", type=int, default=60)
    lo.add_argument("--learning-rate", type=float, default=0.1)
    lo.add_argument("--max-leaf-nodes", type=int, default=31)
    _common(lo)

    p = sub.add_parser("figures", help="draw a run's figures again, or set up the R backend")
    fsub = p.add_subparsers(dest="figures_cmd", metavar="action")
    r = fsub.add_parser("render", help="draw the figures of a run folder from its tables")
    r.add_argument("run_dir")
    r.add_argument("--backend", choices=["py", "r", "both"], default=None)
    r.add_argument("--formats")
    r.add_argument("--only", help="comma-separated figure names or types")
    ir = fsub.add_parser("install-r", help="install the R packages of the ggplot2 backend")
    ir.add_argument("--lib", help="R library folder (default: your user library)")
    fsub.add_parser("check-r", help="report whether the R backend is usable")
    fsub.add_parser("r-lib", help="print the path of the ggplot2 panel library (source it from R)")

    p = sub.add_parser("paper", help="reproduce the manuscript's panels (one run folder per step, resumable)")
    p.add_argument("panels", nargs="*", help="figures or panels of the manuscript, e.g. fig1, fig4b, ed5, ed9a "
                   "(default: all); their steps are run (finished ones reused), then they are drawn")
    p.add_argument("--version", choices=["current", "v2.2"], default="current",
                   help="current: ClinVar 2026 and gnomAD v2 cohorts (default); v2.2: the datasets of manuscript v2.2")
    p.add_argument("-o", "--out", default="ggym_paper")
    p.add_argument("--no-heavy", action="store_true", help="skip Fig. 4 and Fig. 5 (full bundle, many model fits)")
    p.add_argument("--no-figures", action="store_true", help="tables only")
    p.add_argument("--force", action="store_true", help="recompute finished steps")
    p.add_argument("--quick", action="store_true",
                   help="every step, with the gnomAD analyses of Fig. 4 and 5 on fewer variants (installation check; "
                   "writes to OUT/<version>-quick)")
    p.add_argument("--jobs", type=int, help="most steps run at once (default: as many as the threads allow on a "
                   "machine with 16+ threads and 64+ GB; otherwise one at a time)")
    p.add_argument("--no-draw", action="store_true", help="run the steps only, do not draw the figures")
    p.add_argument("--list", action="store_true", help="list the figures and exit")
    p.add_argument("--per-variant", choices=["none", "max"], default="none",
                   help="max: the steps of bench, compare and multiverse count each variant once (the others run "
                   "unchanged, reused from the none run when done); writes to OUT/<version>-per-variant-max")
    p.add_argument("--q", type=float, default=0.95, dest="topq",
                   help="score quantile of the top-of-the-ranking metrics (default 0.95, the top 5%%); another value "
                   "writes to OUT/<version>-top<N> and reuses the steps that do not depend on it from the 0.95 run")
    p.add_argument("--data")
    p.add_argument("-t", "--threads", type=int)
    p.add_argument("--max-memory")
    p.add_argument("-q", "--quiet", action="store_true")

    p = sub.add_parser("rerun", help="repeat a run from its spec.yaml (or a run folder)")
    p.add_argument("spec")
    p.add_argument("-o", "--out")
    p.add_argument("-t", "--threads", type=int)
    p.add_argument("--max-memory")
    p.add_argument("-q", "--quiet", action="store_true")

    p = sub.add_parser("methods", help="list / register your methods")
    msub = p.add_subparsers(dest="methods_cmd", metavar="action")
    msub.add_parser("list", help="published and registered methods")
    a = msub.add_parser("add", help="register a score file under a name")
    a.add_argument("name")
    a.add_argument("path")
    a.add_argument("--column")
    a.add_argument("--direction", choices=["higher", "lower"], default="higher")
    a.add_argument("--label")
    a.add_argument("--trained-on", default=None)
    a.add_argument("--data")
    r = msub.add_parser("remove", help="unregister a method")
    r.add_argument("name")
    s = msub.add_parser("check", help="validate a score file and show its coverage")
    s.add_argument("path")
    s.add_argument("--column")
    s.add_argument("--direction", choices=["higher", "lower"], default="higher")
    s.add_argument("--data")
    i = msub.add_parser("info", help="metadata of a method (published, registered or file)")
    i.add_argument("name")
    i.add_argument("--data")

    p = sub.add_parser("datasets", help="list / register benchmarks")
    p.add_argument("--data")
    dsub = p.add_subparsers(dest="datasets_cmd", metavar="action")
    dsub.add_parser("list", help="shipped and registered benchmarks")
    a = dsub.add_parser("add", help="register a label file under a name")
    a.add_argument("name")
    a.add_argument("path")
    a.add_argument("--label")
    a.add_argument("--description")
    a.add_argument("--citation")
    a.add_argument("--n-cases", type=int, help="number of case individuals (for rate_ratio)")
    a.add_argument("--n-controls", type=int, help="number of control individuals (for rate_ratio)")
    r = dsub.add_parser("remove", help="unregister a benchmark")
    r.add_argument("name")
    i = dsub.add_parser("info", help="details of a benchmark")
    i.add_argument("name")

    p = sub.add_parser("data", help="manage data bundles")
    dsub = p.add_subparsers(dest="data_cmd", metavar="action")
    i = dsub.add_parser("info", help="installed bundles")
    i.add_argument("--data")
    dl = dsub.add_parser("download", help="download bundles")
    dl.add_argument("--bundle", choices=["core", "full", "all"], default="core")
    dl.add_argument("--url", help="base URL or local folder holding the bundle archives")
    dl.add_argument("--data")
    dl.add_argument("--internal", action="store_true",
                    help="also add CADD, M-CAP, REVEL, FoldX and PrimateAI-3D (Broad Institute accounts, "
                    "`gcloud auth login`)")
    dl.add_argument("--internal-url", help="gs:// URL or local folder holding the internal archives")
    dl.add_argument("--pai3d-contacted", action="store_true", default=None,
                    help="you contacted Konrad Karczewski about reusing PrimateAI-3D (skips the question)")
    b = dsub.add_parser("build", help="build bundles from source tables (maintainers)")
    b.add_argument("--scores", required=True)
    b.add_argument("--oe")
    b.add_argument("--gnomad-v2", help="sample-level gnomAD new v2 / old v2 counts")
    b.add_argument("--clinvar", help="ClinVar release labels (chrom, pos, ref, alt, ensg, y_new)")
    b.add_argument("--proteingym", help="ProteinGym DMS table (chrom, pos, ref, alt, ensg, DMS_score, assay_id)")
    b.add_argument("--features")
    b.add_argument("--genes")
    b.add_argument("--extra-score", action="append", default=[], metavar="NAME=PATH",
                   help="a built-in method absent from --scores, one score per variant (e.g. REVEL=revel.parquet)")
    b.add_argument("--gnomad-af", help="gnomAD v2 exome AC / AN / AF per variant (chrom, pos, ref, alt, AC, AN, AF)")
    b.add_argument("--out", required=True)
    b.add_argument("--keep-workdir", action="store_true")
    b.add_argument("-t", "--threads", type=int)
    b.add_argument("--max-memory")
    ac = dsub.add_parser("add-counts", help="add the de novo observed / expected counts to a built bundle "
                                            "(maintainers)")
    ac.add_argument("--scores", required=True, help="table over the universe rows with observed_/expected_{dd,asd,chd}")
    ac.add_argument("--data", required=True, help="bundle folder (holding core/ and full/)")
    k = dsub.add_parser("pack", help="pack built bundles into archives for publication (maintainers)")
    k.add_argument("--data", required=True)
    k.add_argument("--out", required=True)

    p = sub.add_parser("config", help="show or set defaults (threads, memory, data folder, comparators, figures)")
    csub2 = p.add_subparsers(dest="config_cmd", metavar="action")
    csub2.add_parser("show")
    st = csub2.add_parser("set")
    st.add_argument("key", choices=["threads", "max_memory", "data_dir", "default_vs", "figure_formats", "figures",
                                    "per_variant"])
    st.add_argument("value")
    return ap


def main(argv: list[str] | None = None) -> int:
    ap = build_parser()
    args = ap.parse_args(argv)
    if not args.cmd:
        ap.print_help()
        return 0
    set_quiet(getattr(args, "quiet", False))
    budget = resources.configure(getattr(args, "threads", None), getattr(args, "max_memory", None),
                                 config.user_config())
    try:
        return _dispatch(args, budget, ap)
    except KeyboardInterrupt:
        print("Interrupted.", file=sys.stderr)
        return 130
    except (ValueError, FileNotFoundError, RuntimeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


def _list(v) -> list[str] | None:
    return [x.strip() for x in v.split(",") if x.strip()] if v else None


def _figures(args):
    if getattr(args, "no_figures", False):
        return False
    f = getattr(args, "figures", None)
    return True if f is None else (False if f == "none" else f)


def _common_kw(args) -> dict:
    return {"out": args.out, "figures": _figures(args), "formats": _list(args.formats), "data": args.data}


def _method_kw(args) -> dict:
    return {"direction": args.direction, "training": _list(args.trained_on)}


def _pv(args) -> str:
    return args.per_variant or config.per_variant()


def _stat_kw(args) -> dict:
    return {"stat_lower_is_better": args.stat_lower_is_better, "stat_needs_cutoffs": args.stat_needs_cutoffs}


BUILDERS = {
    "bench": lambda a: dict(methods=a.methods or None, datasets=a.datasets, metrics=a.metrics, vs=a.vs,
                            merge=a.merge, n_boot=a.boot, rank_boot=a.rank_boot,
                            rank_boot_within=a.rank_boot_within, seed=a.seed,
                            analytic=not a.bootstrap_only, per_variant=_pv(a), cutoff_scope=a.cutoff_scope,
                            **_method_kw(a), **_stat_kw(a), **_common_kw(a)),
    "compare": lambda a: dict(methods=a.methods, datasets=a.datasets, metrics=a.metrics, merge=a.merge,
                              alpha=a.alpha, n_boot=a.boot, vs=a.vs, analytic=not a.bootstrap_only,
                              per_variant=_pv(a), cutoff_scope=a.cutoff_scope, **_method_kw(a), **_stat_kw(a),
                              **_common_kw(a)),
    "multiverse": lambda a: dict(methods=a.methods, datasets=a.datasets, metrics=a.metrics,
                                 merges=_list(a.merges), vs=a.vs, alpha=a.alpha, n_boot=a.boot,
                                 require_sig=not a.keep_all, analytic=not a.bootstrap_only,
                                 per_variant=_pv(a), cutoff_scope=a.cutoff_scope, **_method_kw(a),
                                 **_common_kw(a)),
    "ascertainment": lambda a: dict(methods=a.methods, clinvar=a.clinvar, balanced=a.balanced, q=a.q,
                                    **_common_kw(a)),
    "decompose": lambda a: dict(methods=a.methods or None, datasets=a.datasets, q=a.q, merge=a.merge, vs=a.vs,
                                **_method_kw(a), **_common_kw(a)),
    "explain": lambda a: dict(methods=a.methods or None, features=_list(a.features), vs=a.vs, genes=a.genes,
                              shapley=a.shapley, shapley_features=_list(a.shapley_features), fit_cap=a.fit_cap,
                              eval_cap=a.eval_cap, merge=a.merge, shapley_only=a.shapley_only,
                              utility_datasets=_list(a.utility_datasets), seed=a.seed, **_method_kw(a),
                              **_common_kw(a)),
    "report": lambda a: dict(methods=a.methods or None, vs=a.vs, datasets=a.datasets, with_full=a.with_full,
                             out=a.out, data=a.data, formats=_list(a.formats), per_variant=_pv(a)),
    "chives_train": lambda a: dict(name=a.name, methods=a.methods, features=a.features,
                                   feature_transform=a.feature_transform, loeuf=a.loeuf, shet=a.shet,
                                   mode=a.mode, fit_cap=a.fit_cap, max_iter=a.max_iter,
                                   learning_rate=a.learning_rate, max_leaf_nodes=a.max_leaf_nodes, seed=a.seed,
                                   folds=a.folds, evaluate=not a.no_eval, register=not a.no_register, vs=a.vs,
                                   target=a.target, eval_datasets=_list(a.eval_datasets), merge=a.merge,
                                   inner_methods=a.inner_methods, **_common_kw(a)),
    "chives_lomo": lambda a: dict(methods=a.methods, features=a.features, feature_transform=a.feature_transform,
                                  target=a.target, seeds=[int(x) for x in _list(a.seeds)], fit_cap=a.fit_cap,
                                  max_iter=a.max_iter, learning_rate=a.learning_rate,
                                  max_leaf_nodes=a.max_leaf_nodes, merge=a.merge, **_common_kw(a)),
}


def build_kwargs(key: str, args) -> dict:
    """API arguments of a command; with --config, the spec's values unless given on the command line."""
    kw = BUILDERS[key](args)
    if not getattr(args, "config", None):
        return kw
    from pathlib import Path

    import yaml

    from geneticsgym.api import load_spec

    p = Path(args.config)
    raw = yaml.safe_load(p.read_text()) if p.is_file() else None
    if isinstance(raw, dict) and "command" in raw:
        spec = load_spec(p)
        if spec["command"] != key:
            raise ValueError(f"{p} is a spec for `{spec['command']}`, not `{key}`")
        base = dict(spec.get("args") or {})
    elif isinstance(raw, dict):
        base = raw
    else:
        raise ValueError(f"{p}: expected a YAML mapping of options")
    dflt = BUILDERS[key](_SUBPARSERS[key].parse_args([]))
    return {**kw, **base, **{k: v for k, v in kw.items() if v != dflt.get(k)}}


def _print_result(res) -> None:
    print(res.summary)
    for n in res.notes:
        print(f"note: {n}")
    if res.outdir:
        print(f"\nResults written to {res.outdir}/")


def _dispatch(args, budget, ap) -> int:
    from geneticsgym import log

    cmd = args.cmd
    if cmd in ANALYSES or cmd in ("chives", "rerun", "paper"):
        log.info(f"ggym {cmd}: {budget.describe()}")
    if cmd in ANALYSES:
        from geneticsgym import api

        if cmd == "multiverse" and args.combine:
            _print_result(api.multiverse_combine(args.combine, require_sig=not args.keep_all, **_common_kw(args)))
            return 0
        kw = build_kwargs(cmd, args)
        if cmd == "bench" and not kw.get("methods") and kw.get("vs") in (None, "none"):
            ap.error("give at least one method or comparators with --vs")
        _print_result(getattr(api, cmd)(**kw))
    elif cmd == "chives":
        if args.chives_cmd not in ("train", "lomo"):
            ap.parse_args(["chives", "-h"])
        from geneticsgym import api

        key = f"chives_{args.chives_cmd}"
        _print_result(getattr(api, key)(**build_kwargs(key, args)))
    elif cmd == "rerun":
        from geneticsgym import api

        _print_result(api.rerun(args.spec, out=args.out))
    elif cmd == "paper":
        import polars as pl

        from geneticsgym import paper
        from geneticsgym.figures.paper_figures import FIGURES

        if args.list:
            for f in FIGURES.values():
                print(f"  {f.id:5s} {'(full bundle) ' if f.heavy else ''}{f.title}  [panels {''.join(f.panels)}]")
            return 0
        figs = paper.targets(args.panels or None)
        if args.no_heavy:
            figs = [(f, x) for f, x in figs if not FIGURES[f].heavy]
        idx = paper.run(args.out, version=args.version, panels=paper.steps_for(figs), heavy=not args.no_heavy,
                        figures=not args.no_figures, data=args.data, force=args.force, quick=args.quick,
                        jobs=args.jobs, per_variant=args.per_variant, q=args.topq)
        failed = idx.filter(~pl.col("status").str.starts_with("done")) if idx.height else idx
        folder = paper.root_dir(args.out, args.version, args.quick, args.per_variant, args.topq)
        print(f"\n{idx.height} steps, {failed.height} failed; index: {folder / 'index.tsv'}")
        if not args.no_draw:
            drawn = paper.draw(args.out, args.version, figs, quick=args.quick, per_variant=args.per_variant,
                               q=args.topq)
            print(f"{len([d for d in drawn if d.suffix == '.png'])} figure(s) drawn in {folder / 'figures'}")
        return 1 if failed.height else 0
    elif cmd == "figures":
        return _figures_cmd(args, ap)
    elif cmd == "methods":
        return _methods_cmd(args, ap)
    elif cmd == "datasets":
        return _datasets_cmd(args, ap)
    elif cmd == "data":
        return _data_cmd(args, ap)
    elif cmd == "config":
        if args.config_cmd == "set":
            val = args.value
            if args.key == "threads":
                val = int(val)
            elif args.key in ("default_vs", "figure_formats"):
                val = [x.strip() for x in val.split(",")]
            elif args.key == "figures" and val not in ("py", "r", "both", "none"):
                ap.error("figures must be py, r, both or none")
            elif args.key == "per_variant" and val not in ("none", "max"):
                ap.error("per_variant must be none or max")
            path = config.save_user_config({args.key: val})
            print(f"Saved {args.key} = {val} in {path}")
        else:
            print(f"config file: {config.config_file()}")
            print(f"settings:    {config.user_config() or '{}'}")
            print(f"data folder: {config.data_root()}")
            print(f"cache:       {config.cache_root()}")
            print(f"figures:     {config.figure_backend()} ({', '.join(config.figure_formats())})")
            print(f"per variant: {config.per_variant()}")
            print(f"machine:     {resources.available_cpus()} CPUs, "
                  f"{resources.format_size(resources.total_memory())} RAM "
                  f"({resources.format_size(resources.available_memory())} available)")
            print(f"this run:    {budget.describe()}")
    return 0


def _figures_cmd(args, ap) -> int:
    from geneticsgym.figures import render as R

    if args.figures_cmd == "render":
        from geneticsgym import api

        out = api.render_figures(args.run_dir, args.backend, _list(args.formats), _list(args.only))
        n = sum(len(v) for v in out.values())
        print(f"{len(out)} figure(s), {n} file(s) written under {args.run_dir}")
    elif args.figures_cmd == "install-r":
        done = R.install_r(args.lib)
        print("R packages already installed." if not done else f"Installed: {', '.join(done)}")
    elif args.figures_cmd == "r-lib":
        print(R.R_DIR / "ggym.R")
    elif args.figures_cmd == "check-r":
        missing = R.r_missing()
        if missing is None:
            print("Rscript not found: install R >= 4.3 (https://cran.r-project.org).")
            return 1
        print("R backend ready." if not missing else f"Missing R packages: {', '.join(missing)} "
              "(run `ggym figures install-r`)")
        return 0 if not missing else 1
    else:
        ap.parse_args(["figures", "-h"])
    return 0


def _methods_cmd(args, ap) -> int:
    import polars as pl

    from geneticsgym.analyses.common import text_table
    from geneticsgym.data.bundle import get_bundle
    from geneticsgym.methods import registry as mreg

    if args.methods_cmd == "add":
        m = mreg.register(args.name, args.path, args.column, args.direction, args.label, _list(args.trained_on))
        print(f"Registered {m.name} -> {m.path}" + (f" (column {m.column})" if m.column else ""))
        print("Check it with: ggym methods check " + m.path)
    elif args.methods_cmd == "remove":
        print("Removed." if mreg.unregister(args.name) else f"No registered method named {args.name}.")
    elif args.methods_cmd == "check":
        from geneticsgym.methods.aligned import UserData

        b = get_bundle(args.data)
        m = mreg.method_from_file(args.path + (f":{args.column}" if args.column else ""), direction=args.direction)
        md = UserData(m, b)
        for k, v in md.meta.items():
            if k != "cutoffs":
                print(f"{k:24s} {v}")
        print(f"{'top-5% cutoff':24s} {md.cutoff(0.95)}")
    elif args.methods_cmd == "info":
        from geneticsgym.analyses.common import leakage_note
        from geneticsgym.datasets.registry import builtin_datasets

        b = get_bundle(args.data)
        m = mreg.resolve([args.name], b)[0]
        meta = b.builtin_methods.get(m.name, {}) if m.is_builtin else {}
        rows = [("name", m.name), ("label", m.label), ("source", "published" if m.is_builtin else m.path),
                ("column", m.column), ("direction", "higher = deleterious" if m.direction == "higher"
                                       else "lower = deleterious"),
                ("learns from population depletion", m.population_af), ("clinical labels", m.clinical_labels),
                ("DDD gene labels", m.ddd_gene_labels), ("training sources", ", ".join(m.training)),
                ("citation", m.citation or meta.get("citation", "")),
                ("license", meta.get("license", "")), ("description", m.description or meta.get("description", ""))]
        sc = None if m.is_builtin else mreg.sidecar_path(m.path)
        if sc:
            rows.append(("sidecar", str(sc)))
        for k, v in rows:
            if v not in (None, ""):
                print(f"{k:30s} {v}")
        notes = [f"{d.label}: {leakage_note(m, d)}" for d in builtin_datasets(b).values() if leakage_note(m, d)]
        if notes:
            print("\nleakage notes:\n  " + "\n  ".join(notes))
    else:
        b = get_bundle(getattr(args, "data", None))
        rows = [{"name": m.name, "label": m.label, "source": "published", "population_af": m.population_af,
                 "clinical_labels": m.clinical_labels} for m in mreg.builtin_methods(b).values()]
        for name, d in mreg.load_registry().items():
            rows.append({"name": name, "label": d.get("label", name), "source": d["path"],
                         "population_af": d.get("population_af", False),
                         "clinical_labels": d.get("clinical_labels", "none")})
        print(text_table(pl.DataFrame(rows)))
        print(f"\ndefault comparators (--vs default): {', '.join(config.default_vs())}")
    return 0


def _datasets_cmd(args, ap) -> int:
    import polars as pl

    from geneticsgym.analyses.common import text_table
    from geneticsgym.data.bundle import get_bundle
    from geneticsgym.datasets import registry as dreg

    if args.datasets_cmd == "add":
        d = dreg.register(args.name, args.path, args.label, description=args.description, citation=args.citation,
                          n_cases=args.n_cases, n_controls=args.n_controls)
        print(f"Registered benchmark {d.name} ({d.kind}) -> {d.path}")
        return 0
    if args.datasets_cmd == "remove":
        print("Removed." if dreg.unregister(args.name) else f"No registered benchmark named {args.name}.")
        return 0
    b = get_bundle(args.data)
    counts = b.core_manifest.get("datasets", {}) if b.has_core else {}
    if args.datasets_cmd == "info":
        d = dreg.resolve([args.name], b)[0]
        rows = [("name", d.name), ("label", d.label), ("kind", d.kind),
                ("source", "shipped (" + d.bundle + " bundle)" if d.is_builtin else d.path)]
        c = counts.get(d.name, {})
        if c:
            rows += [("positives", c.get("n_pos")), ("negatives", c.get("n_neg")), ("genes", c.get("n_genes"))]
        for k in ("description", "citation", "n_cases", "n_controls", "license"):
            if d.meta.get(k) not in (None, ""):
                rows.append((k, d.meta[k]))
        if d.meta.get("genes"):
            rows.append(("gene filter", f"{len(d.meta['genes'])} genes"))
        for k, v in rows:
            print(f"{k:14s} {v}")
        return 0
    rows = [{"name": d.name, "label": d.label, "kind": d.kind, "source": d.bundle,
             "n_pos": counts.get(d.name, {}).get("n_pos"), "n_neg": counts.get(d.name, {}).get("n_neg"),
             "description": d.meta.get("description", "")} for d in dreg.builtin_datasets(b).values()]
    for name, d in dreg.load_registry().items():
        rows.append({"name": name, "label": d.get("label", name), "kind": d["kind"], "source": d["path"],
                     "n_pos": None, "n_neg": None, "description": d.get("meta", {}).get("description", "")})
    print(text_table(pl.DataFrame(rows, infer_schema_length=None)))
    print("\nYour own benchmark: a file with chrom,pos,ref,alt[,ensg][,group] + is_pos | value | observed,expected; "
          "register it with `ggym datasets add NAME FILE`.")
    return 0


def _data_cmd(args, ap) -> int:
    from geneticsgym.data import download
    from geneticsgym.data.bundle import get_bundle
    from geneticsgym.data.split import missing_labels

    if args.data_cmd == "download":
        download.download(args.bundle, url=args.url, data=args.data, internal=args.internal,
                          internal_url=args.internal_url, pai3d_contacted=args.pai3d_contacted)
    elif args.data_cmd == "build":
        from pathlib import Path

        from geneticsgym.data.build import build

        build(Path(args.scores), Path(args.out), Path(args.oe) if args.oe else None,
              Path(args.features) if args.features else None, Path(args.genes) if args.genes else None,
              keep_workdir=args.keep_workdir, gnomad_v2=Path(args.gnomad_v2) if args.gnomad_v2 else None,
              clinvar=Path(args.clinvar) if args.clinvar else None,
              proteingym=Path(args.proteingym) if args.proteingym else None,
              extra=dict(e.split("=", 1) for e in args.extra_score),
              gnomad_af=Path(args.gnomad_af) if args.gnomad_af else None)
    elif args.data_cmd == "add-counts":
        from pathlib import Path

        from geneticsgym.data.build import add_counts

        add_counts(Path(args.data), Path(args.scores))
    elif args.data_cmd == "pack":
        download.pack(args.data, args.out)
    else:
        b = get_bundle(getattr(args, "data", None))
        print(f"data folder: {b.root}")
        print(f"core bundle: {'installed' if b.has_core else 'missing (ggym data download)'}")
        print(f"full bundle: {'installed' if b.has_full else 'missing (ggym data download --bundle full)'}")
        if b.has_core:
            m = b.core_manifest
            print(f"  version {m['data_version']}, built {m['built_at']}, {m['n_benchmark_rows']:,} labelled rows, "
                  f"{len(m['methods'])} methods")
        if b.has_full:
            m = b.full_manifest
            print(f"  universe: {m['n_rows']:,} (variant, gene) rows, {len(m['features'])} features")
        missing = missing_labels(b) if b.has_core or b.has_full else []
        if missing:
            print(f"  open data: {', '.join(missing)} not installed (ggym data download --internal)")
        elif b.has_core or b.has_full:
            print("  complete data (open + internal)")
    return 0


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
