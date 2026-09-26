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
Run `ggym <command> -h` for details. Full manual: README.md
"""


def _common(p: argparse.ArgumentParser) -> None:
    g = p.add_argument_group("run options")
    g.add_argument("-o", "--out", help="output folder (default: ggym_out/<command>-<time>)")
    g.add_argument("--no-figures", action="store_true", help="tables only")
    g.add_argument("--formats", help="figure formats, comma-separated (default png,pdf)")
    g.add_argument("-t", "--threads", type=int, help="CPU threads (default: all but one; env GGYM_THREADS)")
    g.add_argument("--max-memory", help="memory budget, e.g. 12G (default: 80%% of available; env GGYM_MAX_MEMORY)")
    g.add_argument("--data", help="data folder (default: $GGYM_DATA or ~/.cache/geneticsgym/data)")
    g.add_argument("-q", "--quiet", action="store_true", help="no progress messages")


def _method_opts(p: argparse.ArgumentParser) -> None:
    p.add_argument("--direction", choices=["higher", "lower"], default="higher",
                   help="for score files given on the command line: which end is deleterious (default higher)")
    p.add_argument("--trained-on", default=None,
                   help="comma-separated training sources of your method (e.g. clinvar,gnomad) for leakage notes")


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="ggym", description="GeneticsGym: benchmark, compare and decompose "
                                 "missense variant effect predictors.", epilog=EPILOG,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version=f"genetics-gym {__version__}")
    sub = ap.add_subparsers(dest="cmd", metavar="command")

    p = sub.add_parser("bench", help="score methods on benchmarks (quick tier)",
                       description="Evaluate methods on benchmarks. By default each method is scored on every "
                       "variant it covers (outer merge) and compared with a short list of strong published "
                       "predictors (--vs).")
    p.add_argument("methods", nargs="*", help="score files (path[:column], name=path) or method names")
    p.add_argument("-d", "--datasets", default="core", help="benchmarks (default: core = the 9 labelled sets)")
    p.add_argument("-m", "--metrics", help="metrics, e.g. enrichment@0.95,auroc,auprc,pauc@0.05,file.py:func")
    p.add_argument("--vs", default="default", help="comparators: default | all | none | names (default: default)")
    p.add_argument("--merge", choices=["outer", "inner"], default="outer")
    p.add_argument("--boot", type=int, default=200, help="bootstrap replicates for AUPRC / pAUC CIs")
    _method_opts(p)
    _common(p)

    p = sub.add_parser("compare", help="rank methods head-to-head (quick tier)",
                       description="Pairwise comparisons on shared variants with one-sided paired tests and a "
                       "Copeland ranking (default), or ranking by value with --merge outer|inner.")
    p.add_argument("methods", nargs="*", default=["all"], help="methods (default: all published)")
    p.add_argument("-d", "--datasets", default="dd")
    p.add_argument("-m", "--metrics", default="enrichment@0.95")
    p.add_argument("--merge", choices=["h2h", "outer", "inner"], default="h2h")
    p.add_argument("--alpha", type=float, default=0.05)
    p.add_argument("--vs", default=None, help="extra comparators added to the method list")
    p.add_argument("--boot", type=int, default=200)
    _method_opts(p)
    _common(p)

    p = sub.add_parser("decompose", help="between-gene vs within-gene signal (quick tier)")
    p.add_argument("methods", nargs="*")
    p.add_argument("-d", "--datasets", default="dd", help="binary benchmarks, or gnomad (full bundle)")
    p.add_argument("--q", type=float, default=0.95, help="top-q operating point (default 0.95 = top 5%%)")
    p.add_argument("--vs", default="all", help="comparators (default: all published)")
    p.add_argument("--merge", choices=["outer", "inner"], default="outer")
    _method_opts(p)
    _common(p)

    p = sub.add_parser("explain", help="which features a method tracks, and which it misses (full bundle)")
    p.add_argument("methods", nargs="*")
    p.add_argument("-f", "--features", help="features (default: the nine residue-level descriptors)")
    p.add_argument("--vs", default="all")
    p.add_argument("--genes", type=int, default=2000, help="genes sampled for tracking (default 2000)")
    p.add_argument("--shapley", action="store_true", help="also run the Shapley attribution of depletion")
    p.add_argument("--shapley-features", help="features for Shapley (default: 5; cost doubles per feature)")
    p.add_argument("--fit-cap", type=int, default=2_000_000, help="training rows per Shapley model fit")
    _method_opts(p)
    _common(p)

    p = sub.add_parser("report", help="one HTML page with bench, compare and decompose for your method")
    p.add_argument("methods", nargs="*")
    p.add_argument("--vs", default="default")
    p.add_argument("-d", "--datasets", default="core")
    p.add_argument("--full", dest="with_full", action="store_true", default=None,
                   help="include gnomAD analyses (needs the full bundle)")
    _method_opts(p)
    _common(p)

    p = sub.add_parser("chives", help="train a CHIVES-style model (manual tier, full bundle)")
    csub = p.add_subparsers(dest="chives_cmd", metavar="action")
    t = csub.add_parser("train", help="train on gnomAD v2 + UK Biobank observed / expected counts")
    t.add_argument("--name", default="CHIVES")
    t.add_argument("--methods", default="default", help="method scores used as features (default: default; "
                   "'none' for features only; user files accepted)")
    t.add_argument("--features", default="chives_v1", help="chives_v1 (8 features), none, or a list")
    t.add_argument("--loeuf", action="store_true", help="add gene LOEUF")
    t.add_argument("--shet", action="store_true", help="add gene s_het")
    t.add_argument("--target", choices=["gnomad_v2_ukb", "gnomad"], default="gnomad_v2_ukb",
                   help="training counts: gnomAD v2 + UK Biobank (default, disjoint from the gnomAD benchmark) "
                   "or the gnomAD v4 benchmark counts (as the manuscript's CHIVES)")
    t.add_argument("--mode", choices=["oof", "insample"], default="oof",
                   help="oof: each gene scored by a fit that never saw it (default); insample: one fit on all genes")
    t.add_argument("--folds", type=int, default=3, help="gene folds for --mode oof (default 3)")
    t.add_argument("--fit-cap", type=int, default=10_000_000)
    t.add_argument("--max-iter", type=int, default=60)
    t.add_argument("--learning-rate", type=float, default=0.1)
    t.add_argument("--max-leaf-nodes", type=int, default=31)
    t.add_argument("--seed", type=int, default=0)
    t.add_argument("--no-eval", action="store_true")
    t.add_argument("--no-register", action="store_true")
    t.add_argument("--vs", default="default")
    _common(t)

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

    p = sub.add_parser("datasets", help="list benchmarks")
    p.add_argument("--data")

    p = sub.add_parser("data", help="manage data bundles")
    dsub = p.add_subparsers(dest="data_cmd", metavar="action")
    i = dsub.add_parser("info", help="installed bundles")
    i.add_argument("--data")
    dl = dsub.add_parser("download", help="download bundles")
    dl.add_argument("--bundle", choices=["core", "full", "all"], default="core")
    dl.add_argument("--url", help="base URL or local folder holding the bundle archives")
    dl.add_argument("--data")
    b = dsub.add_parser("build", help="build bundles from source tables (maintainers)")
    b.add_argument("--scores", required=True)
    b.add_argument("--oe")
    b.add_argument("--features")
    b.add_argument("--genes")
    b.add_argument("--out", required=True)
    b.add_argument("--keep-workdir", action="store_true")
    b.add_argument("-t", "--threads", type=int)
    b.add_argument("--max-memory")
    k = dsub.add_parser("pack", help="pack built bundles into archives for publication (maintainers)")
    k.add_argument("--data", required=True)
    k.add_argument("--out", required=True)

    p = sub.add_parser("config", help="show or set defaults (threads, memory, data folder, comparators)")
    csub2 = p.add_subparsers(dest="config_cmd", metavar="action")
    csub2.add_parser("show")
    st = csub2.add_parser("set")
    st.add_argument("key", choices=["threads", "max_memory", "data_dir", "default_vs", "figure_formats"])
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


def _formats(args) -> list[str] | None:
    return [f.strip() for f in args.formats.split(",")] if getattr(args, "formats", None) else None


def _training(args) -> list[str] | None:
    v = getattr(args, "trained_on", None)
    return [x.strip() for x in v.split(",")] if v else None


def _print_result(res) -> None:
    print(res.summary)
    for n in res.notes:
        print(f"note: {n}")
    if res.outdir:
        print(f"\nResults written to {res.outdir}/")


def _dispatch(args, budget, ap) -> int:
    from geneticsgym import log

    cmd = args.cmd
    if cmd in ("bench", "compare", "decompose", "explain", "report"):
        log.info(f"ggym {cmd}: {budget.describe()}")
    if cmd == "bench":
        from geneticsgym import api

        if not args.methods and args.vs in (None, "none"):
            ap.error("give at least one method or comparators with --vs")
        res = api.bench(args.methods or None, args.datasets, args.metrics, args.vs, args.merge, args.out,
                        not args.no_figures, args.boot, args.direction, _training(args), _formats(args), args.data)
        _print_result(res)
    elif cmd == "compare":
        from geneticsgym import api

        res = api.compare(args.methods, args.datasets, args.metrics, args.merge, args.alpha, args.out,
                          not args.no_figures, args.boot, args.vs, args.direction, _training(args), _formats(args),
                          args.data)
        _print_result(res)
    elif cmd == "decompose":
        from geneticsgym import api

        res = api.decompose(args.methods or None, args.datasets, args.q, args.merge, args.vs, args.out,
                            not args.no_figures, args.direction, _training(args), _formats(args), args.data)
        _print_result(res)
    elif cmd == "explain":
        from geneticsgym import api

        feats = args.features.split(",") if args.features else None
        sfeats = args.shapley_features.split(",") if args.shapley_features else None
        res = api.explain(args.methods or None, feats, args.vs, args.genes, 0.95, args.shapley, sfeats, args.fit_cap,
                          args.out, not args.no_figures, args.direction, _training(args), _formats(args), args.data)
        _print_result(res)
    elif cmd == "report":
        from geneticsgym import api

        res = api.report(args.methods or None, args.vs, args.datasets, args.out, args.data, args.with_full,
                         _formats(args))
        _print_result(res)
    elif cmd == "chives":
        if args.chives_cmd != "train":
            ap.parse_args(["chives", "-h"])
        from geneticsgym import api

        feats = args.features
        res = api.chives_train(name=args.name, methods=args.methods, features=feats, loeuf=args.loeuf,
                               shet=args.shet, mode=args.mode, fit_cap=args.fit_cap, max_iter=args.max_iter,
                               learning_rate=args.learning_rate, max_leaf_nodes=args.max_leaf_nodes, seed=args.seed,
                               folds=args.folds, evaluate=not args.no_eval, register=not args.no_register,
                               vs=args.vs, out=args.out, figures=not args.no_figures, formats=_formats(args),
                               data=args.data, target=args.target)
        _print_result(res)
    elif cmd == "methods":
        return _methods_cmd(args, ap)
    elif cmd == "datasets":
        import polars as pl

        from geneticsgym.analyses.common import text_table
        from geneticsgym.data.bundle import get_bundle
        from geneticsgym.datasets.registry import builtin_datasets

        b = get_bundle(args.data)
        counts = b.core_manifest.get("datasets", {}) if b.has_core else {}
        rows = [{"name": d.name, "label": d.label, "kind": d.kind, "bundle": d.bundle,
                 "n_pos": counts.get(d.name, {}).get("n_pos"), "n_neg": counts.get(d.name, {}).get("n_neg"),
                 "description": d.meta.get("description", "")} for d in builtin_datasets(b).values()]
        print(text_table(pl.DataFrame(rows)))
        print("\nYour own benchmark: pass a file with chrom,pos,ref,alt[,ensg] + is_pos | value | observed,expected")
    elif cmd == "data":
        return _data_cmd(args, ap)
    elif cmd == "config":
        if args.config_cmd == "set":
            val = args.value
            if args.key == "threads":
                val = int(val)
            elif args.key in ("default_vs", "figure_formats"):
                val = [x.strip() for x in val.split(",")]
            path = config.save_user_config({args.key: val})
            print(f"Saved {args.key} = {val} in {path}")
        else:
            print(f"config file: {config.config_file()}")
            print(f"settings:    {config.user_config() or '{}'}")
            print(f"data folder: {config.data_root()}")
            print(f"cache:       {config.cache_root()}")
            print(f"machine:     {resources.available_cpus()} CPUs, "
                  f"{resources.format_size(resources.total_memory())} RAM "
                  f"({resources.format_size(resources.available_memory())} available)")
            print(f"this run:    {budget.describe()}")
    return 0


def _methods_cmd(args, ap) -> int:
    import polars as pl

    from geneticsgym.analyses.common import text_table
    from geneticsgym.data.bundle import get_bundle
    from geneticsgym.methods import registry as mreg

    if args.methods_cmd == "add":
        m = mreg.register(args.name, args.path, args.column, args.direction, args.label, _training(args))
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
    else:
        b = get_bundle(getattr(args, "data", None))
        rows = [{"name": m.name, "label": m.label, "source": "published", "population_af": m.population_af,
                 "clinical_labels": m.clinical_labels} for m in mreg.builtin_methods(b).values()]
        for name, d in mreg.load_registry().items():
            rows.append({"name": name, "label": d.get("label", name), "source": d["path"],
                         "population_af": d.get("population_af", False),
                         "clinical_labels": d.get("clinical_labels", "none")})
        print(text_table(pl.DataFrame(rows)))
        from geneticsgym import config as cfg

        print(f"\ndefault comparators (--vs default): {', '.join(cfg.default_vs())}")
    return 0


def _data_cmd(args, ap) -> int:
    from geneticsgym.data import download
    from geneticsgym.data.bundle import get_bundle

    if args.data_cmd == "download":
        download.download(args.bundle, url=args.url, data=args.data)
    elif args.data_cmd == "build":
        from pathlib import Path

        from geneticsgym.data.build import build

        build(Path(args.scores), Path(args.out), Path(args.oe) if args.oe else None,
              Path(args.features) if args.features else None, Path(args.genes) if args.genes else None,
              keep_workdir=args.keep_workdir)
    elif args.data_cmd == "pack":
        download.pack(args.data, args.out)
    else:
        b = get_bundle(getattr(args, "data", None))
        print(f"data folder: {b.root}")
        print(f"core bundle: {'installed' if b.has_core else 'missing (ggym data download)'}")
        print(f"full bundle: {'installed' if b.has_full else 'missing (ggym data download --bundle full)'}")
        if b.has_core:
            m = b.core_manifest
            print(f"  version {m['data_version']}, built {m['built_at']}, {m['n_benchmark_rows']:,} labelled rows")
        if b.has_full:
            m = b.full_manifest
            print(f"  universe: {m['n_rows']:,} (variant, gene) rows, {len(m['features'])} features")
    return 0


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
