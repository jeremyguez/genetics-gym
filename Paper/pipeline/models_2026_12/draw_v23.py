"""Figures of a model in the layout of manuscript v2.3, for the figures that depend on the gnomAD expected counts.

draw.py draws with the scripts of the genetics-gym working tree, which are older than several figures of manuscript
v2.3. Here each figure is drawn by the very script that produced the image of the v2.3 documents (identified by
gdoc_scripts/v3_2026_12/doc_figures.py), copied into figures/MODEL/v23/_work and run on the model's tables:

  fig4    gdoc_scripts/fig4_alt/fig4_nature.R on results_af's fig4.R; panels c, d from t1_feature_alone.py (the
          model's Note 7 per-gene counts) and t3_summary.py (ClinVar and DDD counts, which do not depend on the model)
  fig5    main_2026_11/redundancy/fig5_full.R on results_loeuf's fig5.R
  ed9     results_af's ed10.R (publication year, features used alone)
  ed10    main_2026_11/redundancy/ed_redundancy.R
  ed3     reorg_check/figures/ed3/ed3_new.R: the DDD observed / expected of panels d, e (prepare.py's ed3_metrics)
  ed4     reorg_check/figures/ed4/ed4_new.R: the ASD and CHD observed / expected
  supp4   reorg_check/figures/s4/supp2.R: the DDD observed / expected of the bundle (inner and outer merge)
  supp6   main_2026_11/figure_extra/supp_fig_extra.R                      (copied from draw.py: same script)
  supp12  reorg_check/figures/ed8/ed9.R (binary gnomAD against depletion, whole genome)
  ed8     ed8_4panels.R on the same ed9.R: its panels c, d are those of supp12
  supp13, supp14  results_af/supp_figs/note6/figures/make_note6_figures.R
  supp15, supp16  Fig. 5a-d at the top 10% and 1%                          (copied from draw.py: same script)
The de novo observed / expected of ed3 and ed4 is against the mutation-rate expectation of results/denovo_oe: mu (the
manuscript) for baseline, mu_ridge (with the regional rate) for the models with the regional rate.
The other figures of the manuscript use neither expected count (their tables are identical in every model) and keep
their v2.3 images. Nothing is
computed on variants here; no file of manuscript v2.3 is modified. Run draw.py first (it writes the figure tables).

Usage: python draw_v23.py MODEL [MODEL ...]
"""

import shutil
import subprocess
import sys
from pathlib import Path

import importlib.util

import pandas as pd
import polars as pl

HERE = Path(__file__).resolve().parent
M11 = HERE.parent / "main_2026_11"
RC = M11 / "reorg_check"
FIG4_ALT = HERE.parents[2] / "gdoc_scripts" / "fig4_alt"
DENOVO = {"baseline": "mu"}  # every other model has the regional rate
SKIP = shutil.ignore_patterns("*.png", "*.pdf", "*.log", "*.bak*", "data", "__pycache__", "Rplots.pdf")


def run(cmd: list[str], cwd: Path, log: list[str], name: str) -> bool:
    r = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    (cwd / f"{name}.log").write_text(r.stdout + r.stderr)
    if r.returncode:
        log.append(f"{name}: {r.stderr[-500:]}")
    return r.returncode == 0


def scripts_with_data(scripts: Path, data: Path, dst: Path) -> Path:
    """The scripts of a v2.3 figure folder with the data folder of the model."""
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree(scripts, dst, ignore=SKIP)
    shutil.copytree(data, dst / "data")
    return dst


def link(src: Path, dst: Path) -> None:
    assert src.exists(), src
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.is_symlink() or dst.exists():
        dst.unlink()
    dst.symlink_to(src.resolve())


def keep(src_stem: Path, dst_stem: Path) -> None:
    for ext in (".png", ".pdf"):
        if src_stem.with_suffix(ext).exists():
            shutil.copy(src_stem.with_suffix(ext), dst_stem.with_suffix(ext))


def draw(model: str) -> list[str]:
    res, out = HERE / "results" / model, HERE / "figures" / model / "v23"
    data = res / "paper" / "current" / "figures" / "work"
    work = out / "_work"
    work.mkdir(parents=True, exist_ok=True)
    shutil.copy(M11 / "figure_font.R", work / "figure_font.R")
    log: list[str] = []

    # Fig. 4
    f4 = scripts_with_data(M11 / "results_af/current/figures/work/fig4", data / "fig4" / "data", work / "fig4")
    alt = work / "fig4_alt"
    alt.mkdir(exist_ok=True)
    t1 = (FIG4_ALT / "t1_feature_alone.py").read_text()
    old = '"/home/jeremy/Documents/GG/genetics-gym-paper/extra_methods/main_2026_11/results_af/supp_figs/note6/analyses/results/"'
    assert t1.count(old) == 1
    (alt / "t1_feature_alone.py").write_text(t1.replace(old, f'"{res / "note6"}/"'))
    for f in ("t3_summary.py", "t3_counts.parquet"):
        shutil.copy(FIG4_ALT / f, alt / f)
    r = (FIG4_ALT / "fig4_nature.R").read_text()
    old = 'FIG4 <- "/home/jeremy/Documents/GG/genetics-gym-paper/extra_methods/main_2026_11/results_af/current/figures/work/fig4"'
    assert r.count(old) == 1
    (alt / "fig4_nature.R").write_text(r.replace(old, f'FIG4 <- "{f4}"'))
    if (run([sys.executable, "t1_feature_alone.py"], alt, log, "t1") and run([sys.executable, "t3_summary.py"], alt, log, "t3")
            and run(["Rscript", "fig4_nature.R"], alt, log, "fig4_nature")):
        keep(alt / "fig4_nature", out / "fig4")

    # Fig. 5 and Extended Data Fig. 10
    f5 = scripts_with_data(M11 / "results_loeuf/current/figures/work/fig5", data / "fig5" / "data", work / "fig5")
    red = work / "redundancy"
    red.mkdir(exist_ok=True)
    for f in ("fig5_full.R", "ed_redundancy.R", "logo_panel.R", "groups.tsv"):
        shutil.copy(M11 / "redundancy" / f, red / f)
    for d in ("corr_all", "logo", "logo_clinvar", "lomo_all"):
        link(res / "redundancy" / d, red / d)
    if run(["Rscript", "fig5_full.R", str(f5), ".", "fig5_full"], red, log, "fig5_full"):
        keep(red / "fig5_full", out / "fig5")
    if run(["Rscript", "ed_redundancy.R", ".", "ed_redundancy"], red, log, "ed_redundancy"):
        keep(red / "ed_redundancy", out / "ed10")

    # Extended Data Fig. 9 (the model's tables are in ed9, or ed10 under the former numbering)
    src = data / "ed9" if (data / "ed9" / "data" / "feature_alone_utility.tsv").exists() else data / "ed10"
    e9 = scripts_with_data(M11 / "results_af/current/figures/work/ed10", src / "data", work / "ed9")
    if run(["Rscript", "ed10.R"], e9, log, "ed10"):
        keep(e9 / "figure", out / "ed9")

    # Supplementary Fig. 12
    s12 = work / "supp12"
    if s12.exists():
        shutil.rmtree(s12)
    shutil.copytree(RC / "figures" / "ed8", s12, ignore=shutil.ignore_patterns("*.png", "*.pdf", "*.log", "*.bak"))
    ref = pd.read_csv(s12 / "data" / "binary_vs_depletion.tsv", sep="\t")
    g = pd.read_csv(res / "binary_bvd" / "genome.tsv", sep="\t").merge(ref[["method", "label"]].drop_duplicates(), on="method")
    assert len(g) == len(ref), (len(g), len(ref))
    g[list(ref.columns)].to_csv(s12 / "data" / "binary_vs_depletion.tsv", sep="\t", index=False)
    if run(["Rscript", "ed9.R"], s12, log, "ed9"):
        keep(s12 / "supplementary_figure_binary_vs_depletion", out / "supp12")
    # Extended Data Fig. 8: the same panels (c, d) under the ordination and the win matrix, which do not depend on
    # the model (ordination fitted on the eight established datasets, gnomAD projected, as the v2.3 image)
    if run(["Rscript", str(HERE / "ed8_4panels.R"), str(s12)], s12, log, "ed8_4panels"):
        keep(s12 / "extended_data_figure_gnomad_4panels_projected", out / "ed8")

    # Supplementary Figs 13, 14
    n6 = work / "results_af" / "supp_figs" / "note6"
    (n6 / "figures").mkdir(parents=True, exist_ok=True)
    shutil.copy(M11 / "results_af/supp_figs/note6/figures/make_note6_figures.R", n6 / "figures" / "make_note6_figures.R")
    link(res / "note6", n6 / "analyses" / "results")
    if run(["Rscript", "make_note6_figures.R"], n6 / "figures", log, "make_note6_figures"):
        keep(n6 / "figures" / "supp_note6_axes", out / "supp13")
        keep(n6 / "figures" / "supp_note6_performance", out / "supp14")

    # Extended Data Figs 3, 4 and Supplementary Fig. 4 (de novo observed / expected)
    spec = importlib.util.spec_from_file_location("prepare_v23", RC / "figures" / "prepare.py")
    prep = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(prep)
    link(HERE / "results" / "denovo_oe" / DENOVO.get(model, "mu_ridge"), work / "rc" / "denovo_oe")
    prep.RC = work / "rc"
    art = shutil.ignore_patterns("*.png", "*.pdf", "*.log", "*.bak*")

    def prepared(name: str) -> Path:
        d = work / name
        if d.exists():
            shutil.rmtree(d)
        shutil.copytree(RC / "figures" / name, d, ignore=art)
        return d

    e3 = prepared("ed3")
    prep.ed3_metrics(e3)
    if run(["Rscript", "ed3_new.R"], e3, log, "ed3_new"):
        keep(e3 / "extended_data_figure3", out / "ed3")

    e4 = prepared("ed4")
    bench = prep.rd(e4 / "data" / "benchmarks.tsv")
    oe = prep.rd(prep.RC / "denovo_oe/bench/results.tsv").filter(
        pl.col("dataset").is_in(["asd_oe_mu", "chd_oe_mu"]) & (pl.col("metric") == "oe@0.95")
        & (pl.col("merge") == "outer")).with_columns(pl.col("dataset").str.strip_suffix("_mu"),
                                                     *(pl.col(c) * pl.col("rho") for c in ("value", "ci_low", "ci_high")))
    assert oe.height == bench.filter(pl.col("dataset").is_in(["asd_oe", "chd_oe"])).height == 36
    prep.wr(pl.concat([bench.filter(~pl.col("dataset").is_in(["asd_oe", "chd_oe"])), oe.select(bench.columns)],
                      how="vertical_relaxed"), e4 / "data" / "benchmarks.tsv")
    if run(["Rscript", "ed4_new.R"], e4, log, "ed4_new"):
        keep(e4 / "extended_data_figure4", out / "ed4")

    s4 = prepared("s4")
    bench = prep.rd(s4 / "data" / "benchmarks.tsv")
    new = prep.rd(data / "supp3" / "data" / "benchmarks.tsv").filter(pl.col("dataset") == "dd_oe")
    assert new.height == bench.filter(pl.col("dataset") == "dd_oe").height == 36
    prep.wr(pl.concat([bench.filter(pl.col("dataset") != "dd_oe"), new.select(bench.columns)], how="vertical_relaxed"),
            s4 / "data" / "benchmarks.tsv")
    if run(["Rscript", "supp2.R"], s4, log, "supp2"):
        keep(s4 / "supplementary_figure_inner_outer", out / "supp4")

    # same script in draw.py
    for src, dst in (("supp6", "supp6"), ("ggym/fig5_top10", "supp15"), ("ggym/fig5_top1", "supp16")):
        keep(HERE / "figures" / model / src, out / dst)
    return log


if __name__ == "__main__":
    for m in sys.argv[1:]:
        problems = draw(m)
        done = sorted(p.stem for p in (HERE / "figures" / m / "v23").glob("*.png"))
        print(f"{m}: {len(done)} figures ({', '.join(done)}); problems: {problems or 'none'}", flush=True)
