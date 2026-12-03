"""Figures of the expected-count model runs, drawn locally from results/MODEL (fetch.sh) into figures/MODEL.

  ggym/         every figure of `ggym paper` in the tool's layout (fig1-5, ed1-9, supp1-4), from the tables of the run;
                fig5_top10 and fig5_top1 are Fig. 5a-c at the top 10% and 1% (Supplementary Figs 15, 16)
  fig5          Fig. 5 with the redundancy panels (redundancy/fig5_full.R)
  ed10          Extended Data Fig. 10 (redundancy/ed_redundancy.R)
  supp6         the seven additional predictors (figure_extra/supp_fig_extra.R)
  supp12        binary gnomAD versus depletion, whole genome (gnomad_binary_vs_depletion/plot_genome.R)
  supp13, 14    Note 6 axes and performance (note6/figures/make_note6_figures.R)
The manuscript's scripts are run unchanged, in figures/MODEL/_work, on copies of their inputs. Nothing is computed
here: a figure whose tables are missing is skipped and listed.

Usage: python draw.py [MODEL ...]   (default: every model with results)
"""

import json
import shutil
import subprocess
import sys
from pathlib import Path

from geneticsgym.figures import paper_figures as PF

HERE = Path(__file__).resolve().parent
M11 = HERE.parent / "main_2026_11"
MODELS = ["baseline", "plateau_ridge", "sat_ridge", "sat_ridge_strat", "cap_ridge", "cap_ridge_strat"]
ROOTS = {"current": 0.95, "current-top10": 0.9, "current-top1": 0.99}


def rscript(script: Path, *args: str, cwd: Path) -> str | None:
    r = subprocess.run(["Rscript", str(script), *args], cwd=cwd, capture_output=True, text=True)
    (cwd / f"{script.stem}.log").write_text(r.stdout + r.stderr)
    return None if r.returncode == 0 else r.stderr[-400:]


def keep(src_stem: Path, dst_stem: Path) -> None:
    dst_stem.parent.mkdir(parents=True, exist_ok=True)
    for ext in (".png", ".pdf"):
        if src_stem.with_suffix(ext).exists():
            shutil.copy(src_stem.with_suffix(ext), dst_stem.with_suffix(ext))


def ggym_figures(res: Path, fig: Path, log: list[str]) -> None:
    for name, q in ROOTS.items():
        root = res / "paper" / name
        if not root.exists():
            log.append(f"{name}: no results")
            continue
        meta = json.loads((root / "paper.json").read_text()) if (root / "paper.json").exists() else {}
        for fid in (PF.FIGURES if name == "current" else ["fig5"]):
            # the steps that do not depend on the cutoff are links to the top-5% run on the VM; GCS drops them
            for p, s in PF.FIGURES[fid].steps:
                if name != "current" and not (root / p / s).exists():
                    link(res / "paper" / "current" / p / s, root / p / s)
            missing = [f"{p}/{s}" for p, s in PF.FIGURES[fid].steps if not (root / p / s / "run.json").exists()]
            if missing:
                log.append(f"{name} {fid}: steps not done ({', '.join(missing)})")
                continue
            try:
                PF.render(fid, None, root, root / "figures", note=PF.missing_note(fid, meta.get("missing") or {}),
                          n_methods=len(meta.get("methods") or []) or None, q=q)
            except Exception as e:  # noqa: BLE001 - one figure must not stop the others
                log.append(f"{name} {fid}: {str(e)[:300]}")
                continue
            keep(root / "figures" / fid, fig / "ggym" / (fid if name == "current" else f"fig5_{name[8:]}"))


def link(src: Path, dst: Path) -> bool:
    if not src.exists():
        return False
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.is_symlink() or dst.exists():
        dst.unlink()
    dst.symlink_to(src.resolve())
    return True


def custom_figures(res: Path, fig: Path, log: list[str]) -> None:
    work = fig / "_work"
    work.mkdir(parents=True, exist_ok=True)
    shutil.copy(M11 / "figure_font.R", work / "figure_font.R")

    # Fig. 5 and Extended Data Fig. 10
    red = work / "redundancy"
    red.mkdir(exist_ok=True)
    for f in ("fig5_full.R", "ed_redundancy.R", "logo_panel.R", "groups.tsv"):
        shutil.copy(M11 / "redundancy" / f, red / f)
    have = all([link(res / "redundancy" / d, red / d) for d in ("corr_all", "logo", "logo_clinvar", "lomo_all")])
    f5 = res / "paper" / "current" / "figures" / "work" / "fig5"
    if have and (f5 / "fig5.R").exists():
        for script, args, name in (("fig5_full.R", [str(f5), ".", "fig5_full"], "fig5"),
                                   ("ed_redundancy.R", [".", "ed_redundancy"], "ed10")):
            err = rscript(red / script, *args, cwd=red)
            if err:
                log.append(f"{name}: {err}")
            else:
                keep(red / args[-1], fig / name)
    else:
        log.append("fig5, ed10: no redundancy results or no Fig. 5 work folder")

    # Supplementary Fig. 6
    tsv = res / "extra" / "fig5_extra_evaluation" / "results.tsv"
    ex = work / "figure_extra"
    ex.mkdir(exist_ok=True)
    shutil.copy(M11 / "figure_extra" / "supp_fig_extra.R", ex / "supp_fig_extra.R")
    if tsv.exists():
        err = rscript(ex / "supp_fig_extra.R", str(tsv), str(ex), cwd=ex)
        log.append(f"supp6: {err}") if err else keep(ex / "supp_fig_extra", fig / "supp6")
    else:
        log.append("supp6: no results")

    # Supplementary Fig. 12
    bvd = work / "binary_bvd"
    (bvd / "data").mkdir(parents=True, exist_ok=True)
    src = M11 / "side" / "gnomad_binary_vs_depletion"
    shutil.copy(src / "plot_genome.R", bvd / "plot_genome.R")
    shutil.copy(src / "data" / "methods.tsv", bvd / "data" / "methods.tsv")
    if (res / "binary_bvd" / "genome.tsv").exists():
        shutil.copy(res / "binary_bvd" / "genome.tsv", bvd / "data" / "genome.tsv")
        err = rscript(bvd / "plot_genome.R", cwd=bvd)
        log.append(f"supp12: {err}") if err else keep(bvd / "gnomad_binary_vs_depletion_genome", fig / "supp12")
    else:
        log.append("supp12: no results")

    # Supplementary Figs 13, 14
    n6 = work / "note6"
    (n6 / "figures").mkdir(parents=True, exist_ok=True)
    (n6 / "analyses").mkdir(exist_ok=True)
    shutil.copy(M11 / "side" / "note6" / "figures" / "make_note6_figures.R", n6 / "figures" / "make_note6_figures.R")
    if link(res / "note6", n6 / "analyses" / "results") and (res / "note6" / "fig62_quintiles.tsv").exists():
        err = rscript(n6 / "figures" / "make_note6_figures.R", cwd=n6 / "figures")
        if err:
            log.append(f"supp13, supp14: {err}")
        else:
            keep(n6 / "figures" / "supp_note6_axes", fig / "supp13")
            keep(n6 / "figures" / "supp_note6_performance", fig / "supp14")
    else:
        log.append("supp13, supp14: no results")


def main(models: list[str]) -> None:
    for m in models:
        res, fig = HERE / "results" / m, HERE / "figures" / m
        if not (res / "paper" / "current").exists():
            print(f"{m}: no results, skipped")
            continue
        log: list[str] = []
        ggym_figures(res, fig, log)
        custom_figures(res, fig, log)
        (fig / "draw.log").write_text("\n".join(log) + "\n")
        done = sorted(p.relative_to(fig).as_posix() for p in fig.rglob("*.png") if "_work" not in p.parts)
        print(f"{m}: {len(done)} figures; not drawn: {log or 'none'}", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:] or MODELS)
