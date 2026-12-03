# Figures of the manuscript

One folder per figure. Each folder holds the R script that produces the figure, the helpers it sources and, in
`data/` (or beside the script), the tables it reads. Nothing else is needed: no data bundle, no network.

```bash
./render.sh fig4            # Fig. 4
./render.sh ed3 supp12      # Extended Data Fig. 3 and Supplementary Fig. 12
./render.sh all             # every figure
```

The figure is written beside its script, as PNG and PDF. R packages: `data.table`, `ggplot2`, `patchwork`,
`ggrepel`, `readr`, `dplyr`, `tidyr`, `forcats`, `scales`, `ggnewscale`, `dendextend`. Text is set in Helvetica
(or the font that fontconfig substitutes for it). `RSCRIPT=... ./render.sh fig4` replaces the `Rscript` command,
for example to draw in the image of [`docker/figures.Dockerfile`](../docker/figures.Dockerfile) (add `dendextend`
for Fig. 5).

## Where each figure is

| Figure | Folder | Script | Output |
|---|---|---|---|
| Fig. 1 | `Figure1` | `fig1_new.R` | `figure1_new` |
| Fig. 2 | `Figure2` | `fig2_vertical.R` | `figure2_vertical` |
| Fig. 3 | `Figure3` | `fig3.R` | `figure3` |
| Fig. 4 | `Figure4` | `fig4_nature.R` (panels a, b, e, f computed by `fig4.R`) | `fig4_nature` |
| Fig. 5 | `Figure5` | `fig5_full.R` (panels a–c computed by `fig5.R`) | `fig5_full` |
| Extended Data Fig. 1 | `ExtendedDataFigure1` | `ed1_new.R` | `extended_data_figure1_no_gnomad` |
| Extended Data Fig. 2 | `ExtendedDataFigure2` | `ed2_new.R` | `clinvar_bias` |
| Extended Data Fig. 3 | `ExtendedDataFigure3` | `ed3_new.R` | `extended_data_figure3` |
| Extended Data Fig. 4 | `ExtendedDataFigure4` | `ed4_new.R` | `extended_data_figure4` |
| Extended Data Fig. 5 | `ExtendedDataFigure5` | `ed5_compact.R` | `ed5_compact` |
| Extended Data Fig. 6 | `ExtendedDataFigure6` | `ed7.R` | `extended_data_figure6` |
| Extended Data Fig. 7 | `ExtendedDataFigure7` | `ed7_new.R` | `ed7_new` |
| Extended Data Fig. 8 | `ExtendedDataFigure8` | `ed8_4panels.R` (panels drawn by `ed9.R`) | `extended_data_figure_gnomad_4panels_projected` |
| Extended Data Fig. 9 | `ExtendedDataFigure9` | `ed9_features.R` | `figure` |
| Extended Data Fig. 10 | `ExtendedDataFigure10` | `ed_redundancy.R` | `ed_redundancy` |
| Supplementary Fig. 1 | `SupplementaryFigure1` | `supp4.R` | `supplementary_figure_coverage` |
| Supplementary Fig. 2 | `SupplementaryFigure2` | `ed8.R` | `extended_data_figure7` |
| Supplementary Fig. 3 | `SupplementaryFigure3` | `ed2.R` | `extended_data_figure2` |
| Supplementary Fig. 4 | `SupplementaryFigure4` | `supp2.R` | `supplementary_figure_inner_outer` |
| Supplementary Fig. 5 | `SupplementaryFigure5` | `supp3.R --no-gnomad` | `supplementary_figure_h2h_no_gnomad` |
| Supplementary Fig. 6 | `SupplementaryFigure6` | `supp_fig_extra.R` | `supp_fig_extra` |
| Supplementary Fig. 7 | `SupplementaryFigure7` | `fig2.R` | `figure2` |
| Supplementary Fig. 8 | `SupplementaryFigure8` | `fig2.R` | `figure2` |
| Supplementary Fig. 9 | `SupplementaryFigure9` | `s9_new.R` | `s9_new` |
| Supplementary Fig. 10 | `SupplementaryFigure10` | `make_figure.R` | `supplementary_figure_clinvar` |
| Supplementary Fig. 11 | `SupplementaryFigure11` | `make_figure.R` | `supplementary_figure_matching` |
| Supplementary Fig. 12 | `ExtendedDataFigure8` | `ed9.R` | `supplementary_figure_binary_vs_depletion` |
| Supplementary Fig. 13 | `SupplementaryFigure13` | `make_note6_figures.R` | `supp_note6_axes` |
| Supplementary Fig. 14 | `SupplementaryFigure13` | `make_note6_figures.R` | `supp_note6_performance` |
| Supplementary Fig. 15 | `SupplementaryFigure15` | `fig5.R` | `figure` |
| Supplementary Fig. 16 | `SupplementaryFigure16` | `fig5.R` | `figure` |

Several scripts keep the name they had in an earlier draft, when the figures were numbered differently (for example
`ed7.R` produces Extended Data Fig. 6). The first lines of each script give the figure it produces now; the table
above and `render.sh` are the reference.

## Where the tables come from

The tables were computed with `ggym` on the data bundle, then copied here.

- **`ggym paper`** ([README § 10](../README.md#10-reproducing-the-manuscript)) runs the benchmark, comparison,
  decomposition, multiverse, feature and CHIVES steps of the tool and writes one table per panel. Most panels read
  these tables, at the top 5% of scores; Supplementary Figs 7, 8, 9, 15 and 16 read the same tables at the top 10%
  and 1% (`ggym paper --q 0.90`, `--q 0.99`).
- **`pipeline/`** holds, as they were run, the scripts of the analyses that `ggym paper` does not cover and the
  scripts that assembled the tables of a figure from several runs. Their paths are those of the machines they ran on.

| Figure | Scripts (paths inside `pipeline/`) |
|---|---|
| Figs 1, 2; Extended Data Figs 1–5, 7, 8; Supplementary Figs 4, 5, 7–9 | `reorg/prepare.py` (selects the datasets and panels of each figure) |
| Fig. 4c,d | `t1_feature_alone.py` and `t3_summary.py`, kept in `Figure4/`, on the tables of `models_2026_12/vm/payload/note6/analyses/c1_main_corr.py` |
| Fig. 5d,e; Extended Data Fig. 10 | `models_2026_12/vm/payload/redundancy/` (`corr_all.py`, `logo_eval.py`, `lomo_all_q.py`; `vm/queue/40_redundancy.sh`) |
| Extended Data Figs 3d,e and 4 (observed / expected de novo counts); Supplementary Fig. 4 | `models_2026_12/vm/payload/denovo/` (`vm/queue/80_denovo.sh`), `models_2026_12/draw_v23.py` |
| Extended Data Fig. 5c | `models_2026_12/vm/payload/geneboot/decompose_boot.py`, `models_2026_12/draw_ed5_gene_boot.py` |
| Extended Data Fig. 8c,d; Supplementary Fig. 12 | `models_2026_12/vm/payload/side/compute_genome.py` |
| Extended Data Fig. 9b | `models_2026_12/ed9_features/feature_alone_cohorts.py` |
| Supplementary Fig. 6 | `models_2026_12/vm/payload/side/extra18.py` (`vm/queue/50_extra.sh`) |
| Supplementary Fig. 11 | `matching/analysis.py` |
| Supplementary Figs 13, 14 | `models_2026_12/vm/payload/note6/analyses/` (`c1_main_corr.py`, `c2_note6.py`) |

The tables of Supplementary Fig. 10 come from the ClinVar experiments of Supplementary Note 4, named at the top of
its script; that code is not in this repository.

`models_2026_12/vm/queue/` lists the stages in the order they ran (`30_paper.sh` is the `ggym paper` call), and
`models_2026_12/vm/payload/tests/` and `v3side/` hold the statistical tests quoted in the text.

## `ggym paper` and this folder

`ggym paper` recomputes the tables from the bundle and draws them with the scripts of
`src/geneticsgym/figures/paper`. This folder holds the figures as they appear in the manuscript, whose final layout
rearranges those panels and adds the analyses of `pipeline/`.
