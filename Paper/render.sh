#!/usr/bin/env bash
# Produces the figures of the manuscript from the tables of this folder.
#
#   ./render.sh fig4            Fig. 4
#   ./render.sh ed3 supp12      Extended Data Fig. 3 and Supplementary Fig. 12
#   ./render.sh all             every figure
#
# Each figure is written beside its script, as PNG and PDF (the file is printed). RSCRIPT replaces the Rscript
# command, for example to draw in the image of ../docker/figures.Dockerfile.
set -euo pipefail
cd "$(dirname "$0")"
RSCRIPT=${RSCRIPT:-Rscript}

ALL="fig1 fig2 fig3 fig4 fig5 ed1 ed2 ed3 ed4 ed5 ed6 ed7 ed8 ed9 ed10 \
supp1 supp2 supp3 supp4 supp5 supp6 supp7 supp8 supp9 supp10 supp11 supp12 supp13 supp14 supp15 supp16"

# run FOLDER OUTPUT_STEM SCRIPT [ARG ...]
run() {
  local dir=$1 out=$2
  shift 2
  (cd "$dir" && $RSCRIPT "$@")
  echo "wrote $dir/$out.png"
}

render() {
  case "$1" in
    fig1)   run Figure1 figure1_new fig1_new.R ;;
    fig2)   run Figure2 figure2_vertical fig2_vertical.R ;;
    fig3)   run Figure3 figure3 fig3.R ;;
    fig4)   run Figure4 fig4_nature fig4_nature.R ;;
    fig5)   run Figure5 fig5_full fig5_full.R . . fig5_full ;;
    ed1)    run ExtendedDataFigure1 extended_data_figure1_no_gnomad ed1_new.R ;;
    ed2)    run ExtendedDataFigure2 clinvar_bias ed2_new.R ;;
    ed3)    run ExtendedDataFigure3 extended_data_figure3 ed3_new.R ;;
    ed4)    run ExtendedDataFigure4 extended_data_figure4 ed4_new.R ;;
    ed5)    run ExtendedDataFigure5 ed5_compact ed5_compact.R ;;
    ed6)    run ExtendedDataFigure6 extended_data_figure6 ed7.R ;;
    ed7)    run ExtendedDataFigure7 ed7_new ed7_new.R ;;
    ed8)    run ExtendedDataFigure8 extended_data_figure_gnomad_4panels_projected ed8_4panels.R . ;;
    ed9)    run ExtendedDataFigure9 figure ed9_features.R ;;
    ed10)   run ExtendedDataFigure10 ed_redundancy ed_redundancy.R . ed_redundancy ;;
    supp1)  run SupplementaryFigure1 supplementary_figure_coverage supp4.R ;;
    supp2)  run SupplementaryFigure2 extended_data_figure7 ed8.R ;;
    supp3)  run SupplementaryFigure3 extended_data_figure2 ed2.R ;;
    supp4)  run SupplementaryFigure4 supplementary_figure_inner_outer supp2.R ;;
    supp5)  run SupplementaryFigure5 supplementary_figure_h2h_no_gnomad supp3.R --no-gnomad ;;
    supp6)  run SupplementaryFigure6 supp_fig_extra supp_fig_extra.R ;;
    supp7)  run SupplementaryFigure7 figure2 fig2.R ;;
    supp8)  run SupplementaryFigure8 figure2 fig2.R ;;
    supp9)  run SupplementaryFigure9 s9_new s9_new.R ;;
    supp10) run SupplementaryFigure10 supplementary_figure_clinvar make_figure.R ;;
    supp11) run SupplementaryFigure11 supplementary_figure_matching make_figure.R ;;
    supp12) run ExtendedDataFigure8 supplementary_figure_binary_vs_depletion ed9.R ;;
    supp13) run SupplementaryFigure13 supp_note6_axes make_note6_figures.R ;;
    supp14) run SupplementaryFigure13 supp_note6_performance make_note6_figures.R ;;
    supp15) run SupplementaryFigure15 figure fig5.R ;;
    supp16) run SupplementaryFigure16 figure fig5.R ;;
    *) echo "unknown figure: $1 (one of: $ALL, all)" >&2; exit 2 ;;
  esac
}

[ $# -gt 0 ] || { sed -n '2,9p' "$0" | cut -c3-; exit 2; }
for fig in "$@"; do
  if [ "$fig" = all ]; then for f in $ALL; do render "$f"; done; else render "$fig"; fi
done
