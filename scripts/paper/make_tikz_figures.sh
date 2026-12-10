#!/usr/bin/env bash
# Figures 1, 3 and 4 of the paper (TikZ schematics) as stand-alone PDFs, with the TikZ libraries and macros of the paper.
# Usage from the repository root: bash scripts/paper/make_tikz_figures.sh [OUTDIR]   (default results/paper/figures)
# Requires pdflatex with the standalone, amsmath, amssymb, bm, xcolor and tikz packages.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
OUT="$(mkdir -p "${1:-results/paper/figures}" && cd "${1:-results/paper/figures}" && pwd)"
BUILD="$(mktemp -d)"
LIBS="patterns,arrows.meta,decorations.pathmorphing,positioning,fit,backgrounds,calc,shapes.geometric"
for pair in "1:problem" "3:flowchart" "4:procedure"; do
  n="${pair%%:*}"; src="${pair#*:}"
  cp "$HERE/tikz/$src.tex" "$BUILD/fig${n}_body.tex"
  cat > "$BUILD/fig$n.tex" <<EOF
\\documentclass[12pt,border=0pt]{standalone}
\\usepackage{amsmath,amssymb,bm,xcolor,tikz}
\\usetikzlibrary{$LIBS}
\\newcommand{\\ii}{\\mathrm{i}}
\\newcommand{\\dd}{\\mathrm{d}}
\\newcommand{\\vect}[1]{\\bm{#1}}
\\begin{document}
\\mbox{\\input{fig${n}_body}}
\\end{document}
EOF
  (cd "$BUILD" && pdflatex -interaction=nonstopmode -halt-on-error "fig$n.tex" > /dev/null)
  cp "$BUILD/fig$n.pdf" "$OUT/Figure_$n.pdf"
  echo "wrote $OUT/Figure_$n.pdf"
done
rm -rf "$BUILD"
