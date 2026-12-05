#!/bin/sh
# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# How the benchmark packages were installed (30 Nov 2026), into the user
# library only. Do not use install.packages() on this machine for this: bspm
# is enabled in /etc/R/Rprofile.site and installs CRAN packages system-wide
# through apt (it did so for r-cran-lhs, -reshape2, -statmod, -sitmo, -dqrng
# at 18:21 AWST before it was noticed).
set -e
cd /home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/mint_rerun
mkdir -p tarballs
Rscript -e 'download.packages(c("individual", "malariasimulation", "dust2", "monty", "malariaEquilibrium", "malariaEquilibriumVivax"), destdir = "tarballs", repos = "https://mrc-ide.r-universe.dev", type = "source")'
export MAKEFLAGS=-j4
LIB=/home/nick/R/x86_64-library
for p in tarballs/monty_*.tar.gz tarballs/malariaEquilibrium_*.tar.gz \
         tarballs/malariaEquilibriumVivax_*.tar.gz tarballs/individual_*.tar.gz \
         tarballs/dust2_*.tar.gz tarballs/malariasimulation_*.tar.gz repos/cali; do
  R CMD INSTALL -l "$LIB" "$p"
done
# malariasimple's repo commits Windows build objects (src/*.o, *.dll):
# build from a copy without them
B=$(mktemp -d)
rsync -a --exclude .git repos/malariasimple "$B/"
find "$B/malariasimple/src" -maxdepth 1 \( -name '*.o' -o -name '*.dll' -o -name '*.so' \) -delete
R CMD INSTALL -l "$LIB" "$B/malariasimple"
rm -rf "$B"
