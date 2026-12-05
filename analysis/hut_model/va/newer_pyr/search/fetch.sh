#!/bin/bash
# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# fetch Europe PMC full-text XML for each PMCID and convert to text
cd /home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/va/newer_pyr
for p in "$@"; do
  if [ -s txt/$p.txt ]; then continue; fi
  if [ -s ../lit/txt/$p.txt ] && [ $(wc -c < ../lit/txt/$p.txt) -gt 5000 ]; then cp ../lit/txt/$p.txt txt/$p.txt; continue; fi
  for a in 1 2; do
    curl -s -m 120 "https://www.ebi.ac.uk/europepmc/webservices/rest/$p/fullTextXML" -o xml/$p.xml
    if head -c 300 xml/$p.xml | grep -q "<article"; then break; fi
    sleep 3
  done
  python3 ../lit/jats2txt.py xml/$p.xml > txt/$p.txt 2> txt/$p.err || echo "FAIL $p"
done
