#!/bin/bash
# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# fetch PMC full-text XML from NCBI efetch (fallback Europe PMC) and convert to text
cd /home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/va/newer_pyr
for p in "$@"; do
  if [ -s txt/$p.txt ]; then continue; fi
  n=${p#PMC}
  curl -s -m 90 "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=$n&rettype=xml" -o xml/$p.xml
  if ! grep -q "<body" xml/$p.xml; then
    curl -s -m 120 "https://www.ebi.ac.uk/europepmc/webservices/rest/$p/fullTextXML" -o xml/$p.xml
  fi
  python3 search/jats2txt.py xml/$p.xml > txt/$p.txt 2> txt/$p.err || echo "FAIL $p"
  grep -q "<body" xml/$p.xml || echo "NOBODY $p"
  sleep 0.5
done
