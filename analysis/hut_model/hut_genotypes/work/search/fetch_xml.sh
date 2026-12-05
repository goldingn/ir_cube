#!/bin/bash
# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
cd /home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/hut_genotypes/work/search
while read id; do
  [ -s "xml/$id.xml" ] && continue
  curl -s --max-time 60 "https://www.ebi.ac.uk/europepmc/webservices/rest/$id/fullTextXML" -o "xml/$id.xml"
  sleep 0.3
done < pmcids.txt
echo done
