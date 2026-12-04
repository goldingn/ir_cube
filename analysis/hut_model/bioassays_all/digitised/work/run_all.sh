#!/bin/sh
# Re-run every read and the annotated crops (run inside digitised/work/). Inputs: the local PDFs in
# review_artifact/pdf and two public figure images downloaded 1 Dec 2026 (kept here):
#   sanou2026_published_Fig2.png  https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs41598-026-71491-5/MediaObjects/41598_2026_71491_Fig2_HTML.png
#   oruni2024_Fig4_full.png       https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs41598-024-83689-6/MediaObjects/41598_2024_83689_Fig4_HTML.png
set -e
PDF=../../../review_artifact/pdf
pdftocairo -svg -f 6 -l 6 $PDF/agbevo2025.pdf agbevo2025_p6.svg
python3 agbevo2025_fig2.py . agbevo2025_p6.svg > agbevo2025_fig2.csv
pdftoppm -f 6 -l 6 -r 300 -png $PDF/agbevo2025.pdf agb25p6
Rscript agb25_raster.R
pdfimages -f 12 -l 12 -png $PDF/agbevo2024.pdf agb24
Rscript agb24_fig7.R
pdfimages -f 7 -l 9 -png $PDF/sanou2026.pdf san
Rscript sanou_fig2.R san-003.png preprint 3 7
Rscript sanou_fig2.R sanou2026_published_Fig2.png published 5 13
Rscript oruni_fig4.R 2>/dev/null
Rscript make_crops.R 2>/dev/null
python3 ../build_digitised.py
