set -u; status=0; threads=${RUNPOD_CPU_COUNT:-$(nproc)}
mkdir -p b3_biosites && cp *.R b3_biosites/ && ln -sfn ../data b3_biosites/data
(cd b3_biosites && Rscript fit.R 2000 2000 30 60 101 $threads bioassay_sites > fit.log 2>&1) || status=1
echo "b3_biosites ended $(date -u '+%F %T UTC')"
mkdir -p b5_abs && cp *.R b5_abs/ && ln -sfn ../data b5_abs/data
(cd b5_abs && Rscript fit.R 2000 2000 30 60 101 $threads abs_scales > fit.log 2>&1) || status=1
echo "b5_abs ended $(date -u '+%F %T UTC')"
exit $status
