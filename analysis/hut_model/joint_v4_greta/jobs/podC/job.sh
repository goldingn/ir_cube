set -u; status=0; threads=${RUNPOD_CPU_COUNT:-$(nproc)}
mkdir -p L05_10 && cp *.R L05_10/ && ln -sfn ../data L05_10/data
(cd L05_10 && Rscript fit.R 2000 2000 5 10 101 $threads none > fit.log 2>&1) || status=1
echo "L05_10 ended $(date -u '+%F %T UTC')"
mkdir -p L10_20 && cp *.R L10_20/ && ln -sfn ../data L10_20/data
(cd L10_20 && Rscript fit.R 2000 2000 10 20 101 $threads none > fit.log 2>&1) || status=1
echo "L10_20 ended $(date -u '+%F %T UTC')"
mkdir -p L20_40 && cp *.R L20_40/ && ln -sfn ../data L20_40/data
(cd L20_40 && Rscript fit.R 2000 2000 20 40 101 $threads none > fit.log 2>&1) || status=1
echo "L20_40 ended $(date -u '+%F %T UTC')"
mkdir -p L40_80 && cp *.R L40_80/ && ln -sfn ../data L40_80/data
(cd L40_80 && Rscript fit.R 2000 2000 40 80 101 $threads none > fit.log 2>&1) || status=1
echo "L40_80 ended $(date -u '+%F %T UTC')"
exit $status
