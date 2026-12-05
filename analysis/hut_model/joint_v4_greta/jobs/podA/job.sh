set -u; status=0; threads=${RUNPOD_CPU_COUNT:-$(nproc)}
mkdir -p b0_base && cp *.R b0_base/ && ln -sfn ../data b0_base/data
(cd b0_base && Rscript fit.R 2000 2000 30 60 101 $threads none > fit.log 2>&1) || status=1
echo "b0_base ended $(date -u '+%F %T UTC')"
mkdir -p b2_bgsites && cp *.R b2_bgsites/ && ln -sfn ../data b2_bgsites/data
(cd b2_bgsites && Rscript fit.R 2000 2000 30 60 101 $threads background_sites > fit.log 2>&1) || status=1
echo "b2_bgsites ended $(date -u '+%F %T UTC')"
mkdir -p b4_exptrials && cp *.R b4_exptrials/ && ln -sfn ../data b4_exptrials/data
(cd b4_exptrials && Rscript fit.R 2000 2000 30 60 101 $threads exposure_trials > fit.log 2>&1) || status=1
echo "b4_exptrials ended $(date -u '+%F %T UTC')"
exit $status
