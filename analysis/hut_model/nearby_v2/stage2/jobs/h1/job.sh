set -u; status=0; mkdir -p fits
Rscript -e "if (!requireNamespace(\"rstan\", quietly = TRUE)) install.packages(\"rstan\", Ncpus = 8); library(rstan); rstan_options(auto_write = TRUE); invisible(stan_model(\"joint_nb.stan\"))" > compile.log 2>&1 || exit 1
echo "compiled $(date -u "+%F %T UTC")"
( Rscript pod_fit.R nb0 > run_nb0.log 2>&1; echo "fit nb0 exit $? $(date -u '+%F %T UTC')") &
( Rscript pod_fit.R nb25w3 > run_nb25w3.log 2>&1; echo "fit nb25w3 exit $? $(date -u '+%F %T UTC')") &
wait
grep -q "exit [1-9]" job.log && status=1
exit $status
