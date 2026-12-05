set -u; status=0; mkdir -p fits ml   # empty directories do not reach the volume through S3
Rscript -e "source(\"pod_common.R\"); rstan_options(auto_write = TRUE); invisible(stan_model(\"joint_v5_nearby.stan\"))" > compile.log 2>&1 || exit 1
echo "compiled $(date -u "+%F %T UTC")"
(Rscript stepping_stone.R 20 500 600 3000 drop_pbo=1 pyr_form=3 nearby_km=50 nearby_window=0 loc_slope=1 > run_1.log 2>&1; echo "run 1 (stepping_stone.R 20 500 600 3000 drop_pbo=1 pyr_form=3 nearby_km=50 nearby_window=0 loc_slope=1) exit $? $(date -u '+%F %T UTC')") &
wait
grep -q "exit [1-9]" job.log && status=1
exit $status
