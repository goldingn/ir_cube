set -u; status=0; mkdir -p fits ml   # empty directories do not reach the volume through S3
Rscript -e "source(\"pod_common.R\"); rstan_options(auto_write = TRUE); invisible(stan_model(\"joint_v5_nearby.stan\"))" > compile.log 2>&1 || exit 1
echo "compiled $(date -u "+%F %T UTC")"
(Rscript fit.R 1000 2000 2026 phi_region=1 nearby_km=50 nearby_window=0 loc_slope=1 > run_1.log 2>&1; echo "run 1 (fit.R 1000 2000 2026 phi_region=1 nearby_km=50 nearby_window=0 loc_slope=1) exit $? $(date -u '+%F %T UTC')") &
(Rscript fit.R 1000 2000 2026 ell_dual=1 phi_region=1 nearby_km=50 nearby_window=0 loc_slope=1 > run_2.log 2>&1; echo "run 2 (fit.R 1000 2000 2026 ell_dual=1 phi_region=1 nearby_km=50 nearby_window=0 loc_slope=1) exit $? $(date -u '+%F %T UTC')") &
wait
grep -q "exit [1-9]" job.log && status=1
exit $status
