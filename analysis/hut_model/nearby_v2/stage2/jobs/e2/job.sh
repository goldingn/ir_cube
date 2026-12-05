set -u; status=0; mkdir -p fits
Rscript -e "if (!requireNamespace(\"rstan\", quietly = TRUE)) install.packages(\"rstan\", Ncpus = 8); library(rstan); rstan_options(auto_write = TRUE); invisible(stan_model(\"nearby_v2e.stan\"))" > compile.log 2>&1 || exit 1
echo "compiled $(date -u "+%F %T UTC")"
(WARM=1000 DRAWS=1000 ADAPT=0.99 Rscript pod_fit.R  r25w3__NewBussa_Nigeria r25w3__GGDam_Ethopia r25w3__Malanville_Benin r25w3__Mibellon_Cameroon r25w3__VDK_BurkinaFaso base__Lupiro_Tanzania base__Pitoa_Cameroon base__Mabogini_Tanzania base__Elende_Cameroon base__Mayuge_Uganda base__VDK_BurkinaFaso base__Cove_Benin > stream_3.log 2>&1; echo "stream 3 exit $? $(date -u '+%F %T UTC')") &
(WARM=1000 DRAWS=1000 ADAPT=0.99 Rscript pod_fit.R  r25w3__Pitoa_Cameroon r25w3__LowerMoshi_Tanzania r25w3__Muheza_Tanzania r25w3__Tiefora_BurkinaFaso r25w3__Mbe_Cotedivoire r25w3__Cove_Benin base__Tiefora_BurkinaFaso base__Tengrela_BurkinaFaso > stream_4.log 2>&1; echo "stream 4 exit $? $(date -u '+%F %T UTC')") &
wait
grep -q "exit [1-9]" job.log && status=1
exit $status
