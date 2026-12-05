set -u; status=0; mkdir -p fits
Rscript -e "if (!requireNamespace(\"rstan\", quietly = TRUE)) install.packages(\"rstan\", Ncpus = 8); library(rstan); rstan_options(auto_write = TRUE); invisible(stan_model(\"nearby_v2e.stan\"))" > compile.log 2>&1 || exit 1
echo "compiled $(date -u "+%F %T UTC")"
(WARM=1000 DRAWS=1000 ADAPT=0.99 Rscript pod_fit.R  r25w3__full r25w3__Mabogini_Tanzania r25w3__Elende_Cameroon r25w3__Mayuge_Uganda r25w3__Zeneti_Tanzania base__NewBussa_Nigeria base__Tiassale_Cotedivoire base__Malanville_Benin base__Kolokope_Togo base__ZaKpota_Benin base__Zeneti_Tanzania > stream_1.log 2>&1; echo "stream 1 exit $? $(date -u '+%F %T UTC')") &
(WARM=1000 DRAWS=1000 ADAPT=0.99 Rscript pod_fit.R  r25w3__Lupiro_Tanzania r25w3__Tiassale_Cotedivoire r25w3__Kolokope_Togo r25w3__ZaKpota_Benin r25w3__Tengrela_BurkinaFaso base__full base__GGDam_Ethopia base__LowerMoshi_Tanzania base__Muheza_Tanzania base__Mibellon_Cameroon base__Mbe_Cotedivoire > stream_2.log 2>&1; echo "stream 2 exit $? $(date -u '+%F %T UTC')") &
wait
grep -q "exit [1-9]" job.log && status=1
exit $status
