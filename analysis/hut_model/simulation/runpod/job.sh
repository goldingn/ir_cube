# The simulations on RunPod CPU pods (32 vCPU, image ghcr.io/goldingn/ir_cube-runpod:latest, network volume at
# /workspace): pod POD of N_PODS runs the burn-ins whose position in the design (design.csv, in its order) is POD
# modulo N_PODS, WORKERS at a time (Rscript run_burn_in.R <burn_in>); two passes (the second retries failures; finished
# branches are skipped), then it fails if any of its runs is missing. Each burn-in has its own seeds, so the results do
# not depend on how the burn-ins are split between pods. Staged on the volume:
#   /workspace/sim/code/hut_model   this repository's analysis/hut_model folder
#   /workspace/sim/out/sim/design.csv   the design (design.R)
#   /workspace/sim/lib.tar.gz   an R library for the pod's R (4.6.1, Ubuntu noble) holding malariasimulation 3.0.1 at
#       commit d315a6c85e7a1805a63cde38b4b2f626ac923b2d and its dependencies, built with
#       remotes::install_github("mrc-ide/malariasimulation@d315a6c85e7a1805a63cde38b4b2f626ac923b2d", lib = <folder>)
#       and packed with tar czf from inside <folder>
#   /workspace/sim/jobs/<name>/job.sh   this file, one folder per pod
# Pod start command: POD=<p> N_PODS=<n> bash /workspace/sim/code/hut_model/runpod/pod_run.sh /workspace/sim/jobs/<name>
# (4 pods of 32 vCPU ran the 320 burn-ins with 48 nets each). simulation/runpod/fetch.sh copies the results back.
set -u
JOB=$(pwd); export JOB
export HUT_DIR=/workspace/sim/code/hut_model HUT_OUT=/workspace/sim/out SIM_STATE_DIR=/root/state
mkdir -p /root/lib /root/state logs
tar xzf /workspace/sim/lib.tar.gz -C /root/lib || exit 1
export R_LIBS=/root/lib
Rscript -e 'v <- as.character(packageVersion("malariasimulation")); s <- packageDescription("malariasimulation")$RemoteSha;
  cat("malariasimulation", v, s, "from", find.package("malariasimulation"), "; R", R.version.string, "\n");
  stopifnot(v == "3.0.1", s == "d315a6c85e7a1805a63cde38b4b2f626ac923b2d")' || exit 1
Rscript -e 'b <- unique(read.csv(file.path(Sys.getenv("HUT_OUT"), "sim/design.csv"))$burn_in);
  writeLines(b[seq_along(b) %% as.integer(Sys.getenv("N_PODS")) == as.integer(Sys.getenv("POD")) %% as.integer(Sys.getenv("N_PODS"))],
             file.path(Sys.getenv("JOB"), "queue.txt"))' || exit 1
WORKERS=${WORKERS:-${RUNPOD_CPU_COUNT:-$(nproc)}}   # nproc is 1 in the pod container
for pass in 1 2; do
  echo "$(date -u '+%F %T UTC') pass $pass, $WORKERS workers, $(wc -l < "$JOB/queue.txt") burn-ins"
  xargs -P "$WORKERS" -I{} sh -c \
    "Rscript '$HUT_DIR/simulation/run_burn_in.R' '{}' >> '$JOB/logs/{}.log' 2>&1 || echo 'FAILED {} pass $pass' >> '$JOB/failures.txt'" \
    < "$JOB/queue.txt"
done
runs=$HUT_OUT/sim/runs
echo "$(date -u '+%F %T UTC') done; $(ls "$runs" | wc -l) runs in $runs"
Rscript -e 'd <- read.csv(file.path(Sys.getenv("HUT_OUT"), "sim/design.csv")); q <- readLines(file.path(Sys.getenv("JOB"), "queue.txt"));
  r <- d$run[d$burn_in %in% q]; miss <- r[!file.exists(file.path(Sys.getenv("HUT_OUT"), "sim/runs", paste0(r, ".rds")))];
  cat(length(r) - length(miss), "of", length(r), "runs of this queue done\n"); if (length(miss)) { print(head(miss)); quit(status = 1) }'
