# The simulations on RunPod CPU pods (32 vCPU, image ghcr.io/goldingn/ir_cube-runpod:latest, network volume
# ir-cube-greta at /workspace), one job per pod; 3 pods ran the 320 burn-ins in about 3 hours. Staged on the volume by
# hand: this repository's analysis/hut_model folder as /workspace/sim/code/hut_model; the design (design.R) as
# /workspace/sim/out/sim/design.csv; the R library tarball /workspace/sim/lib.tar.gz (malariasimulation 3.0.1 and its
# dependencies, the Linux box's installed builds, R 4.6.1, Ubuntu noble); and each job's folder
# /workspace/sim/jobs/<name>/ with this file and its queue.txt (queues/pod_<n>.txt: the burn-ins each pod ran). The
# pod's start command is pod_run.sh <name>; fetch.sh copies the results back.
# This job runs the burn-ins in queue.txt, WORKERS at a time (Rscript run_burn_in.R <burn_in>); two passes (the second
# retries failures; finished branches are skipped), then fails if any of its runs is missing.
set -u
JOB=$(pwd); export JOB
export HUT_DIR=/workspace/sim/code/hut_model HUT_OUT=/workspace/sim/out MINT_STATE_DIR=/root/state
mkdir -p /root/lib /root/state logs
tar xzf /workspace/sim/lib.tar.gz -C /root/lib || exit 1
export R_LIBS=/root/lib
Rscript -e 'v <- as.character(packageVersion("malariasimulation")); s <- packageDescription("malariasimulation")$RemoteSha;
  cat("malariasimulation", v, s, "from", find.package("malariasimulation"), "; R", R.version.string, "\n");
  stopifnot(v == "3.0.1", s == "d315a6c85e7a1805a63cde38b4b2f626ac923b2d")' || exit 1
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
