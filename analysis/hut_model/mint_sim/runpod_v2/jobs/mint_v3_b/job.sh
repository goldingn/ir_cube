# malariasimulation design_v3full.csv (mint_sim/design_v3.R; retention from the design): the burn-in groups in queue.txt, WORKERS at a time, each
# Rscript run_malsim_group.R results/design_v3full.csv <burn_in> malariasimulation_v3; two passes (the second retries
# failures; finished branches are skipped). malariasimulation 3.0.1 and its dependencies from lib.tar.gz (the Linux
# box's installed builds, R 4.6.1, Ubuntu noble), checked before the run.
set -u
JOB=$(pwd); export JOB
export HUT_DIR=/workspace/mint_v2/code/hut_model HUT_OUT=/workspace/mint_v2/checks MINT_STATE_DIR=/root/state
mkdir -p /root/lib /root/state logs
tar xzf /workspace/mint_v2/lib.tar.gz -C /root/lib || exit 1
export R_LIBS=/root/lib
Rscript -e 'v <- as.character(packageVersion("malariasimulation")); s <- packageDescription("malariasimulation")$RemoteSha;
  cat("malariasimulation", v, s, "from", find.package("malariasimulation"), "; R", R.version.string, "\n");
  stopifnot(v == "3.0.1", s == "d315a6c85e7a1805a63cde38b4b2f626ac923b2d")' || exit 1
WORKERS=${WORKERS:-${RUNPOD_CPU_COUNT:-$(nproc)}}   # nproc is 1 in the pod container
cd "$HUT_OUT/mint_sim"
for pass in 1 2; do
  echo "$(date -u '+%F %T UTC') pass $pass, $WORKERS workers, $(wc -l < "$JOB/queue.txt") burn-ins"
  xargs -P "$WORKERS" -I{} sh -c \
    "Rscript '$HUT_DIR/mint_sim/run_malsim_group.R' results/design_v3full.csv '{}' malariasimulation_v3 >> '$JOB/logs/{}.log' 2>&1 || echo 'FAILED {} pass $pass' >> '$JOB/failures.txt'" \
    < "$JOB/queue.txt"
done
n=$(ls results/malariasimulation_v3/runs | wc -l)
echo "$(date -u '+%F %T UTC') done; $n runs in results/malariasimulation_v3/runs"
# fail if any burn-in of this queue lacks a branch
Rscript -e 'd <- read.csv("results/design_v3full.csv"); q <- readLines(file.path(Sys.getenv("JOB"), "queue.txt"));
  r <- d$run[d$burn_in %in% q]; miss <- r[!file.exists(file.path("results/malariasimulation_v3/runs", paste0(r, ".rds")))];
  cat(length(r) - length(miss), "of", length(r), "runs of this queue done\n"); if (length(miss)) { print(head(miss)); quit(status = 1) }'
