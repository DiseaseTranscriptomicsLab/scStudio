#!/usr/bin/env bash
# Run the benchmark workflow against local Docker containers, the way the README describes local
# use ("Running the App with Docker"): one module container at a time on port 3838, all sharing
# one tokens/ folder. Each step group starts its module, runs run_workflow.R for those steps,
# then removes the container. Memory/CPU of the containers is logged every 2 s in the same
# format as the server log, so merge_memory.R works on it.
#
# Usage (from this folder): ./run_local.sh <seurat.rds> <label> [dea_timeout_seconds]
#   TOKEN=<token> ONLY="DEA SCT" ./run_local.sh ...   continue an existing session, run only some groups
#   DEA_IMAGE=martabica/scstudio-dea:1.6 ./run_local.sh ...  DEA image (default 1.7: fixed memory check)
# Output: results/steps.csv and results/workflow_tokens.csv (as for the server runs),
#         results/local_mem_<label>.csv, results/local_docker_<label>.txt (Docker/host details),
#         results/local_logs_<label>_<module>.txt (container output)
# Sessions are kept in $LOCAL_DIR/tokens.

set -u
rds=$1; label=$2; dea_timeout=${3:-1800}
LOCAL_DIR=${LOCAL_DIR:-/Users/marta/Desktop/re-revision/benchmark/local}
mkdir -p "$LOCAL_DIR"/{tokens,public_datasets,session_data} results
PLATFORM=linux/amd64                     # the images are amd64-only; Apple silicon runs them under emulation
img() { case $1 in             # same images as the server, except DEA (see below)
  DATA) echo martabica/scstudio-selectdata:1.1;;  NORM) echo martabica/scstudio-normalization:1.1;;
  DIMRED) echo martabica/scstudio-dimred:1.1;;    CLUSTER) echo martabica/scstudio-clustering:1.1;;
  DEA) echo ${DEA_IMAGE:-martabica/scstudio-dea:1.7};; esac; }
# 1.7 = 1.6 + the fixed free-memory check in tab_DEA/server.R (SCSTUDIO_DEA_MIN_FREE_GB, default 2 GiB);
# 1.6 waits forever unless memuse reports a free-RAM number >= 20 in whatever unit it picks
URL=http://localhost:3838/
mem="results/local_mem_${label}.csv"

{ echo "## host"; sw_vers; uname -m; sysctl -n machdep.cpu.brand_string hw.ncpu hw.memsize
  echo "## docker"; docker version --format 'client={{.Client.Version}} server={{.Server.Version}} {{.Server.Os}}/{{.Server.Arch}}'
  docker info --format 'CPUs={{.NCPU}} Mem={{.MemTotal}} OS={{.OperatingSystem}}'
  echo "## images (DEA: $(img DEA))"; for m in DATA NORM DIMRED CLUSTER DEA; do
    docker image inspect --format "$m $(img $m) {{.Id}} {{.Architecture}}" "$(img $m)"; done
} >> "results/local_docker_${label}.txt" 2>&1

# memory logger (UTC timestamps, like the server)
[ -f "$mem" ] || echo "time,container,image,cpu,mem_usage,mem_percent" > "$mem"   # append when resuming
( while true; do
    now=$(date -u +%Y-%m-%dT%H:%M:%S)
    docker stats --no-stream --format '{{.ID}},{{.Name}},{{.CPUPerc}},{{.MemUsage}},{{.MemPerc}}' |
    while IFS=, read -r id name cpu m memp; do
      img=$(docker inspect --format '{{.Config.Image}}' "$id" 2>/dev/null)
      case "$img" in *scstudio*) echo "$now,$name,$img,$cpu,\"$m\",$memp";; esac
    done >> "$mem"
    sleep 2
  done ) &
logger=$!
trap 'kill $logger 2>/dev/null; docker rm -f scs_local >/dev/null 2>&1' EXIT

start_module() {   # $1 = module id
  docker rm -f scs_local >/dev/null 2>&1
  docker run -d --name scs_local --platform $PLATFORM -p 3838:3838 \
    -v "$LOCAL_DIR/tokens:/home/app/tokens" -v "$LOCAL_DIR/public_datasets:/home/app/public_datasets" \
    -v "$LOCAL_DIR/session_data:/home/app/session_data" "$(img $1)" >/dev/null || return 1
  for i in $(seq 1 300); do curl -sf -o /dev/null "$URL" && return 0; sleep 1; done
  echo "module $1 did not start"; return 1
}
stop_module() { docker logs scs_local > "results/local_logs_${label}_$1.txt" 2>&1; docker rm -f scs_local >/dev/null; }
run() {            # $1 = module, $2 = steps, $3 = extra args
  start_module "$1" || exit 1
  Rscript run_workflow.R "$rds" "$label" --server=$URL --steps="$2" $3; rc=$?
  stop_module "$1"; return $rc
}

ONLY=${ONLY:-"SCRAN DIMRED CLUSTER DEA SCT"}
want() { case " $ONLY " in *" $1 "*) return 0;; esac; return 1; }
token=${TOKEN:-}
if [ -z "$token" ]; then
  run DATA import "" || exit 1
  token=$(awk -F, -v l="\"$label\"" '$1 == l {t = $3} END {gsub(/"/, "", t); print t}' results/workflow_tokens.csv)
fi
echo "session token: $token"
want SCRAN   && { run NORM    scran          "--token=$token" || exit 1; }
want DIMRED  && { run DIMRED  hvg,pca,umap   "--token=$token" || exit 1; }
want CLUSTER && { run CLUSTER clustering     "--token=$token" || exit 1; }
want DEA     && run DEA dea "--token=$token --timeout=$dea_timeout"
want SCT     && run NORM sct "--token=$token"
echo "done: $label token $token"
