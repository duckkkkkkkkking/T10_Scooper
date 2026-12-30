#!/bin/bash
# Discover the partition for the preferred host, selecting CPU resources only.
set -eo pipefail
export CFD_STORE="${CFD_STORE:-$PWD/.cfd}"
mkdir -p "$CFD_STORE"/{logs,runs,plans}
sinfo -o '%P %a %t %c %m %G %D' >&2
squeue -u "$USER" -o "%.18i %j %t %M %R" | sed -n "1,8p" >&2
sinfo -p 9950x -h -o "%t %C" >&2 || true
scontrol show node 9950x | grep RealMemory >&2 || true
pref=${CFD_HOST:-x99-01}
target=$(scontrol show nodes -o | awk -v host="$pref" '$0 ~ ("NodeHostName="host" ") {split($1,a,"=");print a[2]}')
read -r part host < <(sinfo -N -h -o '%P %N %a %t %C %m' | awk -v h="$target" '
    $1 !~ /^(admin|gpu)/ && $3=="up" && $4~/^(idle|mix|alloc)/ && $6>=2048 {
    split($5,c,"/");gsub(/\*/,"",$1); print ($2==h?1000:0)+c[2],$1,$2}' |
    sort -nrk1 | awk 'NR==1 {print $2,$3}')
[[ -n "$part" ]] || exit 1
ranks=${RANKS:-1}
limit=$(( ${MAX_PARALLEL:-32} / ranks ))
[[ $limit -gt 0 ]] || exit 2
args=()
if [[ -n "${AFTER:-}" ]]; then args+=(--dependency="afterok:$AFTER" --kill-on-invalid-dep=yes); fi
if [[ -n "${COUNT:-}" ]]; then args+=(--array="0-$((COUNT-1))%$limit"); fi
export HPC_OVERFLOW=0
sbatch --parsable -p "$part" -N1 -w "$host" --time="${WALLTIME:-00:35:00}" --cpus-per-task=1 --mem="${MEM:-2G}" -n "$ranks" -J "T10-${JOB:-foam}" -o "$CFD_STORE/logs/%A_%a.log" "${args[@]}" "$@"
