#!/bin/bash
# Login-side orchestration only. Analysis, CAD, tests and all solves run inside Slurm.
set -eo pipefail
cd "$(dirname "$0")/../.."
export CFD_STORE="${CFD_STORE:-$PWD/.cfd}"
export MAX_PARALLEL="${MAX_PARALLEL:-32}"
mkdir -p "$CFD_STORE"/{logs,runs,plans}
mkdir -p results/{baseline,ablation,figures,thermal,optimization}
submit_and_wait() {
    local id tries step state
    for tries in 1 2; do
        id=$(cfd/scripts/submit.sh "$@")
        id=${id%%;*}
        [[ $id =~ ^[0-9]+$ ]] || exit 2
        echo "$id $JOB" | tee -a "$CFD_STORE/jobs"
        while [[ -n $(squeue -j "$id" -h -o '%t' 2>/dev/null) ]]; do sleep 8; done
        for step in {1..10}; do
            state=$(sacct -X -nj "$id" -o State -P)
            if [[ -n "$state" && "$state" != *RUNNING* && "$state" != *PENDING* ]]; then break; fi
            sleep 2
        done
        if [[ $(grep -c '^COMPLETED' <<< "$state") == "${COUNT:-1}" ]]; then return; fi
        echo "Check $CFD_STORE/logs/${id}_*.log ($state)" >&2
    done
    return 1
}
analysis_job() {
    JOB=$1 submit_and_wait cfd/scripts/command.sh "${@:2}"
}
launch_cases() {
    local stage=$1 count
    count=$(wc -l < "$CFD_STORE/plans/$stage/list")
    JOB=$stage COUNT=$count RANKS=${2:-1} MEM=${3:-2G} submit_and_wait cfd/scripts/worker.sh "$stage"
}
plan() {
    analysis_job plan-"$1" python cfd/scripts/plans.py "$1"
}
optimize() {
    analysis_job select-"$1" python optimization/optimizer/search.py "$1"
}
post() {
    analysis_job summary python cfd/scripts/summary.py
    MEM=4G analysis_job plots python cfd/scripts/figures.py
    analysis_job verify python cfd/scripts/validate.py
}
case "${1:-all}" in
    post) post; exit ;;
    cases) launch_cases "$2" "${3:-1}" "${4:-2G}"; exit ;;
    all) ;;
    *) echo 'Usage: run.sh [all | post | cases STAGE RANKS MEM]' >&2; exit 1 ;;
esac
cfd/scripts/prepare.sh
JOB=audit submit_and_wait cfd/scripts/audit.sh install
analysis_job v4 python cfd/scripts/geometry.py
plan pilot
launch_cases pilot "$MAX_PARALLEL" 8G
analysis_job gate python cfd/scripts/validate.py pilot
plan base
launch_cases base
plan finebase
launch_cases finebase "$MAX_PARALLEL" 8G
for stage in sweep extended diagnose; do plan "$stage"; launch_cases "$stage"; done
JOB=URANS COUNT=2 RANKS=$MAX_PARALLEL MEM=6G submit_and_wait cfd/scripts/unsteady.sh
for stage in lhs gp1 gp2; do optimize "$stage"; launch_cases "$stage"; done
optimize refine
launch_cases refine "$MAX_PARALLEL" 8G
JOB=release submit_and_wait cfd/scripts/publish_design.sh choose
launch_cases final
plan pressureV6
launch_cases pressureV6
post
