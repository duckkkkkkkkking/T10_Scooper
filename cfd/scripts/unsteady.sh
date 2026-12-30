#!/bin/bash
set -eo pipefail
source cfd/scripts/env.sh
d=$((SLURM_ARRAY_TASK_ID+4))
dest="$ROOT/results/baseline"
casepath="$CFD_STORE/plans/base/V${d}_c.json"
work=$(mktemp -d "${TMPDIR:-/tmp}/T10.$USER.$SLURM_JOB_ID.XXXXXX")
cd "$work"
echo "V$d $(hostname) $work"
trap 'if test -f pimple.log; then tail -60 pimple.log; fi' EXIT
python "$ROOT/cfd/scripts/case.py" "$casepath"
checkMesh > check.log 2>&1
grep 'Mesh OK' check.log
decomposePar > decomp.log 2>&1
mpirun -np "$SLURM_NTASKS" simpleFoam -parallel > solve.log 2>&1
python "$ROOT/cfd/scripts/unsteady.py" setup
mpirun -np "$SLURM_NTASKS" pimpleFoam -parallel > pimple.log 2>&1
tail -12 pimple.log
python "$ROOT/cfd/scripts/unsteady.py" measure "$dest"
trap - EXIT
cd "$ROOT"
if [[ -d $work && -O $work && -f $work/meta.json && ! -L $work ]]; then rm -r --one-file-system -- "$work"; fi
