#!/bin/bash
set -eo pipefail
source cfd/scripts/env.sh
plan="$CFD_STORE/plans/$1"
id=$(sed -n "$((1+SLURM_ARRAY_TASK_ID))p" "$plan/list")
[[ -n "$id" && "$id" =~ ^[a-zA-Z0-9_.-]+$ ]]
out="$CFD_STORE/runs/$id"
mkdir -p "$out"
key=$(sha256sum "$plan/$id.json" cfd/scripts/{geometry,case,mesh,measure}.py cfd/templates/* \
    cfd/{porous_media,fan_curves}/*.json cfd/fan_curves/*.csv src/shape.js optimization/geometry/build.js \
    optimization/constraints/bounds.json reference/T10_V4_duct_trial.stl print/T10_V5.stl | cut -d' ' -f1 | sha256sum)
if [[ -e $out/metrics.json && -f $out/cache.key && $(cat "$out/cache.key") == "$key" ]]; then
    echo "cached $id"; exit
fi
work=$(mktemp -d "${TMPDIR:-/tmp}/T10.$USER.$SLURM_JOB_ID.XXXXXX")
cd "$work"
echo "$id $(hostname) $work"
trap 'for f in check.log solve.log decomp.log recon.log meta.json; do if test -f "$f"; then tail -100 "$f" > "$out/$f"; fi; done' EXIT
cp "$plan/$id.json" "$out/spec.json"
python "$ROOT/cfd/scripts/case.py" "$out/spec.json"
checkMesh > check.log 2>&1
grep -E "skewness|non-orthogonality|Failed|Mesh OK|aspect ratio" check.log
grep -q 'Mesh OK' check.log
if (( SLURM_NTASKS > 1 )); then
    decomposePar > decomp.log 2>&1
    mpirun -np "$SLURM_NTASKS" simpleFoam -parallel > solve.log 2>&1
    reconstructPar -latestTime > recon.log 2>&1
else
    simpleFoam > solve.log 2>&1
fi
tail -18 solve.log
python "$ROOT/cfd/scripts/measure.py" "$out"
echo "$key" > "$out/cache.key"
if [[ ${KEEP_CASE:-0} == 1 ]]; then
    dest="${CASE_ROOT:-$HOME/bulk/t10cfd/cases}"
    test -d "$dest" && test -w "$dest" || exit 1
    tar --exclude='processor*' -czf "$dest/$id.$SLURM_JOB_ID.tgz" .
fi
trap - EXIT
cd "$ROOT"
if [[ -d $work && -O $work && -f $work/meta.json && ! -L $work ]]; then rm -r --one-file-system -- "$work"; fi
