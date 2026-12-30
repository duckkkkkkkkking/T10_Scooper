#!/bin/bash
set -eo pipefail
source cfd/scripts/env.sh
if [ "${1:-}" = install ]; then
    PYTHONPATH=$(echo "$CFD_STORE"/pip-*.whl) python -m pip install --no-compile --no-index "$CFD_STORE"/pip-*.whl
    python -m pip install --no-index --find-links="$CFD_STORE/wheels" --no-compile -r cfd/requirements.txt
fi
{
    git rev-parse HEAD
    hostname
    head -n 3 /etc/os-release
    lscpu | head -n19
    free -h
    foamVersion
    mpirun --version | head -n1
    srun --version
    python --version
    node -v
    python -m pip list --disable-pip-version-check
    python tests/verify.py reference/T10_V4_duct_trial.stl
    python tests/verify.py --v5 print/T10_V5.stl
    python tests/verify.py print/T10_V5_fit.stl
    python tests/compare.py
    python tests/air.py
    node tests/offline.js
    node -e "const fs=require('fs'),g=require('./src/shape'),p=require('./geometry/parameters.json');require('assert').strictEqual(fs.readFileSync('geometry/T10_V5_fixed.scad','utf8'),g.asScad(g.build(p),p,'duct')); console.log('Full SCAD matches')"
    sha256sum geometry/T10_V5* reference/*.stl print/T10_V5.stl
} | tee results/baseline/audit.txt
