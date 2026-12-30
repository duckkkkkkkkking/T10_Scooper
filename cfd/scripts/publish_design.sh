#!/bin/bash
set -eo pipefail
source cfd/scripts/env.sh
python optimization/optimizer/search.py "${1:-choose}"
python optimization/constraints/release.py | tee results/optimization/geometry_check.txt
python cfd/scripts/plans.py final
