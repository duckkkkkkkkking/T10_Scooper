# Source from repository root on Slurm workers
export CFD_STORE="${CFD_STORE:-$PWD/.cfd}"
export ROOT="$PWD" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$ROOT/tests:$ROOT/cfd/scripts:$ROOT/optimization/optimizer"
export PATH="$CFD_STORE/venv/bin:$PATH"
export MPLCONFIGDIR="${TMPDIR:-/tmp}/t10-mpl-$USER"
module load openfoam
