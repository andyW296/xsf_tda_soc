#!/bin/bash -l
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
export PYTHONPATH="$PWD"
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:?}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYSCF_MAX_MEMORY="$(( ${SLURM_MEM_PER_NODE:-24000} * 3 / 4 ))"
archive="$PWD/archived_soc_20261203"
export TMPDIR="$archive/scratch/${SLURM_JOB_ID:?}"
mkdir -p "$TMPDIR"
git -C XTDDFT rev-parse HEAD
exec .venv/bin/python -u "$archive/run_archived_soc.py" "${1:-${SLURM_ARRAY_TASK_ID:?}}" "$archive" --threads "$OMP_NUM_THREADS"
