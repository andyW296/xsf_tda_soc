#!/bin/bash -l
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
export PYTHONPATH="$PWD"
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-2}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYSCF_MAX_MEMORY="$(( ${SLURM_MEM_PER_NODE:-24000} * 3 / 4 ))"
stage="${1:?stage}"
index="${2:-${SLURM_ARRAY_TASK_ID:?job index}}"
job_dir="$PWD/scratch/${SLURM_JOB_ID:?}"
mkdir -p "$job_dir"
export TMPDIR="$job_dir"
printf 'SLURM job %s %s index=%s stage=%s\n' "$SLURM_JOB_ID" "$(date -Is)" "$index" "$stage"
git -C XTDDFT rev-parse HEAD
if [[ "${3:-cpu}" == gpu ]]; then
  set +u
  module load cuda/12.4
  set -u
  export PYTHONPATH="$PWD:$PWD/.gpu"
  nvidia-smi -L
  exec .venv/bin/python -u run.py "$index" "$stage" --gpu
fi
exec .venv/bin/python -u run.py "$index" "$stage"
