#!/bin/bash -l
set -e
cd "$SLURM_SUBMIT_DIR"
module load cuda/12.4
export PYTHONPATH="$PWD:$PWD/.gpu"
export OMP_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=1
nvidia-smi -L
.venv/bin/python - <<'PY'
import cupy, gpu4pyscf, pyscf
from gpu4pyscf.tdscf._uhf_resp_sf import mcfun_eval_xc_adapter_sf
print(pyscf.__version__, gpu4pyscf.__version__, cupy.__version__, cupy.cuda.runtime.memGetInfo())
assert int(cupy.arange(5).sum()) == 10
PY
