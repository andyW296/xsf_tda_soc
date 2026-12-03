# December 2026 recalculations

The 2 December run recalculated the non-NV benchmarks and NV model 1 from the
molecular geometries. The 3 December run repeated NV spin–orbit state interaction
for models 1–4 using the [archived ROKS checkpoints and response vectors][nv].
It reversed the CV(1) block of the spin-conserving X-TDA vectors and evaluated
the same state-interaction problem with both signs.

- The [manuscript table index](table-index.md) links each table to the underlying files and state indices.
- [Molecular geometries and run settings](inputs.json) are read by
  [run.py](run.py). [ORCA input files](orca-6.1.0-inputs/) cover the two smaller
  NV models.
- [Raw logs](logs/) and [numerical results](results/) include the successful
  non-NV jobs and the full MCOL run for NV1. NV2–4 checkpoint-only directories
  contain partial from-scratch runs.
- [NV SOC-SI logs](archived_soc_20261203/logs/) and [matrices](archived_soc_20261203/results/)
  contain the sign comparison for all four models. Use `corrected-CV1-soc.npz`
  for the corrected archived-vector result. NV1's full rerun is
  `results/NV1/MCOL-soc.npz`.
- The calculation used PySCF 2.15.1 and [XTDDFT commit 330a00c][code] with
  the [version-banner patch](version-banner.patch). The Python dependencies are
  recorded in [requirements.lock](requirements.lock).
- With Git LFS files materialised, run
  `shasum -a 256 -c recalculation/SHA256SUMS` from the repository root.
  [SHA256SUMS](SHA256SUMS) covers the raw recalculation files and reused NV
  inputs. The earlier spin-free NV logs can be retrieved from the pinned
  commit that holds those inputs.

To rerun a benchmark, execute `python run.py --help` in a working copy of
this directory. To repeat the NV sign comparison, copy the four model
directories from `NV center/` into a scratch directory and use
`PYTHONPATH="$PWD" python archived_soc_20261203/run_archived_soc.py MODEL SCRATCH --threads N`.
The script writes `results/NVMODEL/` under `SCRATCH`.

[nv]: https://github.com/andyW296/xsf_tda_soc/tree/63044c178b6707d86cd27de7ffb190463e4b0266/NV%20center
[code]: https://github.com/Quantum-Chemistry-Group-BNU/XTDDFT/commit/330a00c2c5eef545d43414aee4721d42d3aefa8b
