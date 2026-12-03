# xsf_tda_soc

Reference output data for spin–orbit coupling (SOC) calculations with the **X-TDDFT / XSF-TDA** methods.

The code that produced these results is available at: https://github.com/Quantum-Chemistry-Group-BNU/XTDDFT

## December 2026 data update

The benchmark output files below link to the latest recalculation results. The kernel-specific heavy-element files contain the SOC-SI blocks extracted from the full logs. The NV1 output contains the full MCOL rerun, and the NV2–4 outputs contain the corrected SOC-SI results from the archived response vectors. See [recalculation inputs, full logs, and matrices](./recalculation/) for provenance and reproduction details. The [previous version](https://github.com/andyW296/xsf_tda_soc/tree/63044c178b6707d86cd27de7ffb190463e4b0266) contains the original outputs.

The [manuscript table index](recalculation/table-index.md) lists the source files and zero-based level or root indices for Tables 1–7.

## Contents

| Directory | System | Files |
|-----------|--------|-------|
| [`atom P3/`](./atom%20P3) | Heavy p-block atoms and ions | `alda0_pbe0_x2c.out`, `mc_pbe0_x2c.out` |
| [`Diatomic/`](./Diatomic) | Diatomic molecules | `alda0_pbe0_x2c.out`, `mc_pbe0_x2c.out` |
| [`Octahedral/`](./Octahedral) | Octahedral complexes | `alda0_pbe0_x2c.out`, `mc_pbe0_x2c.out` |
| [`Formaldehyd aceton BIA/`](./Formaldehyd%20aceton%20BIA) | Formaldehyde, acetone, BIA | `TDA_*.out` (TDA), `XSF_TDA_*.out` (XSF-TDA) |
| [`NV center/`](./NV%20center) | NV center models 1–4 | `model*_xsf_tda.out` (XSF-TDA), `model1/2_nevpt2.out` (NEVPT2 reference) |

## Diradical TDA reruns

The [state-matched TDA reruns](./diradical/tda_state_matched_20261116/) provide completed outputs, full response matrices, molecular inputs, and validation results for CH2, NH2+, SiH2, and PH2+. The target singlet/triplet SOCCs are 19.36, 55.39, 86.07, and 173.42 cm^-1. The accompanying notes explain the negative-root selection and closed-shell-reference limitations.

## File naming

- `alda0_pbe0_x2c.out` – XSF-TDA with the ALDA0 kernel, PBE0 functional, X2C Hamiltonian.
- `mc_pbe0_x2c.out` – multi-collinear kernel, PBE0 functional, X2C Hamiltonian.
- `TDA_*.out` / `XSF_TDA_*.out` – conventional TDA vs. XSF-TDA results.
- `*_nevpt2.out` – NEVPT2 reference results for comparison.

## Usage

Output logs are plain text. The new NumPy arrays and PySCF checkpoints, along with the original NV inputs, use Git LFS. After cloning, run `git lfs pull` to retrieve the binary data.

## Citation

If you use this data, please cite the XTDDFT project linked above.
