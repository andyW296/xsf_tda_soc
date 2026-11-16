# TDA state assignments and SOC reruns

These calculations, completed on 2026-11-16, evaluate the coupling between the closed-shell RKS `1A1` reference and the target `3B1` TDA root for CH2, NH2+, SiH2, and PH2+. The manuscript uses `3B2` for this triplet after interchanging the transverse axes. In the local PySCF symmetry frame, the molecule lies in the yz plane and z is the twofold axis.

| System | Target triplet energy relative to RKS / eV | Local singlet/triplet | SOCC / cm^-1 |
|---|---:|---|---:|
| CH2 | -1.013221 | 1A1 / 3B1 | 19.36 |
| NH2+ | -2.016934 | 1A1 / 3B1 | 55.39 |
| SiH2 | 0.307360 | 1A1 / 3B1 | 86.07 |
| PH2+ | -0.023407 | 1A1 / 3B1 | 173.42 |

## Root selection and interpretation

The original default TDA solver omitted roots below its positive-eigenvalue threshold of 0.001 Hartree. For CH2, NH2+, and PH2+, the first returned positive triplets have local symmetries 3A1, 3A2, and 3A2. Their SOCCs of 0.00, 46.12, and 157.13 cm^-1 can be reproduced from the original `../tda.out`, but belong to different state pairs from the target benchmark.

The reruns retain the full TDA spectrum. Full-matrix diagonalisation and iterative calculations with the eigenvalue filter relaxed agree for the negative target roots. SiH2 has a positive target root, and its rerun reproduces the original output value of 86.07 cm^-1. The older manuscript values 19.13, 51.64, 75.38, and 162.70 cm^-1 have not been reproduced from the supplied original outputs.

The negative roots are relative energies within the closed-shell-reference TDA approximation. The CH2, NH2+, and PH2+ RKS references have negative-curvature directions in the triplet orbital-stability block. NH2+ also has a local 1B1 singlet-TDA root at -0.162586 eV. The coupling reported here uses the specified 1A1 RKS reference. For PH2+, TDA and XSF-TDA predict opposite singlet/triplet orderings. These reference-state limitations are relevant when interpreting the SOCC comparison.

## Files

- `inputs.json` contains the molecular geometries in angstrom.
- `state_matched_results.csv` contains the four target assignments and unrounded SOCCs.
- `seven_system_benchmark.csv` and `statistics.json` combine the four reruns with the existing BH, HSiF, and HSiCl data. The seven-system TDA MSE and MAE both round to 23.90 cm^-1.
- `logs/` contains completed calculation and validation logs, including the additional ROKS orbital checks.
- `results/<system>/` contains the RKS checkpoint, settings, full singlet and triplet TDA matrices and eigensystems, SOC matrices, and numerical summaries.
- `results/PH2plus_grid4/` contains the PH2+ grid sensitivity check.
- `results/validation.json` records the three negative-root iterative checks, stability eigenvalues, and independent Cartesian SOC contractions.
- `results/orbital_correspondence.json` records the RKS/ROKS frontier-orbital overlaps and symmetry axes for CH2, NH2+, and PH2+.
- `provenance/` contains the original numerical scripts and implementation hashes. The two root-level Python scripts have portable filesystem access for rerunning the calculations.
- `SHA256SUMS.json` records the hashes of the deposited files.

The raw `singlet_full_spectrum.npz` and `triplet_full_spectrum.npz` arrays store energies in Hartree and normalised eigenvectors as columns. JSON root indices are zero-based. Orbital numbers in the transition summaries are one-based. SOC matrix files store the effective Hamiltonian in Hartree, while JSON and CSV SOCCs are in cm^-1.

## Calculation settings and reproduction

The reruns used B3LYP/cc-pVTZ, PySCF 2.10.0, LibXC 7.0.0, NumPy 1.24.2, and SciPy 1.9.3. Original outputs used PySCF 2.12.1. The SOC operator is Breit-Pauli with the one-center SOMF approximation, using the XTDDFT implementation identified by the hashes in `provenance/`. Default PySCF grid level 3 was used for the primary results. The speed of light is 137.03599967994 atomic units.

Set `XTDDFT_SOURCE` to the source directory containing `__init__.py`, `XTDDFT/soc/`, and `utils/`, with SOC implementation hashes matching the deposited provenance. Run the commands below from a copy of this directory. They write the recalculated files to `results/`.

```sh
export XTDDFT_SOURCE=/path/to/XTDDFT-source
python run_diagnostics.py CH2
python run_diagnostics.py 'NH2+'
python run_diagnostics.py SiH2
python run_diagnostics.py 'PH2+'
python validate_results.py
```

The code is distributed in the XTDDFT repository. The exact local SOC implementation is identified by the deposited hashes. [XTDDFT](https://github.com/Quantum-Chemistry-Group-BNU/XTDDFT)

## Reference-state provenance

The EOM-SF-CCSD/SOMF values for CH2, NH2+, SiH2, and PH2+ are 10.86, 18.26, 56.74, and 119.97 cm^-1. They appear in Table I of Pokhilko, Epifanovsky, and Krylov (2019), with the local 1A1/3B1 labels, and in Table V of Kotaru, Pokhilko, and Krylov (2022), with 1A1/3B2 labels. The local 2026 MRSF manuscript used for the comparison labels this numerical row EOM-EE-CCSD. The two cited source papers identify it as EOM-SF-CCSD. [2019 source](https://doi.org/10.1063/1.5108762) · [2022 source](https://doi.org/10.1063/5.0130868)

The original EOM calculations froze core electrons and used SOMF. EOM and MRSF wavefunctions have not been recomputed in this rerun. Molecular coordinates were reproduced from the original local TDA inputs. A coordinate-by-coordinate comparison against the literature supplementary files remains outstanding.
