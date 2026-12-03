# Data index for manuscript Tables 1–7

Paths below are relative to [recalculation/](./) unless linked elsewhere. The
[inputs](inputs.json) give the geometry, charge, spin, and number of requested
roots for each system. Run `git lfs pull` to retrieve the NumPy data and
checkpoints. See [the calculation notes](README.md) for software versions and
checksums.

## Matrix labels and units

State and array indices in this index start at zero. In an SOC file,
`state_labels_S_M_index_igs` gives `(S, M, root, is_reference)` for each row
of `hso_ha`. The state labels below specify the following `(S, root,
is_reference)` tuples. Select every matching spin projection `M` in the row
and column blocks of `hso_ha`, take the Frobenius norm, then multiply by
`27.2113834 × 8065.545` to obtain the SOCC in cm⁻¹.

| State label | Tuple | State |
| --- | --- | --- |
| `RKS` | `(0, 0, 1)` | Closed-shell singlet reference for conventional TDA |
| `ROKS` | `(1, 0, 1)` | High-spin triplet reference in Tables 4–7 |
| `S−[r]` | `(0, r, 0)` | XSF-TDA singlet root |
| `S₀[r]` | `(0, r, 0)` | Conventional TDA singlet response root |
| `T[r]` | `(1, r, 0)` | Triplet response root, from spin-conserving X-TDA or conventional TDA as specified |

## Tables 1–3. SOC-mixed energy levels

For each system, take `E = energy_ev - energy_ev[0]` from
`results/<system>/ALDA0-soc.npz` or `results/<system>/MCOL-soc.npz`.
The indices select the first eigenvalue in each spin–orbit level group.
Use the full-precision energies for derived intervals and statistics.

| Table | System directories under `results/` | Level or interval in table order | Entry from `E` |
| --- | --- | --- | --- |
| 1 | `As`, `Sb`, `Bi`, `Se+`, `Te+`, `Br2+`, `I2+`, `Kr3+`, `Xe3+` | ²D₃⁄₂, ²D₅⁄₂, Δ(²D), ²P₁⁄₂, ²P₃⁄₂, Δ(²P) | `E[4]`, `E[8]`, `E[8]-E[4]`, `E[14]`, `E[16]`, `E[16]-E[14]` |
| 2 | `SeO`, `SeS`, `Se2`, `TeO`, `TeS`, `TeSe`, `Te2` | X₂ 1, a 2, b 0⁺ | `E[1]`, `E[3]`, `E[5]` |
| 3 | `IrF6`, `OsCl6`, `ReCl6`, `ReBr6` | 1 Γ₈g,  2 Γ₈g, 1 Γ₆g, 1 Γ₇g, 3 Γ₈g, Δ(²T₂g) | `E[4]`, `E[8]`, `E[12]`, `E[14]`, `E[16]`, `E[16]-E[14]` |

The per-system files above are also summarised in the grouped text outputs
for [atoms](../atom%20P3/), [diatomics](../Diatomic/) and
[octahedral complexes](../Octahedral/). The ROKS-TDA-SOC and experimental
comparison columns follow Tables III–V of [Chibueze and Visscher](https://doi.org/10.1063/5.0305111).

## Table 4. Carbonyl SOCCs

Use the files `ALDA0-soc.npz`, `MCOL-soc.npz` and `RKS-TDA-soc.npz` in
[Formaldehyde](results/Formaldehyde/), [Acetone](results/Acetone/)
or [BIA](results/BIA/). The same triplet assignments apply to both X(SF)-TDA
kernels. The singlet and triplet labels in this table can be combined to form
each state pair in manuscript Table 4.

| Molecule | State | X(SF)-TDA ALDA0 | X(SF)-TDA MCOL | Conventional TDA |
| --- | --- | --- | --- | --- |
| Formaldehyde and acetone | GS | `S−[0]` | `S−[0]` | `RKS` |
|  | ¹nπ* | `S−[1]` | `S−[1]` | `S₀[0]` |
|  | ³nπ* | `ROKS` | `ROKS` | `T[0]` |
|  | ³ππ* | `T[0]` | `T[0]` | `T[1]` |
| Biacetyl | GS | `S−[0]` | `S−[0]` | `RKS` |
|  | ¹nπ* | `S−[1]` | `S−[1]` | `S₀[0]` |
|  | ¹n′π* | `S−[2]` | `S−[2]` | `S₀[1]` |
|  | ¹ππ* | `S−[8]` | `S−[5]` | `S₀[8]` |
|  | ³nπ* | `ROKS` | `ROKS` | `T[0]` |
|  | ³n′π* | `T[0]` | `T[0]` | `T[1]` |
|  | ³ππ* | `T[1]` | `T[1]` | `T[2]` |

For BIA the ¹ππ* entry is S₈ in ALDA0, S₅ in MCOL and S₉ in conventional
TDA in the manuscript's notation. The EOM-EE-CCSD values come from Tables I
and III of [Kotaru et al.](https://doi.org/10.1063/5.0130868). The
formaldehyde MRSF-TDA values are from Table S9 of
[Chakraborty et al.](https://doi.org/10.1063/5.0340840).

## Table 5. Diradical SOCCs

The rows use the `results/<system>/` directories
[CH2](results/CH2/), [NH2+](results/NH2%2B/), [SiH2](results/SiH2/),
[PH2+](results/PH2%2B/), [BH](results/BH/), [HSiF](results/HSiF/) and
[HSiCl](results/HSiCl/).

| Column | File within the system directory | Singlet and triplet selectors |
| --- | --- | --- |
| ALDA0 | `ALDA0-soc.npz` | `S−[0]`, `ROKS` |
| MCOL | `MCOL-soc.npz` | `S−[0]`, `ROKS` |
| Conventional TDA | `RKS-TDA-soc.npz` | `RKS`, `T[0]` |

The conventional TDA root energies are in `RKS-triplet.npz`, under
`energy_ha`. The NH2+ and PH2+ TDA matrices are from the successful
[24](logs/tda-retry-4622750_24.log) and [26](logs/tda-retry-4622750_26.log)
retries. Additional state-matching and orbital-stability checks for
CH2, NH2+, SiH2 and PH2+ are available in the
[November validation dataset](../diradical/tda_state_matched_20261116/).
The EOM-SF-CCSD values come from Tables V and VI of
[Kotaru et al.](https://doi.org/10.1063/5.0130868). MRSF-TDA values come
from Table XI and Table S8 of [Chakraborty et al.](https://doi.org/10.1063/5.0340840).

## Tables 6–7. NV⁻ spin-free energies and SOCCs

| Model | Table 6 response file | Table 7 SOC file |
| --- | --- | --- |
| 1 | [MCOL-response.npz](results/NV1/MCOL-response.npz) | [MCOL-soc.npz](results/NV1/MCOL-soc.npz) |
| 2 | [archived-response.npz](archived_soc_20261203/results/NV2/archived-response.npz) | [corrected-CV1-soc.npz](archived_soc_20261203/results/NV2/corrected-CV1-soc.npz) |
| 3 | [archived-response.npz](archived_soc_20261203/results/NV3/archived-response.npz) | [corrected-CV1-soc.npz](archived_soc_20261203/results/NV3/corrected-CV1-soc.npz) |
| 4 | [archived-response.npz](archived_soc_20261203/results/NV4/archived-response.npz) | [corrected-CV1-soc.npz](archived_soc_20261203/results/NV4/corrected-CV1-soc.npz) |

Model 1 was recalculated from the ROKS reference. Models 2–4 use the original
spin-free response vectors and SOC-SI with the corrected sign of the
spin-conserving CV(1) block. Table 6 uses `sm_e` for the singlets and `so_e`
for the triplets. Both arrays hold energies in Hartree relative to the ROKS
reference. Multiply by `27.2113834` to obtain eV. Table 7 uses the same
state selectors as Table 6. The two diagonal entries use the spin block
within the indicated spatial state.

| Manuscript state | Models 1, 2 and 4 | Model 3 |
| --- | --- | --- |
| ³A₂ | `ROKS` | `ROKS` |
| ¹Eₐ, ¹Eᵦ | `S−[0]`, `S−[1]` | `S−[0]`, `S−[1]` |
| ¹A₁ | `S−[2]` | `S−[2]` |
| ³Eₐ, ³Eᵦ | `T[0]`, `T[1]` | `T[1]`, `T[2]` |

The parenthesised Table 6 energies are from Supplementary Table 1 of
[Benedek et al.](https://doi.org/10.1038/s41524-025-01813-0).

For the parenthesised SOC values in Table 7, use the final
`NONZERO SOC MATRIX ELEMENTS (cm**-1)` blocks in the
[model 1](../NV%20center/model1_nevpt2.out) and
[model 2](../NV%20center/model2_nevpt2.out) ORCA outputs. The ORCA
`(block, root)` selections in both models are ³A₂ `(0, 0)`,
¹Eₐ `(1, 0)`, ¹A₁ `(1, 2)` and ³Eₐ `(0, 1)`. Take the Frobenius norm
over the spin projections using the real and imaginary columns in cm⁻¹.
The [ORCA input files](orca-6.1.0-inputs/) include the settings and geometries.
