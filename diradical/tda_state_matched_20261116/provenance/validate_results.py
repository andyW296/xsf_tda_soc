"""Check solver filtering, orbital Hessians, and PH2+ grid sensitivity."""
from pathlib import Path
import json
import numpy as np
from scipy.linalg import eigh, eigvalsh
from pyscf import dft, gto, scf, tdscf, lib
from run_diagnostics import DEST, EV, load_input, soc_constants, write_json

lib.num_threads(2)
reports = {}
for name in ("CH2", "NH2+", "PH2+"):
    directory = DEST / name.replace("+", "plus")
    mol = gto.M(atom=load_input(name), basis="cc-pvtz", charge=int("+" in name), spin=0,
                symmetry=False, verbose=4, max_memory=3000)
    mf = dft.RKS(mol)
    mf.xc = "b3lyp"
    mf.__dict__.update(scf.chkfile.load(str(directory / "RKS.chk"), "scf"))
    mf.converged = json.loads((directory / "settings.json").read_text())["SCF_converged"]
    mf.grids.build(with_non0tab=True)
    # Restore the density-dependent grid pruning used by the original SCF.
    mf.initialize_grids(mol, mf.make_rdm1())
    result = {}
    for singlet in (False, True):
        sector = "singlet" if singlet else "triplet"
        stored = np.load(directory / f"{sector}_full_spectrum.npz")
        td = tdscf.TDA(mf)
        td.singlet = singlet
        td.nstates = 5
        td.max_cycle = 200
        td.positive_eig_threshold = -10.0
        td.conv_tol = 1e-5
        energies, xy = td.kernel()
        if not np.all(td.converged):
            raise RuntimeError(f"{name} {sector} iterative check did not converge")
        iterative_vectors = np.column_stack([x.ravel() / np.linalg.norm(x) for x, _ in xy])
        residuals = np.linalg.norm(stored["A"] @ iterative_vectors - iterative_vectors * energies, axis=0)
        result[sector] = {"unfiltered_iterative_energies_eV": (energies * EV).tolist(),
                          "iterative_converged": np.asarray(td.converged).tolist(),
                          "iterative_residual_norms_Ha": residuals.tolist(),
                          "max_difference_vs_dense_eV": float(np.max(np.abs(energies - stored["energies_Ha"][:5])) * EV)}
        response = tdscf.TDDFT(mf)
        response.singlet = singlet
        vind, diagonal = response.gen_vind()
        dimension = stored["A"].shape[0]
        a = np.empty((dimension, dimension))
        b = np.empty_like(a)
        for start in range(0, dimension, 24):
            stop = min(start + 24, dimension)
            inputs = np.zeros((stop - start, dimension * 2))
            inputs[np.arange(stop - start), np.arange(start, stop)] = 1
            products = vind(inputs)
            a[:, start:stop] = products[:, :dimension].T
            b[:, start:stop] = -products[:, dimension:].T
        result[sector].update({"A_TDDFT_vs_TDA_max_error_Ha": float(np.max(np.abs(a - stored["A"]))),
                               "A_plus_B_lowest_Ha": eigvalsh(a + b)[:3].tolist(),
                               "A_minus_B_lowest_Ha": eigvalsh(a - b)[:3].tolist()})
        np.savez_compressed(directory / f"{sector}_AB_validation.npz", A=a, B=b)
    soc = json.loads((directory / "soc_results.json").read_text())
    vso = np.load(directory / "soc_matrices.npz")["Vso_MO"]
    triplets = np.load(directory / "triplet_full_spectrum.npz")
    nocc = int(np.count_nonzero(mf.mo_occ))
    cartesian = np.einsum("ia,xia->x", triplets["vectors"][:, 0].reshape(nocc, -1), vso[:, :nocc, nocc:])
    direct_norm = float(np.sqrt(2) * np.linalg.norm(cartesian) * soc["Ha_to_cm"])
    result["independent_cartesian_SOC_cm"] = direct_norm
    result["difference_vs_SI_SOC_cm"] = direct_norm - soc["roots"][0]["socc_cm"]
    reports[name] = result
    write_json(DEST / "validation.json", reports)
    print("VALIDATED", name, json.dumps(result), flush=True)

# PH2+ has the closest-to-zero triplet root; test whether a finer grid changes its sign.
name = "PH2+"
directory = DEST / "PH2plus_grid4"
directory.mkdir(exist_ok=True)
mol = gto.M(atom=load_input(name), basis="cc-pvtz", charge=1, spin=0, symmetry=False,
            verbose=4, max_memory=3000)
mf = dft.RKS(mol)
mf.xc = "b3lyp"
mf.grids.level = 4
mf.conv_tol = 1e-11
mf.conv_tol_grad = 1e-7
mf.chkfile = str(directory / "RKS.chk")
mf.kernel()
if not mf.converged:
    raise RuntimeError("PH2+ finer-grid RKS did not converge")
td = tdscf.TDA(mf)
td.singlet = False
vind, diagonal = td.gen_vind()
dimension = len(diagonal)
matrix = np.empty((dimension, dimension))
for start in range(0, dimension, 24):
    stop = min(start + 24, dimension)
    inputs = np.zeros((stop - start, dimension))
    inputs[np.arange(stop - start), np.arange(start, stop)] = 1
    matrix[:, start:stop] = vind(inputs).T
energies, vectors = eigh((matrix + matrix.T) / 2, subset_by_index=[0, 4])
residuals = np.linalg.norm(matrix @ vectors - vectors * energies, axis=0)
if np.max(residuals) > 1e-9:
    raise RuntimeError("PH2+ finer-grid dense residual exceeds tolerance")
np.savez_compressed(directory / "triplet_roots.npz", energies_Ha=energies, vectors=vectors)
write_json(directory / "settings.json", {"grid_level": 4, "SCF_energy_Ha": mf.e_tot,
                                         "triplet_energies_eV": (energies * EV).tolist(),
                                         "residual_norms_Ha": residuals.tolist(),
                                         "num_grid_points": len(mf.grids.weights)})
soc_constants(mf, energies, vectors, directory)
print("GRID_CHECK_COMPLETED", flush=True)
