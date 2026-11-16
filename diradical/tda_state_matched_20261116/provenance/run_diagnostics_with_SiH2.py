"""Reproduce RKS/TDA logs, retain the full spectrum, and evaluate selected SOCs."""
import os

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(key, "2")

import argparse
import hashlib
import importlib.util
import json
import platform
import sys
import time
from pathlib import Path

import numpy as np
import scipy
from scipy.linalg import eigh
import pyscf
from pyscf import dft, gto, lib, symm, tdscf

DEST = Path(__file__).resolve().parent
PROJECT = DEST.parents[1]
WORKSPACE = PROJECT.parents[1]
EV = 27.2113834


def write_json(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n")


def load_input(name):
    data = json.loads((PROJECT / "audit/raw_reconciliation_20261116/raw_extracted.json").read_text())
    source = next(item for item in data if item["file"].endswith("/diradical/tda.out"))
    run = next(item for item in source["runs"] if item["initial_label"] == name)
    atoms = []
    for _, line in run["geometry"]:
        fields = line.split()
        atoms.append((fields[2], [float(value) for value in fields[3:6]]))
    return atoms


def describe_root(vector, nocc, orbital_ids, group):
    nvir = len(orbital_ids) - nocc
    weights = np.abs(vector.reshape(nocc, nvir)) ** 2
    indices = np.argsort(weights.ravel())[::-1][:5]
    transitions = []
    for index in indices:
        occupied, virtual = divmod(int(index), nvir)
        transitions.append({"occupied": occupied + 1, "virtual": nocc + virtual + 1,
                            "weight": float(weights[occupied, virtual])})
    excitation_ids = np.bitwise_xor(orbital_ids[:nocc, None], orbital_ids[None, nocc:])
    irrep_weights = {symm.irrep_id2name(group, int(irrep)): float(weights[excitation_ids == irrep].sum())
                     for irrep in np.unique(excitation_ids)}
    return {"transitions": transitions, "irrep_weights": irrep_weights,
            "dominant_irrep": max(irrep_weights, key=irrep_weights.get),
            "homo_lumo_weight": float(weights[-1, 0])}


def response_spectrum(mf, singlet, orbital_ids, directory):
    sector = "singlet" if singlet else "triplet"
    td = tdscf.TDA(mf)
    td.singlet = singlet
    td.nstates = 5
    td.max_cycle = 200
    td.max_space = 20
    default_energy, _ = td.kernel()
    td.analyze()
    vind, diagonal = td.gen_vind()
    dimension = len(diagonal)
    matrix = np.empty((dimension, dimension))
    for start in range(0, dimension, 24):
        stop = min(start + 24, dimension)
        basis = np.zeros((stop - start, dimension))
        basis[np.arange(stop - start), np.arange(start, stop)] = 1
        matrix[:, start:stop] = vind(basis).T
    asymmetry = float(np.max(np.abs(matrix - matrix.T)))
    if asymmetry > 1e-8:
        raise RuntimeError(f"{sector} A is not symmetric: {asymmetry}")
    energy, vectors = eigh((matrix + matrix.T) / 2)
    nocc = int(np.count_nonzero(mf.mo_occ))
    nsave = min(12, len(energy))
    residuals = np.linalg.norm(matrix @ vectors[:, :nsave] - vectors[:, :nsave] * energy[:nsave], axis=0)
    roots = []
    for index in range(nsave):
        record = describe_root(vectors[:, index], nocc, orbital_ids, "C2v")
        record.update({"root_index": index, "energy_Ha": float(energy[index]),
                       "energy_eV": float(energy[index] * EV), "residual_norm": float(residuals[index])})
        roots.append(record)
    report = {"dimension": dimension, "symmetry_max_error": asymmetry,
              "negative_root_count": int(np.count_nonzero(energy < 0)),
              "positive_eig_threshold_Ha": float(td.positive_eig_threshold),
              "default_energies_eV": (default_energy * EV).tolist(),
              "default_converged": np.asarray(td.converged).tolist(), "lowest_roots": roots}
    np.savez_compressed(directory / f"{sector}_full_spectrum.npz", A=matrix, energies_Ha=energy, vectors=vectors)
    write_json(directory / f"{sector}_spectrum.json", report)
    print("FULL_SPECTRUM", sector, json.dumps(report), flush=True)
    return energy, vectors, report


def load_soc_modules():
    package = WORKSPACE / "XTDDFT-main"
    spec = importlib.util.spec_from_file_location("XTDDFT", package / "__init__.py",
                                                submodule_search_locations=[str(package)])
    module = importlib.util.module_from_spec(spec)
    sys.modules["XTDDFT"] = module
    spec.loader.exec_module(module)
    from XTDDFT.utils.backend import set_backend
    set_backend("cpu")
    from XTDDFT.XTDDFT.soc.si_driver import SI_driver
    from XTDDFT.XTDDFT.soc.x2c_somf import get_soDKH1_somf
    from XTDDFT.utils.unit import ha2eV, eV2cm_1
    return SI_driver, get_soDKH1_somf, ha2eV * eV2cm_1


def soc_constants(mf, energy, vectors, directory):
    driver_class, make_integrals, ha_to_cm = load_soc_modules()
    integrals = make_integrals(mf, mf.mol, lib.param.LIGHT_SPEED, iop="bp", include_mf2e=True,
                              use_1c=True, mf2e_impl="block-par", nproc=1, backend="cpu")
    mo_integrals = np.einsum("nij,ik,jl->nkl", integrals, mf.mo_coeff, mf.mo_coeff)
    count = min(8, len(energy))
    states = {"|So>": [], "|S->": [],
              "|S+>": [(float(energy[index]), vectors[:, index]) for index in range(count)]}
    si = driver_class(mf=mf, S=0, Vso=mo_integrals, ngs=1, states=states, cal_osc=False, backend="cpu")
    si.make_heff()
    results = []
    for index in range(count):
        components = []
        for projection in (-1, 0, 1):
            row, column = si.cal_hso_pos(0, 0, 0, 1, 1, projection, index, 0)
            components.append(si.hso[row, column] * ha_to_cm)
        results.append({"triplet_root_index": index, "energy_eV": float(energy[index] * EV),
                        "socc_cm": float(np.linalg.norm(components)),
                        "components_real_cm": np.real(components).tolist(),
                        "components_imag_cm": np.imag(components).tolist()})
    np.savez_compressed(directory / "soc_matrices.npz", Vso_AO=integrals, Vso_MO=mo_integrals, Hso_Ha=si.hso)
    write_json(directory / "soc_results.json", {"operator": "BP + one-center SOMF", "light_speed_au": lib.param.LIGHT_SPEED,
                                                "Ha_to_cm": ha_to_cm, "roots": results})
    print("SOC_RESULTS", json.dumps(results), flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("system", choices=["CH2", "NH2+", "SiH2", "PH2+"])
    parser.add_argument("--soc-only", action="store_true")
    args = parser.parse_args()
    directory = DEST / args.system.replace("+", "plus")
    directory.mkdir(exist_ok=True)
    lib.num_threads(2)
    atoms = load_input(args.system)
    mol = gto.M(atom=atoms, basis="cc-pvtz", charge=int("+" in args.system), spin=0,
                symmetry=False, unit="Angstrom", verbose=4, max_memory=3000)
    mf = dft.RKS(mol)
    mf.xc = "b3lyp"
    mf.chkfile = str(directory / "RKS.chk")
    if args.soc_only:
        checkpoint = pyscf.scf.chkfile.load(mf.chkfile, "scf")
        mf.__dict__.update(checkpoint)
        spectrum = np.load(directory / "triplet_full_spectrum.npz")
        soc_constants(mf, spectrum["energies_Ha"], spectrum["vectors"], directory)
        return
    started = time.time()
    mf.kernel()
    if not mf.converged:
        mf = mf.newton()
        mf.kernel()
    if not mf.converged:
        raise RuntimeError("SCF did not converge")
    _, _, internal_stable, _ = mf.stability(return_status=True)
    if not internal_stable:
        raise RuntimeError("Initial RKS is internally unstable; follow the reference optimization before proceeding")
    mf.analyze()
    symmetry_mol = mol.copy()
    symmetry_mol.symmetry = True
    symmetry_mol.build(False, False)
    if symmetry_mol.groupname != "C2v":
        raise RuntimeError(f"Unexpected point group: {symmetry_mol.groupname}")
    overlap = mf.get_ovlp()
    orbital_ids = np.asarray(symm.label_orb_symm(symmetry_mol, symmetry_mol.irrep_id,
                                              symmetry_mol.symm_orb, mf.mo_coeff, s=overlap,
                                              check=True, tol=1e-5))
    # The nonsymmetric integration grid slightly mixes high virtual orbitals.
    # Retain their projection weights without changing the orbitals or A matrix.
    projections = []
    for adapted in symmetry_mol.symm_orb:
        overlaps = adapted.T @ overlap @ mf.mo_coeff
        metric = adapted.T @ overlap @ adapted
        projections.append(np.einsum("ki,ki->i", overlaps, np.linalg.solve(metric, overlaps)))
    projections = np.asarray(projections)
    projections /= projections.sum(axis=0)
    settings = {"system": args.system, "atoms_Angstrom": atoms, "basis": "cc-pvtz", "xc": mf.xc,
                "pyscf": pyscf.__version__, "libxc": dft.libxc.__version__, "numpy": np.__version__,
                "scipy": scipy.__version__, "python": sys.version, "platform": platform.platform(),
                "threads": lib.num_threads(), "light_speed_au": lib.param.LIGHT_SPEED,
                "SCF_energy_Ha": float(mf.e_tot), "SCF_converged": bool(mf.converged),
                "internal_stable": bool(internal_stable), "grid_level": mf.grids.level,
                "num_grid_points": len(mf.grids.weights), "orbital_irreps": [symm.irrep_id2name("C2v", int(i)) for i in orbital_ids],
                "orbital_symmetry_purity": projections.max(axis=0).tolist(),
                "orbital_energies_Ha": mf.mo_energy.tolist(), "orbital_occupations": mf.mo_occ.tolist(),
                "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    write_json(directory / "settings.json", settings)
    energy, vectors, _ = response_spectrum(mf, False, orbital_ids, directory)
    response_spectrum(mf, True, orbital_ids, directory)
    print("RESPONSE_COMPLETED", args.system, time.time() - started, flush=True)
    soc_constants(mf, energy, vectors, directory)
    print("ALL_COMPLETED", args.system, time.time() - started, flush=True)


if __name__ == "__main__":
    main()
