"""Run both SOC-SI conventions using an archived NV- ROKS/response set."""
import argparse
import json
from pathlib import Path

import numpy as np
from pyscf import lib

from run import ROOT, mo_soc, rdks, root_state, save_npz, solve_si


def load_response(path, dimension):
    with np.load(path, allow_pickle=False) as data:
        energies = data["e_ha"][:3].copy()
        vectors = data["vectors"][:, :3].copy()
    if energies.shape != (3,) or vectors.shape != (dimension, 3):
        raise ValueError(f"Unexpected response shape in {path.name}: {energies.shape}, {vectors.shape}")
    if not np.isfinite(energies).all() or not np.isfinite(vectors).all():
        raise ValueError(f"Non-finite response in {path.name}")
    np.testing.assert_allclose(vectors.T @ vectors, np.eye(3), rtol=0, atol=2e-5)
    return energies, vectors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", type=int, choices=range(1, 5))
    parser.add_argument("archive", type=Path)
    parser.add_argument("--threads", type=int, required=True)
    args = parser.parse_args()
    lib.num_threads(args.threads)
    model = args.model
    archive = args.archive.resolve()
    inputs = archive / f"model{model}"
    out = archive / "results" / f"NV{model}"
    out.mkdir(parents=True, exist_ok=True)
    spec = next(s for s in json.loads((ROOT / "inputs.json").read_text()) if s["name"] == f"NV{model}")
    xyz, = inputs.glob("NVcenter_*.xyz")
    atoms = [line.split() for line in xyz.read_text().splitlines()[2:] if line.strip()]
    assert [a[0] for a in atoms] == [a[0] for a in spec["geometry"]]
    np.testing.assert_allclose(
        np.array([a[1:] for a in atoms], dtype=float),
        np.array([a[1:] for a in spec["geometry"]], dtype=float), atol=1e-9, rtol=0,
    )
    spec["geometry"] = atoms
    mf = rdks(spec)
    checkpoint = inputs / "ROKS.chk"
    keys = lib.chkfile.load(str(checkpoint), "scf")
    for name in ("mo_coeff", "mo_energy", "mo_occ", "e_tot"):
        setattr(mf, name, keys[name])
    assert np.array_equal(mf.mo_occ, np.sort(mf.mo_occ)[::-1])
    assert int(np.sum(mf.mo_occ)) == mf.mol.nelectron
    assert mf.mo_coeff.shape == (mf.mol.nao, mf.mol.nao)
    np.testing.assert_allclose(mf.mo_coeff.T @ mf.get_ovlp() @ mf.mo_coeff,
                               np.eye(mf.mol.nao), atol=2e-7, rtol=0)
    nc, no, nv = map(int, ((mf.mo_occ == n).sum() for n in (2, 1, 0)))
    assert no == 2
    cv = nc * nv
    non_oo = cv + nc * no + no * nv
    triplet_e, triplet_v = load_response(inputs / "XTDA_mol.npz", non_oo + cv)
    xsf_name = "XSF_mol_plus10.npz" if model == 4 else "XSF_mol.npz"
    singlet_e, singlet_v = load_response(inputs / xsf_name, non_oo + no**2 - 1)

    # Match the archive's projected OO basis for a triplet ROKS reference.
    projection = np.eye(4)[:, :3]
    projection[::3, 0] = np.array([1., -1.]) / np.sqrt(2)
    oo = (projection @ singlet_v[non_oo:]).reshape(2, 2, 3)
    diag = np.einsum("iik->ik", oo)
    off = oo - np.einsum("ik,ij->ijk", diag, np.eye(2))
    singlet_si = np.vstack((singlet_v[:non_oo], off.reshape(4, 3), diag))
    corrected = triplet_v.copy()
    corrected[-cv:] *= -1
    print(f"Model {model}: archived ROKS energy {mf.e_tot:.14f}; dimensions C,O,V = {(nc,no,nv)}", flush=True)
    save_npz(out / "archived-response.npz", sm_e=singlet_e, sm_v=singlet_si,
             so_e=triplet_e, so_v_original=triplet_v, so_v_corrected=corrected)
    mo = mo_soc(mf, spec)
    save_npz(out / "SOC-integrals.npz", vso_mo_ha=mo)
    states = {"|S->": root_state(singlet_e, singlet_si), "|So>": [], "|S+>": []}
    for label, vectors in [("original-CV1", triplet_v), ("corrected-CV1", corrected)]:
        states["|So>"] = root_state(triplet_e, vectors)
        solve_si(mf, mo, states, out / f"{label}-soc.npz")
    print(f"COMPLETE archived SOC-SI model {model}", flush=True)


if __name__ == "__main__":
    main()
