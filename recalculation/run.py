"""Recalculate the paper's spin-free and spin-orbit results from archived geometries."""
import argparse
from contextlib import contextmanager
import json
import os
from pathlib import Path
import platform
import sys
from time import monotonic

import numpy as np
import pyscf
from pyscf import dft, gto, lib, scf, tddft

from XTDDFT.XTDDFT.sf_tda_up import SF_TDA_up
from XTDDFT.XTDDFT.soc.si_driver import SI_driver
from XTDDFT.XTDDFT.soc.x2c_somf import get_soDKH1_somf
from XTDDFT.XTDDFT.xsf_tda_down import XSF_TDA_down
from XTDDFT.XTDDFT.xtda import XTDA
from XTDDFT.utils.backend import _asnumpy, set_backend
from XTDDFT.utils.unit import eV2cm_1, ha2eV

ROOT = Path(__file__).resolve().parent
KERNELS = {"ALDA0": 0, "MCOL": 1}
START = monotonic()


@contextmanager
def timed(label):
    start = monotonic()
    try:
        yield
    finally:
        print(f"STAGE {label}: {monotonic()-start:.2f} s", flush=True)


def save_npz(path, **arrays):
    pending = path.with_suffix(".pending.npz")
    np.savez(pending, **arrays)
    pending.replace(path)


def rdks(spec, *, conventional=False):
    family = spec["family"]
    heavy = family in {"atomic", "diatomic", "octahedral"}
    basis = "ANO-RCC-VTZP" if heavy else "cc-pvtz"
    if family == "nv":
        basis = "cc-pvdz"
    if spec["name"] in {"BH", "HSiF", "HSiCl"}:
        basis = {element: "cc-pvtz" if element=="H" else "cc-pcvtz"
                 for element, *_ in spec["geometry"]}
    spin = 0 if conventional else spec["spin"]
    symmetry = not (conventional and family == "carbonyl")
    geometry = "\n".join(" ".join(row) for row in spec["geometry"])
    mol = gto.M(atom=geometry, unit="Angstrom", charge=spec["charge"], spin=spin,
                symmetry=symmetry, basis=basis, verbose=4)
    mf = (dft.RKS if conventional else dft.ROKS)(mol, xc="pbe0" if heavy else "b3lyp")
    if heavy:
        mf = scf.sfx2c(mf)
    if family == "nv":
        mf = mf.density_fit()
        mf.grids.level = 4
    mf.max_memory = int(os.environ.get("PYSCF_MAX_MEMORY", "16000"))
    return mf


def reference(spec, path, restore=False, conventional=False):
    mf = rdks(spec, conventional=conventional)
    mf.chkfile = str(path)
    if restore:
        mf.__dict__.update(lib.chkfile.load(str(path),"scf"))
        mf.converged = True
        return mf
    mf.max_cycle = 200
    mf.conv_tol = 1e-9
    mf.kernel()
    if not mf.converged:
        density = mf.make_rdm1()
        retry = mf.newton()
        retry.max_cycle = 100
        retry.kernel(dm0=density)
        mf = retry
    if not mf.converged:
        raise RuntimeError("SCF failed to converge")
    mo, _, stable, _ = mf.stability(return_status=True)
    if not stable:
        mf.kernel(dm0=mf.make_rdm1(mo, mf.mo_occ))
        _, _, stable, _ = mf.stability(return_status=True, tol=1e-7, nroots=5)
    if not (mf.converged and stable):
        raise RuntimeError("Reference failed internal stability checks")
    order = np.argsort(-mf.mo_occ, kind="stable")
    mf.mo_coeff = mf.mo_coeff[:,order]
    mf.mo_energy = mf.mo_energy[order]
    mf.mo_occ = mf.mo_occ[order]
    lib.chkfile.dump(str(path),"scf",dict(mo_coeff=mf.mo_coeff, mo_occ=mf.mo_occ,
                                         mo_energy=mf.mo_energy, e_tot=mf.e_tot))
    print("REFERENCE", mf.e_tot, "archived", spec["archived_roks_energy_ha"], flush=True)
    return mf


def packed_spin_flip(solver):
    v = _asnumpy(solver.v)
    dim = solver.nc*solver.nv + solver.nc*solver.no + solver.no*solver.nv
    n = solver.no
    oo = (_asnumpy(solver.vects) @ v[dim:]).reshape(n,n,-1)
    diag = np.einsum("iik->ik",oo)
    off = oo - np.einsum("ik,ij->ijk",diag,np.eye(n))
    return np.vstack((v[:dim],off.reshape(n*n,-1),diag))


def root_state(energy, vectors, count=None):
    return list(zip(energy[:count],vectors.T[:count]))


def verify(solver, roots):
    if len(solver.e) != roots or not np.asarray(_asnumpy(solver.converged)).all():
        raise RuntimeError(f"{type(solver).__name__} did not converge all {roots} requested roots")


def response(spec, mf, out, use_gpu=False):
    roots = spec["roots"]
    family = spec["family"]
    heavy = family in {"atomic","diatomic","octahedral"}
    if use_gpu:
        import cupy as cp
        import gpu4pyscf.dft as gdft
        free, total = cp.cuda.runtime.memGetInfo()
        print("GPU memory free/total",free,total,flush=True)
        set_backend("gpu")
        gpu_mf = gdft.ROKS(mf.mol, xc=mf.xc).density_fit(auxbasis=mf.with_df.auxbasis)
        gpu_mf.grids.level = mf.grids.level
        for attr in ("mo_coeff","mo_occ","mo_energy"):
            setattr(gpu_mf,attr,cp.asarray(getattr(mf,attr)))
        gpu_mf.converged = True
        gpu_mf.e_tot = mf.e_tot
        gpu_mf.max_memory = mf.max_memory
        mf = gpu_mf
    backend = "gpu" if use_gpu else "cpu"
    if family != "diradical":
        with timed("XTDA"):
            td = XTDA(mf, davidson_backend=backend,
                      davidson_matvec_batch_size=2 if family=="nv" else None)
            if family == "carbonyl":
                td.kernel(nstates=roots, init_space=td.init_guess(roots+8))
            else:
                td.kernel(nstates=roots)
            verify(td,roots)
            spin_conserving = dict(so_e=_asnumpy(td.e),so_v=_asnumpy(td.v))
    else:
        spin_conserving = dict(so_e=np.zeros(0),so_v=np.zeros((0,0)))
    for label in (["MCOL"] if family=="nv" else list(KERNELS)):
        method = KERNELS[label]
        with timed(label+" XSF-TDA"):
            options = {"delta_a_diag_method": "df", "davidson_matvec_batch_size": 2} if family=="nv" else {}
            xsf = XSF_TDA_down(mf,method=method,SA=3,collinear_samples=20,
                               davidson_backend=backend,**options)
            xsf.kernel(nstates=roots, remove=True)
            verify(xsf,roots)
        up = dict(sp_e=np.zeros(0),sp_v=np.zeros((0,0)))
        if heavy:
            with timed(label+" SF-TDA-up"):
                td_up = SF_TDA_up(mf,method=method,collinear_samples=20)
                td_up.kernel(nstates=roots)
                verify(td_up,roots)
                up = dict(sp_e=_asnumpy(td_up.e),sp_v=_asnumpy(td_up.v))
        save_npz(out/f"{label}-response.npz",sm_e=_asnumpy(xsf.e),sm_v=packed_spin_flip(xsf),
                 backend=backend, **spin_conserving, **up)


def mo_soc(mf, spec):
    relativistic = spec["family"] in {"atomic","diatomic","octahedral"}
    with timed("AO SOC"):
        workers = min(lib.num_threads(),6)
        ao = get_soDKH1_somf(mf,mf.mol,lib.param.LIGHT_SPEED,
                            iop="x2c" if relativistic else "bp", use_1c=True,
                            include_mf2e=True, mf2e_impl="block-par", nproc=workers, backend="cpu")
    with timed("AO to MO SOC"):
        c = np.asfortranarray(mf.mo_coeff)
        return np.stack([c.T @ a @ c for a in ao])


def solve_si(mf, mo, states, path):
    with timed(path.stem+" SOC-SI"):
        si = SI_driver(mf=mf,S=mf.mol.spin/2,Vso=mo,states=states,cal_osc=False,backend="cpu")
        h = np.asarray(si.make_heff())
        np.testing.assert_allclose(h,h.conj().T,atol=1e-10,rtol=0)
        es, vec = np.linalg.eigh(h)
        labels = np.array([si.cal_pos(i) for i in range(si.dim_hso)])
        save_npz(path, hso_ha=si.hso, heff_ha=h, energy_ha=es, energy_ev=es*ha2eV,
                 vector=vec,state_labels_S_M_index_igs=labels)
        print("SOC levels (eV relative to lowest)",(es-es[0])*ha2eV,flush=True)
        for i, left in enumerate(labels):
            if left[1] != -left[0]:
                continue
            li = np.where((labels[:,0]==left[0])&(labels[:,2]==left[2])&(labels[:,3]==left[3]))[0]
            for j,right in enumerate(labels):
                if j<i or right[1] != -right[0]:
                    continue
                ri = np.where((labels[:,0]==right[0])&(labels[:,2]==right[2])&(labels[:,3]==right[3]))[0]
                print("SOCC [S,M,index,reference]",left.tolist(),right.tolist(),
                      np.linalg.norm(np.asarray(si.hso)[np.ix_(li,ri)])*ha2eV*eV2cm_1,flush=True)


def soc(spec,mf,out):
    mo=mo_soc(mf,spec)
    if spec["family"]=="nv":
        save_npz(out/"SOC-integrals.npz", vso_mo_ha=mo)
    for label in (["MCOL"] if spec["family"]=="nv" else list(KERNELS)):
        with np.load(out/f"{label}-response.npz") as v:
            count=3 if spec["family"]=="nv" else None
            states={channel:root_state(v[tag+"_e"],v[tag+"_v"],count)
                    for tag,channel in (("sm","|S->"),("so","|So>"),("sp","|S+>"))}
            solve_si(mf,mo,states,out/f"{label}-soc.npz")
            if spec["family"]=="nv":
                nc=int(np.count_nonzero(mf.mo_occ==2))
                nv=int(np.count_nonzero(mf.mo_occ==0))
                states["|So>"]=[(e,np.r_[x[:-nc*nv],-x[-nc*nv:]]) for e,x in states["|So>"]]
                solve_si(mf,mo,states,out/"MCOL-soc-old-CV1.npz")


def conventional_tda(spec,out):
    with timed("RKS"):
        mf=reference(spec,out/"RKS.chk",conventional=True)
    roots=5 if spec["family"]=="diradical" else spec["roots"]
    states={"|S->":[]}
    for singlet,label in ((True,"|So>"),(False,"|S+>")):
        with timed("RKS TDA "+label):
            td=tddft.TDA(mf)
            td.singlet=singlet
            td.max_cycle=200
            td.nstates=roots
            td.positive_eig_threshold=-np.inf if spec["family"]=="diradical" else 1e-3
            td.kernel()
            if len(td.e)!=roots or not all(td.converged):
                print("Retrying conventional TDA with a larger initial subspace",flush=True)
                td.kernel(x0=td.init_guess(mf, nstates=roots+8))
            if len(td.e)!=roots or not all(td.converged):
                raise RuntimeError(f"Conventional TDA {label} did not converge all roots")
            td.analyze()
            vectors=np.column_stack([x.ravel()/np.linalg.norm(x) for x,_ in td.xy])
            save_npz(out/("RKS-"+("singlet" if singlet else "triplet")+".npz"),
                     energy_ha=td.e, vectors=vectors)
            states[label]=root_state(td.e,vectors)
    solve_si(mf,mo_soc(mf,spec),states,out/"RKS-TDA-soc.npz")


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("index",type=int)
    ap.add_argument("stage",choices=["all","roks","response","soc","tda"])
    ap.add_argument("--gpu",action="store_true")
    args=ap.parse_args()
    lib.num_threads(int(os.environ.get("SLURM_CPUS_PER_TASK","2")))
    spec=json.loads((ROOT/"inputs.json").read_text())[args.index]
    out=ROOT/"results"/spec["name"]
    out.mkdir(parents=True,exist_ok=True)
    print("RUN",json.dumps(spec),args.stage,"Python",platform.python_version(),
          "PySCF",pyscf.__version__,"LibXC",dft.libxc.__version__,"threads",lib.num_threads(),flush=True)
    checkpoint=out/"ROKS.chk"
    if args.stage in ("all","roks"):
        with timed("ROKS"):
            mf=reference(spec,checkpoint)
    elif args.stage!="tda":
        mf=reference(spec,checkpoint,restore=True)
    if args.stage in ("all","response"):
        response(spec,mf,out,use_gpu=args.gpu)
    if args.stage in ("all","soc"):
        soc(spec,mf,out)
    if args.stage=="tda":
        conventional_tda(spec,out)
    print("COMPLETE",args.stage,spec["name"],"wall_seconds",monotonic()-START,flush=True)


if __name__=="__main__":
    main()
