"""One identical-geometry GPAW PBE energy and force evaluation per frozen G17 coupon."""
import argparse
from hashlib import file_digest
from importlib.metadata import version
from pathlib import Path
import os

import numpy as np

from frames import CASES, MANIFEST_SHA, manifest, read_frame, require, write_json

PAW = {
    'Pd.10.PBE.gz': (106793,'3c6cfd1de7e6d6815d58c9521b2bc7cec27ede8e83554ed1f0151f979761bbb4'),
    'H.PBE.gz': (12501,'3136ad73c02d471f99dd5f82e451b2061952970556a260d38b53b5020dc94ae7'),
}
SCHEMA = 'g17-frozen-pdd-frame-gpaw-v1'


def identity(path):
    with path.open('rb') as source:
        return dict(file=path.name,sha256=file_digest(source,'sha256').hexdigest(),bytes=path.stat().st_size)


def profile(case, atoms, n):
    electrons=int(np.where(atoms.numbers==46,10,1).sum())
    occupations=dict(name='methfessel-paxton',width=.10,order=0)
    return dict(kmesh=[n,n,1 if case=='thermal-surface' else n],gamma=True,occupations=occupations,
                nbands=electrons//2+32,expected_electrons=electrons,cutoff_eV=500,xc='PBE',charge=0,
                spinpol=False,setups={'Pd':'10','H':'paw'},symmetry=dict(point_group=False,time_reversal=True),
                convergence=dict(energy=1e-7,density=1e-5,eigenstates=4e-8,forces=2e-4,bands='occupied'),maxiter=150)


def setup_bindings(folder):
    pins={f:identity(folder/f) for f in PAW}
    require(all((pins[k]['bytes'],pins[k]['sha256'])==v for k,v in PAW.items()),'PAW source bytes changed')
    return pins


def capture(atoms, spec):
    calc=atoms.calc
    f=atoms.get_forces()
    free=float(atoms.get_potential_energy(force_consistent=True))
    ex=float(atoms.get_potential_energy())
    cfg=spec['calculator']
    w=calc.dft.ibzwfs
    _, occ=w.get_all_eigs_and_occs(broadcast=True)
    weights=np.asarray(calc.get_k_point_weights())
    electrons=float(2*np.dot(weights,occ[0].sum(axis=1)))
    tail=float(occ[0,:,-1].max())
    niter=int(calc.get_number_of_iterations())
    ibz=calc.get_ibz_k_points()
    bz=calc.get_bz_k_points()
    require(w.nspins==1 and w.spin_degeneracy==2 and calc.get_number_of_bands()==cfg['nbands']
            and calc.get_number_of_electrons()==cfg['expected_electrons'] and abs(electrons-cfg['expected_electrons'])<1e-8
            and -1e-12<=occ.min()<=occ.max()<=1+1e-12 and 0<=tail<=1e-6
            and len(bz)==np.prod(cfg['kmesh']) and len(ibz)==len(weights) and abs(weights.sum()-1)<1e-12
            and 0<niter<=cfg['maxiter'] and calc.dft.scf_loop.update_density_and_potential
            and np.array_equal(atoms.positions,calc.atoms.positions)
            and np.isfinite(f).all() and np.isfinite([free,ex]).all(), 'GPAW frozen state, occupation, or k mesh not qualified')
    return dict(schema=SCHEMA,specification=spec,symbols=atoms.get_chemical_symbols(),positions_A=atoms.positions.tolist(),
                masses_u=atoms.get_masses().tolist(),cell_A=atoms.cell.array.tolist(),pbc=atoms.pbc.tolist(),
                energy_free_eV=free,energy_extrapolated_eV=ex,forces_eV_A=f.tolist(),net_force_eV_A=f.sum(axis=0).tolist(),
                electron_count=electrons,maximum_last_band_occupation=tail,scf_iterations=niter,
                bz_kpoints=bz.tolist(),ibz_kpoints=ibz.tolist(),ibz_weights=weights.tolist())


def run(a):
    import gpaw
    from gpaw import Mixer, PW
    from gpaw.mpi import world
    from gpaw.new.ase_interface import GPAW

    require((version('gpaw'),version('ase'))==('26.7.0','3.29.0'),'Wrong GPAW/ASE version')
    ranks=tuple(map(int,a.cores.split(',')))
    require(len(ranks)==len(set(ranks))==world.size and set(ranks)<=os.sched_getaffinity(0),'Unexpected CPU affinity')
    os.sched_setaffinity(0,{ranks[world.rank]})
    atoms, frame, source=read_frame(a.frames,a.case,manifest(a.frames))
    cfg=profile(a.case,atoms,a.mesh)
    spec=dict(case=a.case,primitive_lateral_mesh_n=a.mesh,frame=source,manifest_sha256=MANIFEST_SHA,
              stable_source_native_ids=frame['source_native_id'].tolist(),calculator=cfg,PAW=setup_bindings(a.paw),
              producer=[identity(Path(__file__)),identity(Path(__file__).with_name('frames.py'))])
    gpaw.setup_paths[:]=[str(a.paw.resolve())]
    if world.rank==0:
        a.output.mkdir(parents=True,exist_ok=False)
        write_json(a.output/'specification.json',spec)
        print(f'G17_FROZEN_START {a.case} k{a.mesh}',flush=True)
    world.barrier()
    opts=('xc','setups','charge','spinpol','symmetry','convergence','maxiter','nbands')
    atoms.calc=GPAW(**{k:cfg[k] for k in opts},mode=PW(cfg['cutoff_eV']),kpts=dict(size=cfg['kmesh'],gamma=True),
                    occupations=cfg['occupations'],mixer=Mixer(.05,7,60),eigensolver='davidson',
                    communicator=world,parallel=dict(kpt=world.size,domain=1,band=1),txt=str(a.output/'scf.log'))
    row=capture(atoms,spec)
    if world.rank==0:
        write_json(a.output/'point.json',row)
        print(f'G17_FROZEN_DONE {a.case} k{a.mesh}',flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('case',choices=CASES)
    p.add_argument('--mesh',type=int,choices=(3,4,5),required=True)
    p.add_argument('--frames',type=Path,required=True)
    p.add_argument('--paw',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--cores',required=True)
    run(p.parse_args())


if __name__=='__main__':
    main()
