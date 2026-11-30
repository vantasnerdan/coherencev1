"""Evaluate one SHA-bound frozen thermal frame without geometry relaxation."""
import argparse
from importlib.metadata import version
import os
from pathlib import Path
import shlex

import numpy as np

from candidate import Candidate, sha
from thermal_frames import load_frame, write_json

PAW = {
    'Pd.10.PBE.gz': '3c6cfd1de7e6d6815d58c9521b2bc7cec27ede8e83554ed1f0151f979761bbb4',
    'H.PBE.gz': '3136ad73c02d471f99dd5f82e451b2061952970556a260d38b53b5020dc94ae7',
}
SCHEMA = 'g17-thermal-point-v1'


def candidate_point(a, atoms, row):
    atoms.calc = calc = Candidate(a.model, a.potential)
    try:
        forces = atoms.get_forces()
        energy = atoms.get_potential_energy()
    finally:
        calc.clean()
    if not np.isfinite(forces).all() or not np.isfinite(energy) or forces.shape != (len(atoms), 3):
        raise ValueError('Invalid native candidate results')
    executable = Path(shlex.split(os.environ['LAMMPS_COMMAND'])[0]).resolve()
    a.output.mkdir(parents=True, exist_ok=False)
    return dict(row, model=a.model, energy_eV=float(energy), forces_eV_A=forces.tolist(),
                potential_sha256=calc.model_sha256, executable_sha256=sha(executable))


def gpaw_point(a, atoms, row):
    import gpaw
    from gpaw import Mixer, PW
    from gpaw.mpi import world
    from gpaw.new.ase_interface import GPAW

    if (version('gpaw'), version('ase')) != ('26.7.0', '3.29.0'):
        raise ValueError('Wrong GPAW/ASE release')
    ranks = tuple(map(int, a.cores.split(',')))
    if len(ranks) != world.size or len(set(ranks)) != world.size or not set(ranks) <= os.sched_getaffinity(0):
        raise ValueError('MPI size or process affinity is not the registered layout')
    os.sched_setaffinity(0, {ranks[world.rank]})
    if {file: sha(a.paw/file) for file in PAW} != PAW:
        raise ValueError('Wrong PAW setup bytes')
    gpaw.setup_paths[:] = [str(a.paw.resolve())]
    electrons = int(np.where(atoms.numbers == 46, 10, 1).sum())
    mesh = [a.mesh]*3
    opts = dict(xc='PBE', setups={'Pd': '10', 'H': 'paw'}, charge=0, spinpol=False, nbands=electrons//2+32,
                symmetry=dict(point_group=False, time_reversal=True), maxiter=150,
                convergence=dict(energy=1e-7, density=1e-5, eigenstates=4e-8, forces=2e-4, bands='occupied'),
                kpts=dict(size=mesh, gamma=True), occupations=dict(name='methfessel-paxton', width=.10, order=0),
                eigensolver='davidson', parallel=dict(kpt=world.size, domain=1, band=1))
    spec = dict(row, model='gpaw', mesh=a.mesh, calculator=dict(opts, cutoff_eV=500, mixer=[.05, 7, 60], paw_sha256=PAW,
                                                                  expected_electrons=electrons))
    if world.rank == 0:
        a.output.mkdir(parents=True, exist_ok=False)
        write_json(a.output/'specification.json', spec)
        print(f'G17_POINT_START {a.frame_id} k{a.mesh}', flush=True)
    world.barrier()
    atoms.calc = calc = GPAW(**opts, mode=PW(500), mixer=Mixer(.05, 7, 60), communicator=world,
                           txt=str(a.output/'scf.log'))
    forces = atoms.get_forces()
    free = float(atoms.get_potential_energy(force_consistent=True))
    extrapolated = float(atoms.get_potential_energy())
    wfs = calc.dft.ibzwfs
    _, occ = wfs.get_all_eigs_and_occs(broadcast=True)
    weights = np.asarray(calc.get_k_point_weights())
    occupied = float(2*np.dot(weights, occ[0].sum(axis=1)))
    tail = float(occ[0, :, -1].max())
    steps = int(calc.get_number_of_iterations())
    bz, ibz = calc.get_bz_k_points(), calc.get_ibz_k_points()
    if not (forces.shape == (len(atoms), 3) and np.isfinite(forces).all() and np.isfinite([free, extrapolated]).all()
            and wfs.nspins == 1 and wfs.spin_degeneracy == 2 and abs(occupied-electrons) < 1e-8
            and calc.get_number_of_electrons() == electrons and calc.get_number_of_bands() == opts['nbands']
            and -1e-12 <= occ.min() <= occ.max() <= 1+1e-12 and 0 <= tail <= 1e-6
            and 0 < steps <= opts['maxiter'] and len(bz) == a.mesh**3 and len(ibz) == len(weights)
            and abs(weights.sum()-1) < 1e-12 and calc.dft.scf_loop.update_density_and_potential
            and np.array_equal(atoms.positions, calc.atoms.positions) and np.array_equal(atoms.positions, row['positions_A'])):
        raise ValueError(f'Invalid frozen GPAW state: electrons={occupied:g} tail={tail:g} steps={steps}')
    if world.rank != 0:
        return None
    return dict(spec, forces_eV_A=forces.tolist(), energy_free_eV=free, energy_extrapolated_eV=extrapolated,
                electron_count=occupied, maximum_last_band_occupation=tail, scf_iterations=steps,
                bz_kpoints=bz.tolist(), ibz_kpoints=ibz.tolist(), ibz_weights=weights.tolist())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='command', required=True)
    native = sub.add_parser('gpaw')
    native.add_argument('--cores', required=True)
    native.add_argument('--paw', required=True, type=Path)
    native.add_argument('--mesh', required=True, type=int, choices=(3, 4, 5))
    candidate = sub.add_parser('candidate')
    candidate.add_argument('--model', required=True, choices=('ace-d3', 'zhou'))
    candidate.add_argument('--potential', required=True, type=Path)
    for cmd in sub.choices.values():
        cmd.add_argument('--frame', required=True, type=Path)
        cmd.add_argument('--frame-id', required=True)
        cmd.add_argument('--frame-sha256', required=True)
        cmd.add_argument('--output', required=True, type=Path)
    a = p.parse_args()
    atoms, geometry, _ = load_frame(a.frame, a.frame_sha256, a.frame_id)
    row = dict(geometry, schema=SCHEMA, pbc=atoms.pbc.tolist(),
               producer=dict(script_sha256=sha(__file__), ase=version('ase'), numpy=version('numpy')))
    result = (gpaw_point if a.command == 'gpaw' else candidate_point)(a, atoms, row)
    if result is not None:
        write_json(a.output/'point.json', result)
        tag = f'k{a.mesh}' if a.command == 'gpaw' else a.model
        print(f'G17_POINT_DONE {a.frame_id} {tag} {sha(a.output/"point.json")}', flush=True)


if __name__ == '__main__':
    main()
