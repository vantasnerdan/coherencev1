"""Relax Pd27D sites and run source-bound, force-consistent climbing-image NEB."""
import argparse
import os
import traceback
from importlib.metadata import version
from pathlib import Path
from shlex import split
from shutil import which

import numpy as np
from ase import Atoms
from ase.calculators.singlepoint import SinglePointCalculator
from ase.constraints import FixAtoms, FixSubsetCom
from ase.geometry import find_mic
from ase.mep import NEB
from ase.optimize import FIRE, LBFGS
from ase.parallel import DummyMPI

from hop_input import array, check_pin, file_pin, load_seed, publish, read_json, require, same

SCHEMA = 'g17-dilute-hop-neb-v1'
FRAME = 'g17-dilute-hop-evaluation-v1'
REFINEMENT = 'g17-dilute-hop-refinement-v1'
MODEL_SHA = {
    'ace-d3': 'ab6a56f93d2e89570825930299f20174b2251bd177e7d76840066bc396037705',
    'zhou': 'bd816b2f8510b1642671afd0dd15bc4590df2fb6ed3cce585b3f9ca7ae06e7b5',
}
SITE_INDEX = {'O0': 0, 'T': 3, 'O1': 6}
SPRING = 0.1  # eV/Å²
T_ESCAPE_A = .35  # local departure criterion, not a search over all tetra basins
CURVATURE_FLOOR = .10  # eV/Å²; finite-displacement sign resolution, not a DFT error bar


class PdFrame(FixSubsetCom):
    """Use the Pd centroid as translation gauge; never freeze an internal Pd coordinate."""
    def adjust_positions(self, atoms, new):
        new[self.index] -= (new[self.index] - atoms.positions[self.index]).mean(axis=0)


class ForceConsistentAtoms(Atoms):
    """ASE NEB requests the default energy for tangent and climbing-image selection."""
    def get_potential_energy(self, force_consistent=True, apply_constraint=True):
        return super().get_potential_energy(force_consistent=force_consistent, apply_constraint=apply_constraint)


def atom_fmax(forces):
    return float(np.linalg.norm(forces, axis=-1).max())


def snapshot(atoms, h):
    force = array(atoms.get_forces(apply_constraint=False), (28, 3))
    energy = float(atoms.get_potential_energy(force_consistent=True))
    require(np.isfinite(energy), 'Nonfinite force-consistent energy')
    row = dict(positions_A=atoms.positions.tolist(), forces_eV_A=force.tolist(), energy_eV=energy)
    if h.pbe:
        calc = atoms.calc
        cfg = h.identity['parameters']
        topology = calc.dft.ibzwfs
        row.update(energy_extrapolated_eV=float(atoms.get_potential_energy(force_consistent=False)),
                   electron_count=float(calc.get_number_of_electrons()), bands=int(calc.get_number_of_bands()),
                   scf_iterations=int(calc.get_number_of_iterations()), ibz_kpoints=calc.get_ibz_k_points().tolist())
        require(row['electron_count'] == cfg['expected_electrons'] and row['bands'] == cfg['nbands']
                and np.isfinite(row['energy_extrapolated_eV']) and np.array_equal(calc.atoms.positions, atoms.positions)
                and 0 < row['scf_iterations'] <= cfg['maxiter'] and len(row['ibz_kpoints']) == int(np.prod(cfg['kmesh']))
                and topology.kpt_comm.size == h.comm.size and topology.domain_comm.size == topology.band_comm.size == 1
                and calc.dft.scf_loop.update_density_and_potential, 'Native PBE or MPI topology differs')
    return row


class Hamiltonian:
    def __init__(self, model, seed, paw, model_file, mesh):
        ase = version('ase')
        require(ase == '3.29.0', f'ASE 3.29.0 required, found {ase}')
        self.identity = dict(model=model, ase_version=ase)
        self.pbe = model == 'pbe'
        if self.pbe:
            require(paw is not None and model_file is None, 'PBE requires --paw and no --model-file')
            import gpaw
            from gpaw import FermiDirac, Mixer, PW
            from gpaw.mpi import world
            from gpaw.new.ase_interface import GPAW

            gpaw_version = version('gpaw')
            require(gpaw_version == '26.7.0', f'GPAW 26.7.0 required, found {gpaw_version}')
            self.comm = world
            require(mesh**3 % world.size == 0, f'Use k-only MPI ranks dividing {mesh}³')
            paw = paw.resolve()
            pins = {name: file_pin(paw / name) for name in seed['paw_files']}
            for name, pin in pins.items():
                check_pin(pin, seed['paw_files'][name]['sha256'], seed['paw_files'][name]['bytes'])
            gpaw.setup_paths[:] = [str(paw)]
            cfg = dict(seed['pbe_calculator'], kmesh=[mesh] * 3)
            keys = ('xc', 'convergence', 'setups', 'charge', 'spinpol', 'eigensolver', 'symmetry', 'maxiter', 'nbands')
            self.identity.update(gpaw_version=gpaw_version, parameters=cfg, paw=pins, energy='force-consistent PBE free energy',
                                 mixer=[0.04, 7, 80], ranks=world.size)

            def calculator(log):
                return GPAW(**{key: cfg[key] for key in keys}, mode=PW(cfg['cutoff_eV']),
                            kpts={'size': cfg['kmesh'], 'gamma': cfg['gamma']},
                            occupations=FermiDirac(cfg['smear_eV']), mixer=Mixer(.04, 7, 80),
                            parallel={'kpt': world.size, 'domain': 1, 'band': 1}, communicator=world, txt=str(log))
        else:
            require(model_file is not None and paw is None, 'Candidate requires --model-file and no --paw')
            require(all(int(os.environ.get(k, '1')) == 1 for k in ('OMPI_COMM_WORLD_SIZE', 'PMI_SIZE', 'MV2_COMM_WORLD_SIZE')),
                    'Run LAMMPS candidate paths serially')
            from candidate import Candidate

            self.comm = DummyMPI()
            pin = file_pin(model_file)
            check_pin(pin, MODEL_SHA[model], None)
            command = os.environ['LAMMPS_COMMAND']
            executable = which(split(command)[0])
            require(executable is not None, 'Cannot locate LAMMPS_COMMAND executable')
            self.identity.update(model_file=pin, energy='native LAMMPS potential energy',
                                 lammps_command=command, lammps_executable=file_pin(executable),
                                 candidate_source=file_pin(Path(__file__).with_name('candidate.py')))

            def calculator(log):
                return Candidate(model, Path(pin['path']))
        self.calculator = calculator


class Run:
    def __init__(self, seed, input_pin, hamiltonian, output, protocol, resume):
        self.seed, self.input_pin, self.h = seed, input_pin, hamiltonian
        self.out = output.resolve()
        self.protocol = protocol
        self.driver_pin = file_pin(__file__)
        self.binding = dict(input_sha256=input_pin['sha256'], hamiltonian=hamiltonian.identity, protocol=protocol,
                            driver_sha256=self.driver_pin['sha256'])
        self.resume_pin, self.resume = None, None
        self.completed = {}
        self.last_evaluations = {}
        self.stage = 'initialize'
        self.geometry = {k: seed[k] for k in ('cell_A', 'pbc', 'symbols', 'masses_u', 'indices')}
        self.seed_positions = [np.asarray(image['positions_A']) for image in seed['band']]
        self.reference_positions = self.seed_positions[0]
        self.seed_positions = [self.align(x) for x in self.seed_positions]
        if resume is not None:
            self.resume, self.resume_pin = resume
            self.check_evaluation(self.resume)
            self.completed = dict(self.resume['completed'])

    def root(self, action):
        comm = self.h.comm
        error = None
        failed = np.zeros(1, dtype=np.int32)
        if comm.rank == 0:
            try:
                value = action()
            except Exception as exc:
                error = exc
                failed[0] = 1
        if comm.size > 1:
            comm.broadcast(failed, 0)
        if error is not None:
            raise error
        if failed[0]:
            raise RuntimeError('Rank zero could not archive native output')
        if comm.rank == 0:
            return value

    def start(self):
        self.root(lambda: self.out.mkdir(parents=True, exist_ok=False))
        self.root(lambda: publish(self.out / 'specification.json', self.base()))

    def base(self):
        return dict(input=self.input_pin, g14_summary=self.seed['g14_summary'],
                    driver=self.driver_pin, binding=self.binding,
                    geometry=self.geometry, seed_images=[dict(fraction=p['fraction'], source=p['source'],
                                                              derivation=p['derivation']) for p in self.seed['band']],
                    resume=self.resume_pin, restart_scope='geometry only; no optimizer or SCF state restored')

    def align(self, xyz):
        displacement, _ = find_mic(xyz - self.reference_positions, self.seed['cell_A'], self.seed['pbc'])
        return self.reference_positions + displacement - displacement[:-1].mean(axis=0)

    def atoms(self, xyz, *, fixed_d=False, gauge=True):
        atoms = ForceConsistentAtoms(self.seed['symbols'], positions=array(xyz, (28, 3)), cell=self.seed['cell_A'],
                                     pbc=self.seed['pbc'], masses=self.seed['masses_u'])
        if gauge:
            atoms.set_constraint([PdFrame(indices=range(27)), *([FixAtoms(indices=[27])] if fixed_d else [])])
        return atoms

    def archive(self, record, step):
        record = dict(record, schema=FRAME, binding=self.binding, stage=self.stage, ionic_step=step,
                      completed=self.completed.copy())
        name = f'{self.stage}-{step:04d}.json'
        pin = self.root(lambda: publish(self.out / name, record))
        # Every rank keeps the same keys; only rank zero needs the filesystem pins for output.
        self.last_evaluations[self.stage] = pin
        return record, pin

    def check_evaluation(self, frame):
        saved = frame['binding']
        require(frame['schema'] == FRAME and saved == self.binding, 'Checkpoint seed, Hamiltonian or tolerances differ')
        for image in frame['images']:
            array(image['positions_A'], (28, 3))
            array(image['forces_eV_A'], (28, 3))
            require(np.isfinite(image['energy_eV']), 'Checkpoint contains nonfinite energy')

    def previous(self, stage):
        # Prior completed stages are explicitly hashed by the selected restart frame.
        if self.resume is not None and stage in self.resume['completed']:
            pin = self.resume['completed'][stage]
            frame, _ = read_json(pin['path'], pin['sha256'], pin['bytes'])
            self.check_evaluation(frame)
            require(frame['stage'] == stage and (frame['converged'] or frame.get('escaped') is True),
                    f'Invalid completed stage in restart: {stage}')
            return frame, pin
        return None

    def position_restart(self, stage, count):
        if self.resume is None or self.resume['stage'] != stage:
            return None
        require(len(self.resume['images']) == count, f'Checkpoint image count differs: {stage}')
        return [image['positions_A'] for image in self.resume['images']]

    def complete(self, stage, frame, pin):
        if frame['converged'] or frame.get('escaped') is True:
            self.completed[stage] = pin
        return frame, pin

    def drift(self, xyz, reference):
        displacement, _ = find_mic(np.asarray(xyz) - reference, self.seed['cell_A'], self.seed['pbc'])
        return float(np.linalg.norm(displacement[-1] - displacement[:-1].mean(axis=0)))

    def relax(self, stage, xyz, fmax, *, fixed_d=False, tetra=None):
        self.stage = stage
        previous = self.previous(stage)
        if previous is not None:
            return previous
        initial = self.position_restart(stage, 1)
        atoms = self.atoms(initial[0] if initial is not None else xyz, fixed_d=fixed_d)
        atoms.calc = self.h.calculator(self.out / f'{stage}.scf')
        with LBFGS(atoms, logfile=None, maxstep=.10, comm=self.h.comm) as optimizer:
            for met in optimizer.irun(fmax=fmax, steps=self.protocol_steps):
                row = snapshot(atoms, self.h)
                drift = self.drift(row['positions_A'], tetra) if tetra is not None else None
                escaped = drift is not None and drift > T_ESCAPE_A
                result = dict(images=[row], fmax_eV_A=atom_fmax(atoms.get_forces()), target_fmax_eV_A=fmax,
                              converged=bool(met), escaped=escaped, tetra_seed_drift_A=drift)
                frame, pin = self.archive(result, optimizer.nsteps)
                if escaped:
                    break
        if not self.h.pbe:
            atoms.calc.clean()
        return self.complete(stage, frame, pin)

    def candidates_curvature(self, tetra):
        xyz = np.asarray(tetra['positions_A'])
        rounds = []
        for delta in (.04, .02):
            columns, probes = [], []
            for axis in range(3):
                pair = []
                for sign, tag in ((-1, 'm'), (1, 'p')):
                    offset = np.eye(3)[axis] * (sign * delta)
                    displaced = xyz.copy()
                    displaced[-1] += offset
                    stage = f'tetra-probe-{round(1000 * delta):02d}-{axis}-{tag}'
                    step, pin = self.relax(stage, displaced, min(.002, self.protocol['fmax_eV_A']), fixed_d=True)
                    sample = step['images'][0]
                    require(same(sample['positions_A'][-1], displaced[-1]), 'Resumed probe moved its fixed D')
                    pair.append(np.asarray(sample['forces_eV_A'][-1]))
                    probes.append(dict(offset_A=offset.tolist(), raw_D_force_eV_A=pair[-1].tolist(),
                                       energy_eV=sample['energy_eV'], host_fmax_eV_A=step['fmax_eV_A'], source=pin))
                    if not step['converged']:
                        return dict(status='tetra_curvature_unresolved', evidence=dict(rounds=rounds, partial_probes=probes))
                columns.append((pair[0] - pair[1]) / (2 * delta))
            hessian = np.array(columns).T
            anti = float(np.abs(hessian - hessian.T).max())
            eigs, vectors = np.linalg.eigh((hessian + hessian.T) / 2)
            floor = max(CURVATURE_FLOOR, anti)
            if rounds:
                floor = max(floor, float(np.abs(eigs - rounds[-1]['eigenvalues_eV_A2']).max()))
            rounds.append(dict(displacement_A=delta, probes=probes, force_curvature_eV_A2=hessian.tolist(),
                               eigenvalues_eV_A2=eigs.tolist(), max_antisymmetry_eV_A2=anti, sign_floor_eV_A2=floor))
            if anti <= CURVATURE_FLOOR and abs(eigs[0]) > floor:
                evidence = dict(rounds=rounds, scope='host-relaxed D Cartesian curvature; not a complete Pd+D Hessian')
                if eigs[0] < 0.:
                    return dict(status='tetra_negative_curvature', evidence=evidence)
                kick = xyz.copy()
                kick[-1] += delta * vectors[:, 0]
                free, pin = self.relax('tetra-return', kick, min(.003, self.protocol['fmax_eV_A']), tetra=xyz)
                drift = free['tetra_seed_drift_A']
                evidence['return'] = dict(source=pin, converged=free['converged'], residual_eV_A=free['fmax_eV_A'],
                                          final_displacement_A=drift, weakest_direction=vectors[:, 0].tolist())
                if free['escaped']:
                    return dict(status='tetra_escaped', evidence=evidence)
                if free['converged'] and drift < delta / 2:
                    return dict(status='tetra_local_minimum', evidence=evidence)
                return dict(status='tetra_return_unresolved', evidence=evidence)
        return dict(status='tetra_curvature_unresolved', evidence=dict(rounds=rounds))

    def band(self, stage, indices, start, end):
        self.stage = stage
        previous = self.previous(stage)
        if previous is not None:
            return previous
        # A restart seeds interior positions; both physically relaxed endpoints remain fixed.
        saved = self.position_restart(stage, len(indices))
        inner = saved[1:-1] if saved is not None else [self.seed_positions[i] for i in indices[1:-1]]
        images = [self.atoms(x) for x in [start['positions_A'], *inner, end['positions_A']]]
        for atom, endpoint in ((images[0], start), (images[-1], end)):
            atom.calc = SinglePointCalculator(atom, energy=endpoint['energy_eV'], free_energy=endpoint['energy_eV'],
                                               forces=np.asarray(endpoint['forces_eV_A']))
        for i, atom in enumerate(images[1:-1], start=1):
            atom.calc = self.h.calculator(self.out / f'{stage}-image-{i:02d}.scf')
        neb = NEB(images, k=SPRING, method='improvedtangent', climb=True, parallel=False,
                  dynamic_relaxation=False, world=self.h.comm)
        fmax = self.protocol['fmax_eV_A']
        with FIRE(neb, logfile=None, dt=.12, maxstep=.12, comm=self.h.comm) as optimizer:
            for met in optimizer.irun(fmax=fmax, steps=self.protocol_steps):
                forces = array(neb.get_forces(), (28 * len(inner), 3)).reshape(len(inner), 28, 3)
                rows = [start, *(snapshot(atom, self.h) for atom in images[1:-1]), end]
                energies = np.array([item['energy_eV'] for item in rows])
                require(same(energies, neb.energies), 'NEB tangent did not use the force-consistent energies')
                frame, pin = self.archive(dict(images=rows, converged=bool(met), target_fmax_eV_A=fmax,
                                               fmax_eV_A=atom_fmax(forces), peak_index=int(neb.imax),
                                               image_fmax_eV_A=np.linalg.norm(forces, axis=2).max(axis=1).tolist(),
                                               seed_fractions=[self.seed['band'][i]['fraction'] for i in indices],
                                               neb_forces_eV_A=forces.tolist()), optimizer.nsteps)
        if not self.h.pbe:
            for atom in images[1:-1]:
                atom.calc.clean()
        return self.complete(stage, frame, pin)

    def solve(self):
        fmax = self.protocol['fmax_eV_A']
        endpoints = {}
        for label in ('O0', 'O1', 'T'):
            xyz = self.seed_positions[SITE_INDEX[label]]
            target = min(fmax, .01 if self.h.pbe else (.003 if label == 'T' else .01))
            frame, pin = self.relax(f'site-{label}', xyz, target, tetra=xyz if label == 'T' else None)
            endpoints[label] = dict(**frame['images'][0], source=pin, fmax_eV_A=frame['fmax_eV_A'],
                                    converged=frame['converged'], site_drift_A=self.drift(frame['images'][0]['positions_A'], xyz))
            if label != 'T' and (not frame['converged'] or endpoints[label]['site_drift_A'] > T_ESCAPE_A):
                return dict(status='octahedral_endpoint_unresolved', endpoints=endpoints)
        t = endpoints['T']
        if frame['escaped'] and not self.h.pbe:
            topology = dict(status='tetra_escaped', evidence=dict(source=t['source'], drift_A=t['site_drift_A'],
                            scope='unconstrained relaxation left the local tetrahedral seed'))
        elif not frame['converged'] or (self.h.pbe and t['site_drift_A'] > .05):
            topology = dict(status='tetra_relaxation_unresolved', evidence=dict(source=t['source'], drift_A=t['site_drift_A']))
        elif self.h.pbe:
            topology = dict(status='tetra_local_minimum', evidence=dict(
                scope='G14 k2 host-relaxed signed D displacements with cubic symmetry; not a full Pd+D Hessian',
                site_curvatures=self.seed['g14_site_curvatures'], free_relaxation=t['source']))
        else:
            topology = self.candidates_curvature(t)
        t_present = topology['status'] == 'tetra_local_minimum'
        full = topology['status'] in ('tetra_escaped', 'tetra_negative_curvature')
        result = dict(endpoints=endpoints, topology=topology, segments={}, barrier_eV=None, highest=None,
                      tetra_minus_O_eV={k: t['energy_eV'] - endpoints[k]['energy_eV'] for k in ('O0', 'O1')}
                      if t_present else None)
        if not (t_present or full):
            return dict(result, status='topology_unresolved')
        plan = [('O0', 'T', range(4)), ('T', 'O1', range(3, 7))] if t_present else [('O0', 'O1', range(7))]
        for a, b, indices in plan:
            label = f'{a}-{b}'
            frame, pin = self.band(label, indices, endpoints[a], endpoints[b])
            index = frame['peak_index']
            peak = frame['images'][index]
            ea, eb = endpoints[a]['energy_eV'], endpoints[b]['energy_eV']
            resolved = frame['converged'] and peak['energy_eV'] > max(ea, eb)
            result['segments'][label] = dict(source=pin, converged=frame['converged'], resolved_peak=resolved,
                                              fmax_eV_A=frame['fmax_eV_A'], image_fmax_eV_A=frame['image_fmax_eV_A'],
                                              peak_index=index, peak=peak, peak_fmax_eV_A=frame['image_fmax_eV_A'][index - 1],
                                              images=frame['images'], seed_fractions=frame['seed_fractions'],
                                              forward_barrier_eV=peak['energy_eV'] - ea if resolved else None,
                                              reverse_barrier_eV=peak['energy_eV'] - eb if resolved else None)
            if not frame['converged']:
                return dict(result, status='neb_step_limit')
        if not all(leg['resolved_peak'] for leg in result['segments'].values()):
            return dict(result, status='no_resolved_interior_maximum')
        label, leg = max(result['segments'].items(), key=lambda item: item[1]['peak']['energy_eV'])
        peak = leg['peak']
        result['highest'] = dict(**peak, segment=label, image_index=leg['peak_index'], source=leg['source'],
                                 neb_fmax_eV_A=leg['peak_fmax_eV_A'])
        result['barrier_eV'] = dict(forward=peak['energy_eV'] - endpoints['O0']['energy_eV'],
                                    reverse=peak['energy_eV'] - endpoints['O1']['energy_eV'])
        return dict(result, status='converged', path_kind='split_tetra' if t_present else 'continuous_tetra_seeded')

    def refine(self, ref, pin, all_peaks):
        require(ref['schema'] == SCHEMA and ref['status'] == 'converged' and ref['geometry'] == self.geometry
                and ref['binding']['input_sha256'] == self.input_pin['sha256'], 'Refinement needs a converged matched NEB terminal')
        coarse = ref['binding']['hamiltonian']
        require(coarse['model'] == 'pbe' and coarse['parameters'] == self.seed['pbe_calculator'],
                'Refinement needs the registered PBE k2 NEB')
        labels = ('O0', 'T', 'O1') if ref['topology']['status'] == 'tetra_local_minimum' else ('O0', 'O1')
        landmarks = {label: ref['endpoints'][label] for label in labels}
        peaks = list(ref['segments']) if all_peaks else [ref['highest']['segment']]
        for label in peaks:
            leg = ref['segments'][label]
            landmarks[f'peak-{label}'] = dict(**leg['peak'], source=leg['source'])
        for label, point in landmarks.items():
            binding = point['source']
            archived, _ = read_json(binding['path'], binding['sha256'], binding['bytes'])
            is_peak = label.startswith('peak-')
            stage = label[5:] if is_peak else f'site-{label}'
            index = archived['peak_index'] if is_peak else 0
            image = archived['images'][index]
            require(archived['schema'] == FRAME and archived['binding'] == ref['binding']
                    and archived['stage'] == stage and archived['converged']
                    and all(point[key] == value for key, value in image.items()),
                    f'k2 landmark differs from its native evaluation: {label}')
        fine = {}
        for label, coarse_point in landmarks.items():
            self.stage = f'fine-{label}'
            atom = self.atoms(coarse_point['positions_A'], gauge=False)
            atom.calc = self.h.calculator(self.out / f'{self.stage}.scf')
            row = snapshot(atom, self.h)
            _, row_pin = self.archive(dict(images=[row], converged=True, frozen_geometry=True), 0)
            fine[label] = dict(**row, source=row_pin, k2_source=coarse_point['source'], k2_energy_eV=coarse_point['energy_eV'])
        diffs = {}
        for label in fine:
            if label in ('O0', 'O1'):
                continue
            diffs[label] = {}
            wells = ('O0', 'O1', 'T') if label.startswith('peak-') and 'T' in fine else ('O0', 'O1')
            for well in wells:
                e = fine[label]['energy_eV'] - fine[well]['energy_eV']
                coarse_e = fine[label]['k2_energy_eV'] - fine[well]['k2_energy_eV']
                diffs[label][well] = dict(fine_eV=e, k2_eV=coarse_e, fine_minus_k2_eV=e - coarse_e)
        return dict(status='single_points_completed', reference=pin, frozen_landmarks=fine,
                    energy_differences_eV=diffs, scope='fixed k2 geometries; no fine-mesh path or geometry optimization')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest='action', required=True)
    run = actions.add_parser('run', help='Relax wells and optimize the climbing-image band')
    fine = actions.add_parser('refine', help='Finer-mesh PBE single points on converged k2 landmarks')
    for action in (run, fine):
        action.add_argument('--input', type=Path, required=True)
        action.add_argument('--input-sha256', required=True)
        action.add_argument('--source', type=Path, help='Optional G14 mirror root or tetra-path.json for raw replay')
        action.add_argument('--output', type=Path, required=True, help='New native output directory')
    run.add_argument('--model', choices=('pbe', 'ace-d3', 'zhou'), required=True)
    run.add_argument('--paw', type=Path)
    run.add_argument('--model-file', type=Path)
    run.add_argument('--steps', type=int, required=True, help='Maximum optimizer steps per site, probe or band')
    run.add_argument('--fmax', type=float, required=True, help='Band and endpoint force tolerance in eV/Å')
    run.add_argument('--resume', type=Path, help='Explicit archived stage evaluation JSON (geometry-only restart)')
    run.add_argument('--resume-sha256', help='Required SHA-256 of --resume')
    fine.add_argument('--paw', type=Path, required=True)
    fine.add_argument('--reference', type=Path, required=True, help='Converged k2 PBE terminal JSON')
    fine.add_argument('--reference-sha256', required=True)
    fine.add_argument('--mesh', type=int, choices=(3, 4), default=3)
    fine.add_argument('--all-peaks', action='store_true', help='Evaluate each converged leg maximum, not just the highest')
    args = parser.parse_args()
    seed, input_pin = load_seed(args.input, args.input_sha256, args.source)
    resume = None
    if args.action == 'run':
        require(args.steps >= 0 and np.isfinite(args.fmax) and args.fmax > 0., 'Use nonnegative steps and finite positive fmax')
        require(bool(args.resume) == bool(args.resume_sha256), 'Provide both --resume and --resume-sha256')
        if args.resume:
            resume = read_json(args.resume, args.resume_sha256)
        h = Hamiltonian(args.model, seed, args.paw, args.model_file, mesh=2)
        protocol = dict(kind='climbing-image NEB', method='improvedtangent', spring_eV_A2=SPRING,
                        fmax_eV_A=args.fmax, translation_gauge='fixed Pd centroid')
        schema = SCHEMA
    else:
        ref, ref_pin = read_json(args.reference, args.reference_sha256)
        h = Hamiltonian('pbe', seed, args.paw, None, mesh=args.mesh)
        protocol = dict(kind='frozen-landmark PBE sensitivity', reference=ref_pin, all_peaks=args.all_peaks)
        schema = REFINEMENT
    job = Run(seed, input_pin, h, args.output, protocol, resume)
    job.start()
    try:
        if args.action == 'run':
            job.protocol_steps = args.steps
            result = job.solve()
            result['max_optimizer_steps_per_stage'] = args.steps
        else:
            result = job.refine(ref, ref_pin, args.all_peaks)
    except Exception as exc:
        if h.comm.rank == 0:
            try:
                publish(job.out / 'terminal.json', dict(job.base(), schema=schema, status='native_error', stage=job.stage,
                        last_evaluations=job.last_evaluations, error=type(exc).__name__, detail=str(exc),
                        traceback=traceback.format_exc()))
            except Exception as archive_error:
                exc.add_note(f'Could not archive terminal error: {archive_error}')
        raise
    result = dict(job.base(), schema=schema, last_evaluations=job.last_evaluations, **result)
    pin = job.root(lambda: publish(job.out / 'terminal.json', result))
    if h.comm.rank == 0:
        print(result['status'], pin['sha256'], pin['path'], flush=True)
    return 0 if result['status'] in ('converged', 'single_points_completed') else 2


if __name__ == '__main__':
    raise SystemExit(main())
