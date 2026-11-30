"""Build and freeze six prescribed periodic ACE-D3 trajectory snapshots."""
import argparse
from importlib.metadata import version
import json
import os
from pathlib import Path
import shlex
import subprocess

import numpy as np
from ase import Atoms
from ase.build import bulk
from ase.io import write

from candidate import D_MASS_U, MODELS, sha

PLAN = {'x0': (0, 3.90, 7043), 'x063': (20, 4.05, 11633), 'x1': (32, 4.12, 37951)}
STEPS = (10000, 18000)


def write_json(path, row):
    tmp = path.with_suffix('.part')
    with tmp.open('x') as out:
        json.dump(row, out, indent=2, sort_keys=True, allow_nan=False)
        out.write('\n')
    tmp.replace(path)


def make_frame(nd, lattice, seed):
    atoms = bulk('Pd', 'fcc', a=lattice, cubic=True).repeat((2, 2, 2))
    octahedral = (atoms.get_scaled_positions() + .25) % 1
    chosen = np.sort(np.random.default_rng(seed).choice(32, size=nd, replace=False))
    atoms += Atoms('H' * nd, positions=octahedral[chosen] @ atoms.cell.array, masses=[D_MASS_U] * nd)
    return atoms, chosen.tolist()


def parse_snapshot(path, expected):
    lines = path.read_text().splitlines()
    if lines[8] != 'ITEM: ATOMS id type x y z' or int(lines[3]) != len(expected):
        raise ValueError(f'Wrong native snapshot layout: {path}')
    rows = np.loadtxt(lines[9:])
    types = np.where(expected.numbers == 46, 1, 2)
    if rows.shape != (len(expected), 5) or not np.array_equal(rows[:, 0], np.arange(1, len(expected) + 1)) or not np.array_equal(rows[:, 1], types):
        raise ValueError(f'Native atom identity/order changed: {path}')
    if not np.allclose(np.loadtxt(lines[5:8]), np.column_stack((np.zeros(3), expected.cell.lengths())), atol=1e-12, rtol=0):
        raise ValueError(f'Native box changed: {path}')
    return rows[:, 2:].tolist(), int(lines[1])


def simulate(a):
    nd, lattice, seed = PLAN[a.loading]
    potential = a.potential.resolve()
    if sha(potential) != MODELS['ace-d3'][1]:
        raise ValueError('Wrong MD potential bytes')
    executable = Path(shlex.split(os.environ['LAMMPS_COMMAND'])[0]).resolve()
    atoms, occupied = make_frame(nd, lattice, seed)
    out = a.output.resolve() / a.loading
    out.mkdir(parents=True, exist_ok=False)
    write(out / 'start.data', atoms, format='lammps-data', specorder=['Pd', 'H'], units='metal', atom_style='atomic')
    cmd = f'''units metal
atom_style atomic
boundary p p p
read_data start.data
mass 1 106.42
mass 2 {D_MASS_U}
pair_style pace product
pair_coeff * * "{potential}" Pd H
velocity all create 300 {seed + 1} mom yes rot no dist gaussian
fix integrate all nvt temp 300 300 0.05
timestep 0.0005
thermo 500
thermo_style custom step temp pe ke etotal press
'''
    previous = 0
    for j, step in enumerate(STEPS, 1):
        cmd += f'run {step - previous}\nwrite_dump all custom s{j}.dump id type x y z modify sort id format float %.17g\n'
        cmd += f'print "$(temp:%.17g)" file s{j}.temperature screen no\n'
        previous = step
    (out / 'md.in').write_text(cmd)
    with (out / 'console.log').open('xb') as console:
        subprocess.run([str(executable), '-in', 'md.in'], cwd=out, stdout=console, stderr=subprocess.STDOUT, check=True)
    sampled = {}
    for line in (out / 'console.log').read_text().splitlines():
        fields = line.split()
        if len(fields) == 6 and fields[0].isdigit():
            sampled[int(fields[0])] = float(fields[1])
    temps = [sampled[step] for step in range(8000, STEPS[-1] + 1, 500)]
    mean_temperature = float(np.mean(temps))
    if not 270 <= mean_temperature <= 330:
        raise ValueError(f'Trajectory did not sample near 300 K: {mean_temperature:.3f} K mean ({out})')
    common = dict(cell_A=atoms.cell.array.tolist(), pbc=[True]*3, loading=nd/32,
                  atoms=[dict(id=i, species='Pd' if n == 46 else 'D') for i, n in enumerate(atoms.numbers, 1)],
                  producer=dict(ase=version('ase'), numpy=version('numpy'), md_input_sha256=sha(out/'md.in'),
                                md_initial_data_sha256=sha(out/'start.data'), ace_d3_sha256=sha(potential),
                                lammps_executable_sha256=sha(executable), octahedral_indices=occupied,
                                lattice_A=lattice, occupancy_seed=seed, velocity_seed=seed+1,
                                thermostat=dict(kind='Nose-Hoover', target_K=300, damping_ps=.05,
                                                post_equilibration_mean_K=mean_temperature, sampled_count=len(temps))))
    for j, step in enumerate(STEPS, 1):
        dump = out/f's{j}.dump'
        xyz, actual_step = parse_snapshot(dump, atoms)
        if actual_step != step:
            raise ValueError(f'Unexpected snapshot step {actual_step} != {step}')
        row = dict(common, schema='g17-thermal-frame-v1', id=f'{a.loading}-s{j}', positions_A=xyz, sample=j,
                   temperature_K=float((out/f's{j}.temperature').read_text()), step=step, time_ps=step*.0005,
                   source_dump_sha256=sha(dump))
        write_json(out/f's{j}.json', row)
        print(f'G17_THERMAL_FRAME {row["id"]} {sha(out/f"s{j}.json")}', flush=True)


def index(a):
    rows = []
    for name, (nd, _, _) in PLAN.items():
        for j in range(1, len(STEPS) + 1):
            path = a.output / name / f's{j}.json'
            frame_id = f'{name}-s{j}'
            _, _, row = load_frame(path, sha(path), frame_id)
            if row['loading'] != nd/32 or row['sample'] != j:
                raise ValueError(f'Wrong loading or sample: {path}')
            rows.append(dict(id=frame_id, file=str(path.relative_to(a.output)), sha256=sha(path), loading=nd/32, sample=j))
    write_json(a.output / 'index.json', dict(schema='g17-thermal-index-v1', frames=rows))


def load_frame(path, expected, frame_id):
    if sha(path) != expected:
        raise ValueError(f'Wrong frozen input bytes: {path}')
    frame = json.loads(path.read_bytes())
    species = [a['species'] for a in frame['atoms']]
    ids = [a['id'] for a in frame['atoms']]
    if (frame['schema'] != 'g17-thermal-frame-v1' or frame['id'] != frame_id or ids != list(range(1, 1+len(ids)))
            or species.count('Pd') != 32 or set(species) - {'Pd', 'D'} or species.count('D') != 32*frame['loading']
            or frame['pbc'] != [True]*3 or not np.isfinite(frame['positions_A']).all()):
        raise ValueError(f'Invalid frozen frame: {path}')
    atoms = Atoms(['H' if s == 'D' else s for s in species], positions=frame['positions_A'], cell=frame['cell_A'],
                  pbc=frame['pbc'], masses=[D_MASS_U if s == 'D' else 106.42 for s in species])
    geometry = dict(frame_id=frame_id, frame_sha256=expected, atom_ids=ids, symbols=species,
                    cell_A=frame['cell_A'], positions_A=frame['positions_A'])
    return atoms, geometry, frame


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='command', required=True)
    gen = sub.add_parser('simulate')
    gen.add_argument('loading', choices=PLAN)
    gen.add_argument('--potential', required=True, type=Path)
    sub.add_parser('index')
    for cmd in sub.choices.values():
        cmd.add_argument('--output', required=True, type=Path)
    a = p.parse_args()
    {'simulate': simulate, 'index': index}[a.command](a)


if __name__ == '__main__':
    main()
