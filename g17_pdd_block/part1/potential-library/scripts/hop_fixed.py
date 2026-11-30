"""Score the two native potentials on exactly the archived PBE images."""
import argparse
import os
from pathlib import Path
import shlex
from shutil import which

import numpy as np
from ase import Atoms

from candidate import Candidate
from hop_archive import Transfers
from hop_compare import extract_neb, load
from hop_input import file_pin, load_seed, publish, require


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--seed', type=Path, required=True)
    p.add_argument('--seed-sha256', required=True)
    reference = p.add_mutually_exclusive_group(required=True)
    reference.add_argument('--g14-source', type=Path)
    reference.add_argument('--pbe-k2', type=Path)
    p.add_argument('--potentials', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--transfer', type=Path, action='append', default=[],
                   help='Verified redacted return root (repeatable with --pbe-k2)')
    a = p.parse_args()
    seed, seed_pin = load_seed(a.seed, a.seed_sha256, a.g14_source)
    if a.pbe_k2:
        transfer = Transfers(a.transfer) if a.transfer else None
        t, _ = load(a.pbe_k2, a.seed_sha256, transfer)
        require(t['binding']['hamiltonian']['model'] == 'pbe' and t['binding']['hamiltonian']['parameters']['kmesh'] == [2]*3,
                'Expected converged k2 PBE band')
        rows = [dict(label=name, pbe_energy_free_eV=row['energy_eV'], positions_A=row['positions_A'],
                     source_sha256=hashes[0], archived_sha256=hashes[1])
                for name, (row, _, hashes) in extract_neb(a.pbe_k2, t, transfer)]
        pbe = 'independently relaxed k2 CI-NEB'
    else:
        rows = [dict(label=point['fraction'], pbe_energy_free_eV=point['g14_energy_free_eV'],
                     positions_A=point['positions_A'], source_sha256=point['source']['sha256'], derivation=point['derivation'])
                for point in seed['band']]
        pbe = 'G14 constrained k2 images, not an NEB'
    atoms = Atoms(seed['symbols'], positions=rows[0]['positions_A'], masses=seed['masses_u'],
                  cell=seed['cell_A'], pbc=seed['pbc'])
    records = {}
    for model in ('ace-d3', 'zhou'):
        atoms.calc = calc = Candidate(model, a.potentials)
        try:
            for row in rows:
                atoms.set_positions(row['positions_A'])
                f = atoms.get_forces()
                e = float(atoms.get_potential_energy())
                require(np.isfinite(f).all() and np.isfinite(e), f'Invalid native {model} result')
                row[model] = dict(energy_eV=e, forces_eV_A=f.tolist())
        finally:
            calc.clean()
        records[model] = calc.model_sha256
    for row in rows:
        row['pbe_minus_first_eV'] = row['pbe_energy_free_eV'] - rows[0]['pbe_energy_free_eV']
        for model in records:
            row[model]['minus_first_eV'] = row[model]['energy_eV'] - rows[0][model]['energy_eV']
    command = shlex.split(os.environ['LAMMPS_COMMAND'])
    print(publish(a.output, dict(schema='g17-dilute-common-pbe-geometries-v1', pbe_scope=pbe, seed=seed_pin, images=rows,
                                 potential_sha256=records, executable=file_pin(which(command[0])))))


if __name__ == '__main__':
    main()
