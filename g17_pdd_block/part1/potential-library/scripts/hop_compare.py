"""Recompute dilute-hop energies and residuals from the bound native records."""
import argparse
import csv
from pathlib import Path

import numpy as np

from candidate import sha
from hop_archive import Transfers
from hop_input import read_json, require


def image(root, terminal, label, point, *, peak=False, transfer=None):
    pin = point['source']
    if transfer is None:
        native, identity = read_json(root / Path(pin['path']).name, pin['sha256'], pin['bytes'])
        archived_sha = identity['sha256']
    else:
        native, archived_sha = transfer.point(pin)
    i = native['peak_index'] if peak else 0
    row = native['images'][i]
    require(native['schema'] == 'g17-dilute-hop-evaluation-v1' and native['stage'] == label
            and native['binding'] == terminal['binding'] and native['converged']
            and all(point[k] == v for k, v in row.items()), f'Native {label} does not match terminal record')
    if peak:
        energies = [p['energy_eV'] for p in native['images']]
        require(0 < i < len(energies)-1 and energies[i] == max(energies)
                and energies[i] > max(energies[0], energies[-1]), f'Unresolved peak: {label}')
        f = np.linalg.norm(native['neb_forces_eV_A'], axis=2).max(axis=1)
        require(f.max() <= terminal['binding']['protocol']['fmax_eV_A'], f'Band residual exceeded at {label}')
        residual = float(f[i-1])
    elif label.startswith('site-'):
        residual = native['fmax_eV_A']
    else:
        residual = None  # Frozen single point, not a geometry convergence measure.
    return row, residual, (pin['sha256'], archived_sha)


def load(root, seed_sha, transfer=None):
    path = root / 'terminal.json'
    if transfer is None:
        terminal, pin = read_json(path, sha(path))
        original = archived = pin['sha256']
    else:
        terminal, original, archived = transfer.terminal(path)
    require(terminal['binding']['input_sha256'] == seed_sha, f'Wrong dilute cell binding: {root}')
    return terminal, (original, archived)


def extract_neb(root, t, transfer=None):
    require(t['schema'] == 'g17-dilute-hop-neb-v1' and t['status'] == 'converged', f'Not a converged NEB: {root}')
    sites = ('O0', 'T', 'O1') if t['topology']['status'] == 'tetra_local_minimum' else ('O0', 'O1')
    for name in sites:
        yield name, image(root, t, f'site-{name}', t['endpoints'][name], transfer=transfer)
    for leg, obj in t['segments'].items():
        yield f'peak-{leg}', image(root, t, leg, dict(obj['peak'], source=obj['source']), peak=True, transfer=transfer)


def extract_fine(root, t, coarse, coarse_sha, transfer=None):
    require(t['schema'] == 'g17-dilute-hop-refinement-v1' and t['status'] == 'single_points_completed'
            and coarse_sha == t['reference']['sha256'] and t['geometry'] == coarse['geometry'],
            'Refinement should bind the exact converged PBE k2 terminal')
    for name, row in t['frozen_landmarks'].items():
        if name.startswith('peak-'):
            leg = coarse['segments'][name[5:]]
            prior = dict(leg['peak'], source=leg['source'])
        else:
            prior = coarse['endpoints'][name]
        require(row['positions_A'] == prior['positions_A'] and row['k2_source']['sha256'] == prior['source']['sha256'],
                f'Refinement moved or changed coarse landmark {name}')
        yield name, image(root, t, f'fine-{name}', row, transfer=transfer)


def write_rows(writer, method, geom, t, terminal_hashes, points):
    for name, (row, residual, hashes) in points.items():
        e = row['energy_eV']
        writer.writerow(dict(method=method, geometry=geom, landmark=name, energy_eV=e,
                             energy_extrapolated_eV=row.get('energy_extrapolated_eV'),
                             minus_O0_eV=e-points['O0'][0]['energy_eV'], minus_O1_eV=e-points['O1'][0]['energy_eV'],
                             minus_T_eV=e-points['T'][0]['energy_eV'] if 'T' in points else None,
                             residual_eV_A=residual, residual_kind=('NEB' if name.startswith('peak-') else 'relaxation')
                             if residual is not None else None,
                             input_sha256=t['binding']['input_sha256'], native_file_sha256=hashes[0],
                             native_file_archived_sha256=hashes[1], terminal_sha256=terminal_hashes[0],
                             terminal_archived_sha256=terminal_hashes[1]))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--seed', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--ace-d3', type=Path, required=True)
    p.add_argument('--zhou', type=Path, required=True)
    p.add_argument('--pbe-k2', type=Path)
    p.add_argument('--pbe-k3', type=Path)
    p.add_argument('--transfer', type=Path, action='append', default=[],
                   help='Verified redacted return root with original and redacted SHA256SUMS (repeatable)')
    a = p.parse_args()
    if a.pbe_k3 and not a.pbe_k2:
        p.error('--pbe-k3 requires --pbe-k2')
    seed_sha = sha(a.seed)
    transfer = Transfers(a.transfer) if a.transfer else None
    batches = []
    for model, root in [('ace-d3', a.ace_d3), ('zhou', a.zhou), ('pbe', a.pbe_k2)]:
        if root:
            source = transfer if model == 'pbe' else None
            t, terminal_hashes = load(root, seed_sha, source)
            require(t['binding']['hamiltonian']['model'] == model, f'Wrong model: {root}')
            label = 'pbe-k2' if model == 'pbe' else model
            batches.append((label, f'{label}-relaxed', t, terminal_hashes, dict(extract_neb(root, t, source))))
    if a.pbe_k3:
        t, terminal_hashes = load(a.pbe_k3, seed_sha, transfer)
        coarse, coarse_hashes = batches[-1][2:4]
        require(t['binding']['hamiltonian']['parameters']['kmesh'] == [3]*3, 'Expected reference k3 mesh')
        fine = dict(extract_fine(a.pbe_k3, t, coarse, coarse_hashes[0], transfer))
        batches.append(('pbe-k3', 'pbe-k2-relaxed', t, terminal_hashes, fine))
    fields = ['method', 'geometry', 'landmark', 'energy_eV', 'energy_extrapolated_eV', 'minus_O0_eV', 'minus_O1_eV',
              'minus_T_eV', 'residual_eV_A', 'residual_kind', 'input_sha256', 'native_file_sha256',
              'native_file_archived_sha256', 'terminal_sha256', 'terminal_archived_sha256']
    with a.output.open('x', newline='', encoding='utf-8') as table:
        writer = csv.DictWriter(table, fields)
        writer.writeheader()
        for batch in batches:
            write_rows(writer, *batch)


if __name__ == '__main__':
    main()
