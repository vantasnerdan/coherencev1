"""Separate common exact q points from finite-cell interpolation and replay raw Γ."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from native import require, write_once
from phonon_geometry import CELLS, phonon
from phonon_thermal_changes import input_file


def exact_q(q, cell):
    phase = q @ CELLS[cell].T
    return np.max(np.abs(phase - np.rint(phase)), axis=1) < 1e-12


def partition(q, error, tolerance, smaller, larger):
    a, b = (exact_q(q, c) for c in (smaller, larger))
    require(not np.any(a & ~b), 'The q sampling must be nested')
    out = {}
    for label, subset in (('common', a), ('128_only', b & ~a), ('interpolated_in_both', ~b)):
        diff = error[subset]
        out[label] = dict(q_count=len(diff), max_delta_error_eV_A2=float(diff.max()),
                          rms_delta_error_eV_A2=float(np.sqrt(np.mean(diff**2))),
                          outside_size_tolerance=int(np.count_nonzero(diff > tolerance[subset])))
    return out


def gamma(root, cell, mesh, cold, hot):
    ph = phonon(cell)
    sites = np.asarray(ph.supercell.symbols) == 'H'
    mover = ph.primitive.p2s_map[list(ph.primitive.symbols).index('H')]
    observable, pins = [], {}
    for t in (cold, hot):
        folder = root / cell / f'k{mesh}' / str(t)
        k, j = (folder / f for f in ('force_constants_raw.hdf5', 'dispersion.json'))
        record = json.loads(j.read_bytes())
        require((record['cell'], record['primitive_mesh_n'], record['temperature_K']) == (cell, mesh, t),
                'Wrong raw stiffness input')
        with h5py.File(k) as f:
            stiffness = f['force_constants'][mover][sites].sum(axis=0)
        check = record['raw_special_points']['clamped_D_matrix_eV_A2']['gamma']
        np.testing.assert_allclose(stiffness, check, rtol=0, atol=1e-12)
        observable.append(float(stiffness[0, 0]))
        pins[f'{cell}/{t}'] = dict(dispersion_json=input_file(j)['sha256'], raw_ifc=input_file(k)['sha256'])
    a, b = observable
    return dict(K_300_eV_A2=a, K_3000_eV_A2=b, delta_K_eV_A2=b-a, fraction_percent=100*(b/a-1)), pins


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, required=True)
    p.add_argument('--size', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    path = a.size / 'size_sensitivity.json'
    record = json.loads(path.read_bytes())
    smaller, larger = record['smaller'], record['larger']
    require((smaller, larger, record['primitive_mesh_n'], record['temperature_K']) ==
            ('conventional2', 'primitive4', 16, 3000), 'Not the registered 64-to-128 anchor comparison')
    arrays = a.size / 'q_sensitivity.npz'
    require(input_file(arrays) == record['q_sensitivity_file'], 'Wrong q-array bytes')
    with np.load(arrays, allow_pickle=False) as src:
        groups = partition(src['qpoints'], src['difference_operator_norm_eV_A2'],
                           src['tolerance_eV_A2'], smaller, larger)
    anchors, inputs = {}, {}
    for cell in (smaller, larger):
        anchors[cell], files = gamma(a.root, cell, 16, 300, 3000)
        inputs.update(files)
    require(sum(g['outside_size_tolerance'] for g in groups.values()) == record['outside_tolerance_q_count'],
            'Inconsistent size-screen counts')
    write_once(a.output, dict(schema='g16-128-exact-and-interpolated-diagnostic-v1',
                             size_comparison_sha256=input_file(path)['sha256'], full_zone_partition=groups,
                             gamma_raw_collective=anchors, inputs=inputs))


if __name__ == '__main__':
    main()
