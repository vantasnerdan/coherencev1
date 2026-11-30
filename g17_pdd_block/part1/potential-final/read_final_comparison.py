#!/usr/bin/env python3
"""Project Giuliano's final verified native capsule onto the paper figures.

Requires the extracted capsule root and the existing k3/k4 parity JSON. No
calculator runs. Independently relaxed bands and same-geometry scores are
separate. Redacted native receipts retain original and archived digests.
"""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path

ASSET = {'id': 813999368, 'sha256': '10dfb482f8ac8024f6de62ec05b1dc8f7b3284c5a5082609b049353a307ff244'}
RETURN = 'hop/native/returns/g17-potential-dilute-neb-k2-cont-k3-return'
BANDS = {'ace-d3': 'hop/native/ace-d3', 'zhou': 'hop/native/zhou', 'pbe-k2': RETURN + '/pbe-k2-cont'}
ORDER = ('O0', 'peak-O0-T', 'T', 'peak-T-O1', 'O1')
LEGS = ('O0-T', 'T-O1')
MODELS = ('pbe-k2', 'ace-d3', 'zhou')


class Inputs:
    def __init__(self, root):
        self.root = root
        self.sums = {member.removeprefix('./'): digest for digest, member in
                     (line.split(maxsplit=1) for line in (root / 'SHA256SUMS').read_text().splitlines())}
        self.used = {}

    def text(self, name):
        data = (self.root / name).read_bytes()
        digest = sha256(data).hexdigest()
        if self.sums[name] != digest:
            raise ValueError(f'Archive member digest mismatch: {name}')
        self.used[name] = {'member': name, 'sha256': digest, 'bytes': len(data)}
        return data.decode('utf-8')

    def json(self, name):
        return json.loads(self.text(name))

    def table(self, name):
        return list(csv.DictReader(self.text(name).splitlines()))


def equal(actual, expected, message):
    if actual != expected:
        raise ValueError(message)


def pin(row):
    return {key: row[key] for key in ('input_sha256', 'native_file_sha256', 'native_file_archived_sha256',
                                       'terminal_sha256', 'terminal_archived_sha256')}


def hop(source):
    rows = source.table('hop/hop.csv')
    landmarks = {(row['method'], row['landmark']): row for row in rows}
    equal(len(rows), len(landmarks), 'Duplicate hop landmarks')
    equal(set(landmarks), {(model, label) for model in (*BANDS, 'pbe-k3') for label in ORDER},
          'Unexpected hop landmark coverage')
    cases, pbe = [], {}
    for model, path in BANDS.items():
        name = f'{path}/terminal.json'
        native = source.json(name)
        equal(native['status'], 'converged', f'{model}: native band is not converged')
        equal(native['binding']['hamiltonian']['model'], 'pbe' if model == 'pbe-k2' else model, 'Wrong model')
        equal(native['topology']['status'], 'tetra_local_minimum', 'Wrong path topology for this final return')
        equal(set(native['segments']), set(LEGS), 'Both split legs must be present')
        zero = native['endpoints']['O0']['energy_eV']
        bands, table = [], []
        for leg in LEGS:
            seg = native['segments'][leg]
            equal((seg['converged'], seg['resolved_peak']), (True, True), f'{model}: unresolved {leg}')
            samples = [dict(seed_fraction=f, relative_O0_eV=r['energy_eV']-zero,
                            energy_eV=r['energy_eV'], native_image_index=i)
                       for i, (f, r) in enumerate(zip(seg['seed_fractions'], seg['images'], strict=True))]
            bands.append({'label': leg, 'render': True, 'images': samples, 'peak': samples[seg['peak_index']],
                          'fmax_eV_A': seg['fmax_eV_A'], 'barriers_eV': {'forward': seg['forward_barrier_eV'],
                                                                       'reverse': seg['reverse_barrier_eV']}})
        for label in ORDER:
            row = landmarks[model, label]
            equal(row['terminal_archived_sha256'], source.used[name]['sha256'], f'{model}: archived terminal SHA differs')
            if label.startswith('peak-'):
                seg = native['segments'][label[5:]]
                point, frac = seg['peak'], seg['seed_fractions'][seg['peak_index']]
            else:
                point, frac = native['endpoints'][label], {'O0': 0., 'T': .5, 'O1': 1.}[label]
            equal(point['energy_eV'], float(row['energy_eV']), f'{model}/{label}: CSV and terminal energy differ')
            equal(point['energy_eV']-zero, float(row['minus_O0_eV']), f'{model}/{label}: O0 gauge differs')
            table.append({'label': label, 'seed_fraction': frac, 'relative_O0_eV': float(row['minus_O0_eV']),
                          'residual_eV_A': float(row['residual_eV_A']), 'residual_kind': row['residual_kind'], 'source': pin(row)})
            if model == 'pbe-k2':
                pbe[label] = (point['positions_A'], frac, point['energy_eV'])
        cases.append({'model': model, 'status': 'available', 'segments': bands, 'landmarks': table,
                      'barriers_eV': native['barrier_eV'], 'tetra_minus_O_eV': native['tetra_minus_O_eV'],
                      'energy_convention': 'PBE electronic free energy' if model == 'pbe-k2' else 'native potential energy',
                      'source': source.used[name]})
    fine_name = f'{RETURN}/pbe-k3/terminal.json'
    fine = source.json(fine_name)
    equal(fine['status'], 'single_points_completed', 'Incomplete k3 landmarks')
    k2_row = landmarks['pbe-k2', 'O0']
    equal(fine['reference']['sha256'], k2_row['terminal_sha256'], 'k3 does not bind the original k2 terminal')
    markers = []
    for label in ORDER:
        row, point = landmarks['pbe-k3', label], fine['frozen_landmarks'][label]
        xyz, frac, energy = pbe[label]
        equal(point['positions_A'], xyz, f'k3 {label}: fixed coordinates changed')
        equal(point['k2_energy_eV'], energy, f'k3 {label}: coarse energy differs')
        equal(row['terminal_archived_sha256'], source.used[fine_name]['sha256'], f'k3 {label}: archived SHA differs')
        equal(float(row['energy_eV']), point['energy_eV'], f'k3 {label}: energy differs')
        markers.append({'label': label, 'seed_fraction': frac, 'relative_O0_eV': float(row['minus_O0_eV']),
                        'k2_relative_O0_eV': float(landmarks['pbe-k2', label]['minus_O0_eV']), 'source': pin(row)})
    common_name = 'hop/common-pbe-k2.json'
    common = source.json(common_name)
    scores = {p['label']: p for p in common['images']}
    equal((len(common['images']), set(scores)), (5, set(ORDER)), 'Wrong common-coordinate landmark set')
    fixed = {model: [] for model in MODELS}
    for label in ORDER:
        row = scores[label]
        xyz, frac, energy = pbe[label]
        equal(row['positions_A'], xyz, f'{label}: rescored geometry differs')
        equal(row['pbe_energy_free_eV'], energy, f'{label}: common PBE score differs')
        equal((row['source_sha256'], row['archived_sha256']),
              (landmarks['pbe-k2', label]['native_file_sha256'], landmarks['pbe-k2', label]['native_file_archived_sha256']),
              f'{label}: common source does not match the converged PBE landmark')
        for model in MODELS:
            relative = row['pbe_minus_first_eV'] if model == 'pbe-k2' else row[model]['minus_first_eV']
            fixed[model].append({'label': label, 'seed_fraction': frac, 'relative_O0_eV': relative})
    g14 = source.json('evidence/hop-fixed-g14.json')
    return {'schema': 'g17-potential-hop-figure-v2', 'native_asset': ASSET, 'units': {'energy': 'eV per Pd27D cell'},
            'coordinate': {'field': 'seed_fraction', 'meaning': 'original path labels, not arc length or time',
                           'ticks': [0., .5, 1.], 'tick_labels': ['O0', 'T', 'O1']},
            'panels': {'common_coordinate': {'kind': 'same five relaxed PBE k2 landmark geometries rescored by all three laws',
                                     'source': source.used[common_name], 'series': [{'model': m, 'images': v} for m, v in fixed.items()],
                                     'optimized_candidate_barriers': False},
                       'independent_neb': {'cases': cases, 'pbe_k3_landmarks': {'model': 'pbe-k3', 'status': 'available',
                              'kind': 'frozen k2 landmark energies; not a k3 band', 'connect_markers': False, 'markers': markers}},
                       'g14_constrained_reference': {'kind': 'historical seven constrained configurations, not a relaxed CI-NEB',
                              'series': [{'model': m, 'images': [{'seed_fraction': p['label'], 'relative_O0_eV':
                                  p['pbe_minus_first_eV'] if m == 'pbe-k2' else p[m]['minus_first_eV']} for p in g14['images']]}
                                  for m in MODELS]}}, 'sources': list(source.used.values())}


def thermal(source, parity):
    if parity['source_coverage']['present_point_count'] != 24:
        raise ValueError('Need the complete k3/k4 parity figure, not its earlier partial version')
    name = 'thermal/comparison/energies.csv'
    rows = source.table(name)
    equal(len(rows), 40, 'Wrong thermal energy coverage')
    methods = {'ace-d3', 'zhou', 'gpaw'}
    relative = [dict(row, loading=float(row['loading']), mesh=int(row['mesh']) if row['mesh'] else None,
                     relative_eV=float(row['relative_eV']), total_eV=float(row['total_eV'])) for row in rows]
    equal({r['method'] for r in relative}, methods, 'Unexpected thermal energy methods')
    for row in relative:
        if row['mesh'] == 5:
            name5 = f"thermal/gpaw/k5/{row['frame_id']}/point.json"
            p = source.json(name5)
            equal(row['point_sha256'], source.used[name5]['sha256'], 'Energy row does not bind exact k5 point')
            equal(p['mesh'], 5, 'Not k5')
            equal(p[f"energy_{row['energy_kind']}_eV"], row['total_eV'], 'K5 point and table differ')
    parity['final_energy_comparison'] = {'native_asset': ASSET, 'reference': source.used[name],
        'definition': 'within-composition s2 minus s1 by method, mesh and energy convention',
        'k5_scope': 'only the two frozen x=0.625 points; primary k4 force parity unchanged',
        'native_k5_points': [pin for key, pin in source.used.items() if '/k5/' in key], 'rows': relative}
    return parity


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('root', type=Path); p.add_argument('k34_parity', type=Path); p.add_argument('output', type=Path)
    a = p.parse_args()
    source = Inputs(a.root)
    out = {'dilute-hop.json': hop(source),
           'thermal-force-parity.json': thermal(source, json.loads(a.k34_parity.read_text()))}
    a.output.mkdir(exist_ok=True)
    for name, data in out.items():
        text = json.dumps(data, separators=(',', ':'), ensure_ascii=False, allow_nan=False)
        (a.output/name).write_text(text+'\n')


if __name__ == '__main__':
    main()
