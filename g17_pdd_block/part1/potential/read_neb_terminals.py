#!/usr/bin/env python3
"""Read G17 producer bytes into one two-panel hop-figure JSON (stdlib only).

Usage: read_neb_terminals.py --source-root EXTRACTED_INTERFACE --output figure-hop.json
Optional --ace-d3/--zhou/--pbe-k2/--pbe-k3 select terminal.json files elsewhere;
--seed, --fixed-constrained and --producer override the corresponding source files.
Absent terminals are pending. Present invalid files or missing hash-bound native
parents are errors (exit 2, no output). Output is exclusive-create, or '-' for stdout.

The common-coordinate panel is seven G14 constrained samples, NOT CI-NEB. The
independent-path panel retains each model's own relaxed images and O0 energy zero.
Seed fractions are labels, NOT relaxed arclength or equal Cartesian configurations.
Only a whole converged terminal supplies renderable CI-NEB peaks/barriers. Partial
bands remain explicitly non-renderable diagnostics. k3 is frozen k2 landmark
sensitivity, never an interpolated or independently optimized fine-mesh path.

2026-11-30: native interface reader; no calculators, interpolation or estimates.
"""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import sys

SEED_SHA = 'f54fa1fff029562646e8636ed63a8271e8c3331107c30a31e883bb2aeb30d49c'
DRIVER_SHA = '0a62fdd6dac65ef420ef2334564200080c7b48b5b9910fec5a4231e6c6fcaced'
MODEL_SHA = {
    'ace-d3': 'ab6a56f93d2e89570825930299f20174b2251bd177e7d76840066bc396037705',
    'zhou': 'bd816b2f8510b1642671afd0dd15bc4590df2fb6ed3cce585b3f9ca7ae06e7b5',
}
FRACTIONS = [0., .125, .315, .5, .685, .875, 1.]
SITE_FRACTION = {'O0': 0., 'T': .5, 'O1': 1.}
GEOMETRY_KEYS = ('cell_A', 'pbc', 'symbols', 'masses_u', 'indices')
NEB_SCHEMA = 'g17-dilute-hop-neb-v1'
FINE_SCHEMA = 'g17-dilute-hop-refinement-v1'
FRAME_SCHEMA = 'g17-dilute-hop-evaluation-v1'
NEB_STATUSES = {'converged', 'native_error', 'octahedral_endpoint_unresolved',
                'topology_unresolved', 'neb_step_limit', 'no_resolved_interior_maximum'}
TOPOLOGIES = {'tetra_local_minimum', 'tetra_escaped', 'tetra_negative_curvature',
              'tetra_relaxation_unresolved', 'tetra_curvature_unresolved', 'tetra_return_unresolved'}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def number(value, label, *, nonnegative=False):
    require(type(value) in (int, float) and math.isfinite(value), f'{label}: expected finite number')
    require(not nonnegative or value >= 0., f'{label}: expected nonnegative number')
    return value


def flag(value, label):
    require(type(value) is bool, f'{label}: expected boolean')
    return value


def array(value, shape, label):
    if not shape:
        number(value, label)
        return
    require(isinstance(value, list) and len(value) == shape[0], f'{label}: expected shape {shape}')
    for item in value:
        array(item, shape[1:], label)


def close(actual, expected, label):
    number(actual, label)
    require(math.isclose(actual, expected, rel_tol=0., abs_tol=1e-9),
            f'{label}: native value {actual!r} differs from recomputed {expected!r}')


def norm(vector):
    return math.sqrt(sum(x*x for x in vector))


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, f'duplicate JSON key: {key}')
        result[key] = value
    return result


def invalid_constant(value):
    raise ValueError(f'nonfinite JSON constant: {value}')


def portable(value):
    """Keep native scientific metadata/hashes, not private absolute producer paths."""
    if isinstance(value, dict):
        return {k: (Path(v).name if k in {'path', 'lammps_command'} and isinstance(v, str) else portable(v))
                for k, v in value.items()}
    if isinstance(value, list):
        return [portable(v) for v in value]
    if isinstance(value, float):
        number(value, 'metadata')
    return value


def same_pin(actual, expected, label):
    require(actual['sha256'] == expected['sha256'] and actual['bytes'] == expected['bytes'],
            f'{label}: source SHA/length mismatch')


class Reader:
    def __init__(self, root):
        self.root = root.resolve()
        self.sources = {}
        self.cache = {}
        self.manifest = {}
        manifest = self.root / 'SHA256SUMS'
        if manifest.exists():
            data, _ = self.bytes(manifest)
            for line in data.decode('utf-8').splitlines():
                digest, member = line.split(maxsplit=1)
                self.manifest[member.removeprefix('./')] = digest

    def bytes(self, path):
        path = path.resolve()
        data = path.read_bytes()
        member = Path(os.path.relpath(path, self.root)).as_posix()
        pin = dict(member=member, sha256=hashlib.sha256(data).hexdigest(), bytes=len(data))
        if member in self.manifest:
            require(pin['sha256'] == self.manifest[member], f'{member}: original manifest SHA mismatch')
        self.sources[member] = pin
        return data, pin

    def load(self, path, expected=None):
        path = path.resolve()
        if path not in self.cache:
            data, pin = self.bytes(path)
            try:
                value = json.loads(data, object_pairs_hook=unique_object, parse_constant=invalid_constant)
            except (ValueError, UnicodeError) as exc:
                raise ValueError(f'{pin["member"]}: invalid JSON: {exc}') from exc
            require(isinstance(value, dict), f'{pin["member"]}: expected JSON object')
            self.cache[path] = value, pin
        value, pin = self.cache[path]
        if expected is not None:
            same_pin(pin, expected, pin['member'])
        return value, pin

    def native(self, terminal_path, terminal, source, stage):
        # The producer's absolute paths are not portable; its exact same-directory
        # basename is the archived member convention used by hop_compare.py.
        path = terminal_path.parent / Path(source['path']).name
        frame, pin = self.load(path, source)
        require(frame['schema'] == FRAME_SCHEMA and frame['binding'] == terminal['binding']
                and frame['stage'] == stage, f'{pin["member"]}: native stage/binding mismatch')
        return frame, pin

    def header(self, terminal, model, schema, seed, seed_pin, driver_pin, mesh=2):
        require(terminal['schema'] == schema, f'{model}: unexpected terminal schema')
        same_pin(terminal['input'], seed_pin, f'{model} input')
        same_pin(terminal['driver'], driver_pin, f'{model} driver')
        binding = terminal['binding']
        require(binding['input_sha256'] == seed_pin['sha256']
                and binding['driver_sha256'] == driver_pin['sha256'], f'{model}: input/driver binding mismatch')
        require(terminal['geometry'] == {key: seed[key] for key in GEOMETRY_KEYS},
                f'{model}: different cohort/order/cell')
        require(terminal['seed_images'] == [{key: p[key] for key in ('fraction', 'source', 'derivation')}
                                           for p in seed['band']], f'{model}: seed labels/provenance differ')
        require(terminal['g14_summary'] == seed['g14_summary'], f'{model}: G14 summary differs')
        h = binding['hamiltonian']
        require(h['model'] == model and h['ase_version'] == '3.29.0', f'{model}: Hamiltonian differs')
        if model == 'pbe':
            expected = dict(seed['pbe_calculator'], kmesh=[mesh]*3)
            require(h['parameters'] == expected and h['gpaw_version'] == '26.7.0'
                    and h['energy'] == 'force-consistent PBE free energy', f'PBE k{mesh}: settings/convention differ')
            for name, pin in seed['paw_files'].items():
                same_pin(h['paw'][name], pin, f'PBE {name}')
        else:
            require(h['model_file']['sha256'] == MODEL_SHA[model]
                    and h['energy'] == 'native LAMMPS potential energy', f'{model}: potential/convention differs')
        portable(terminal)  # Reject even non-rendered nonfinite scientific metadata.


def image(row, model, mesh=2):
    array(row['positions_A'], (28, 3), 'positions_A')
    array(row['forces_eV_A'], (28, 3), 'forces_eV_A')
    number(row['energy_eV'], 'energy_eV')
    if model == 'pbe':
        number(row['energy_extrapolated_eV'], 'energy_extrapolated_eV')
        require(row['electron_count'] == 271 and row['bands'] == 159
                and type(row['scf_iterations']) is int and 0 < row['scf_iterations'] <= 175,
                'PBE native electron/band/SCF identity differs')
        array(row['ibz_kpoints'], (mesh**3, 3), 'ibz_kpoints')


def plotted_image(row, fraction, zero, pin, index):
    result = dict(seed_fraction=fraction, energy_eV=row['energy_eV'],
                  relative_O0_eV=row['energy_eV']-zero,
                  positions_A=row['positions_A'], forces_eV_A=row['forces_eV_A'],
                  source=pin, native_image_index=index)
    if 'energy_extrapolated_eV' in row:
        result['energy_extrapolated_eV'] = row['energy_extrapolated_eV']
    return result


def seed_input(reader, path):
    seed, pin = reader.load(path)
    require(pin['sha256'] == SEED_SHA and seed['schema'] == 'g17-dilute-hop-input-v1',
            'Not the registered byte-identical Pd27D seed')
    require(seed['symbols'] == ['Pd']*27+['H'] and seed['indices'] == list(range(28))
            and seed['masses_u'] == [106.42]*27+[2.014101778]
            and seed['pbc'] == [True]*3 and seed['repeat'] == 3
            and seed['cell_A'] == [[0., 5.91, 5.91], [5.91, 0., 5.91], [5.91, 5.91, 0.]]
            and [p['fraction'] for p in seed['band']] == FRACTIONS, 'Unexpected dilute cohort/cell/labels')
    return seed, pin


def fixed_panel(reader, path, seed, seed_pin):
    if not path.exists():
        return dict(status='pending', reason='fixed-constrained.json absent', series=[])
    data, pin = reader.load(path)
    require(data['schema'] == 'g17-dilute-common-pbe-geometries-v1', 'Wrong common-coordinate schema')
    same_pin(data['seed'], seed_pin, 'common-coordinate seed')
    require(data['potential_sha256'] == MODEL_SHA and len(data['images']) == 7,
            'Common-coordinate models/image count differ')
    series = []
    for model in ('pbe-k2', 'ace-d3', 'zhou'):
        points = []
        first = data['images'][0]
        zero = first['pbe_energy_free_eV'] if model == 'pbe-k2' else first[model]['energy_eV']
        number(zero, 'common-coordinate O0 energy')
        for i, (row, native) in enumerate(zip(data['images'], seed['band'])):
            require(row['label'] == native['fraction'] and row['positions_A'] == native['positions_A']
                    and row['source_sha256'] == native['source']['sha256']
                    and row['derivation'] == native['derivation'], 'Common-coordinate geometry/source mismatch')
            array(row['positions_A'], (28, 3), 'common positions_A')
            if model == 'pbe-k2':
                energy, relative = row['pbe_energy_free_eV'], row['pbe_minus_first_eV']
                require(energy == native['g14_energy_free_eV'], 'G14 PBE energy differs from pinned seed')
            else:
                energy, relative = row[model]['energy_eV'], row[model]['minus_first_eV']
            number(energy, 'common energy')
            close(relative, energy-zero, 'common relative energy')
            points.append(dict(seed_fraction=row['label'], energy_eV=energy, relative_O0_eV=energy-zero,
                               positions_A=row['positions_A'], seed_source=portable(native['source']),
                               derivation=row['derivation'], source=pin, native_image_index=i))
        series.append(dict(model=model, energy_zero_eV=zero, images=points,
                           energy_convention='PBE force-consistent free energy' if model == 'pbe-k2'
                           else 'native potential energy'))
    return dict(status='available', kind='G14 constrained common-coordinate samples',
                optimized_barrier=False, same_coordinates_across_models=True,
                source=pin, pbe_scope=data['pbe_scope'], series=series)


def endpoint(reader, path, terminal, label, row, model, zero, topology):
    image(row, model)
    native, pin = reader.native(path, terminal, row['source'], f'site-{label}')
    require(len(native['images']) == 1 and all(row[k] == v for k, v in native['images'][0].items()),
            f'{model} {label}: endpoint differs from native image')
    require(flag(row['converged'], 'endpoint converged') == flag(native['converged'], 'native converged'),
            f'{model} {label}: endpoint convergence differs')
    fmax = number(row['fmax_eV_A'], 'endpoint fmax', nonnegative=True)
    close(fmax, native['fmax_eV_A'], 'endpoint native fmax')
    forces = row['forces_eV_A']
    mean = [sum(f[j] for f in forces[:27])/27 for j in range(3)]
    projected = [[f[j]-mean[j] for j in range(3)] for f in forces[:27]] + [forces[27]]
    close(fmax, max(map(norm, projected)), 'Pd-centroid projected endpoint fmax')
    target = number(native['target_fmax_eV_A'], 'endpoint target', nonnegative=True)
    if row['converged']:
        require(fmax <= target+1e-9, f'{model} {label}: converged endpoint exceeds target')
    drift = number(row['site_drift_A'], 'site drift', nonnegative=True)
    accepted = row['converged'] and (drift <= .35 if label != 'T' else topology == 'tetra_local_minimum')
    result = plotted_image(row, SITE_FRACTION[label], zero, pin, 0)
    result.update(label=label, accepted_end_state=accepted, converged=row['converged'],
                  fmax_eV_A=fmax, target_fmax_eV_A=target, site_drift_A=drift,
                  interpretation='tetrahedral relaxation attempt, not a retained well'
                  if label == 'T' and not accepted else 'relaxed site')
    return result


def segment(reader, path, terminal, label, leg, seed, model, zero, accepted):
    native, pin = reader.native(path, terminal, leg['source'], label)
    for key in ('images', 'seed_fractions', 'peak_index', 'converged', 'fmax_eV_A', 'image_fmax_eV_A'):
        require(leg[key] == native[key], f'{model} {label}: {key} differs from native band')
    indices = {'O0-T': range(4), 'T-O1': range(3, 7), 'O0-O1': range(7)}[label]
    fractions = [seed['band'][i]['fraction'] for i in indices]
    rows = leg['images']
    require(leg['seed_fractions'] == fractions and len(rows) == len(fractions), f'{label}: wrong image labels/count')
    for row in rows:
        image(row, model)
    a, b = label.split('-')
    for row, site in ((rows[0], a), (rows[-1], b)):
        require(all(terminal['endpoints'][site][k] == v for k, v in row.items()), f'{label}: endpoint geometry/energy differs')
    forces = native['neb_forces_eV_A']
    array(forces, (len(rows)-2, 28, 3), 'NEB forces_eV_A')
    residuals = [max(map(norm, atom_forces)) for atom_forces in forces]
    require(len(leg['image_fmax_eV_A']) == len(residuals), 'Wrong image residual count')
    for got, expected in zip(leg['image_fmax_eV_A'], residuals):
        close(got, expected, 'image NEB fmax')
    close(leg['fmax_eV_A'], max(residuals), 'band NEB fmax')
    close(native['target_fmax_eV_A'], terminal['binding']['protocol']['fmax_eV_A'], 'band target')
    converged = flag(leg['converged'], 'band converged')
    if converged:
        require(max(residuals) <= native['target_fmax_eV_A']+1e-9, f'{label}: converged band exceeds target')
    index = leg['peak_index']
    require(type(index) is int and 0 < index < len(rows)-1, f'{label}: peak index is not interior')
    peak = rows[index]
    require(leg['peak'] == peak, f'{label}: peak row differs')
    close(peak['energy_eV'], max(row['energy_eV'] for row in rows[1:-1]), 'interior peak energy')
    close(leg['peak_fmax_eV_A'], residuals[index-1], 'peak NEB fmax')
    resolved = converged and peak['energy_eV'] > max(rows[0]['energy_eV'], rows[-1]['energy_eV'])
    require(flag(leg['resolved_peak'], 'resolved_peak') == resolved, f'{label}: inconsistent resolved_peak')
    for key, endpoint_row in (('forward_barrier_eV', rows[0]), ('reverse_barrier_eV', rows[-1])):
        if resolved:
            close(leg[key], peak['energy_eV']-endpoint_row['energy_eV'], f'{label} {key}')
        else:
            require(leg[key] is None, f'{label}: unresolved band has a barrier')
    return dict(label=label, from_site=a, to_site=b, source=pin, render=accepted,
                converged=converged, resolved_peak=resolved, fmax_eV_A=leg['fmax_eV_A'],
                target_fmax_eV_A=native['target_fmax_eV_A'], image_fmax_eV_A=residuals,
                images=[plotted_image(row, f, zero, pin, i) for i, (row, f) in enumerate(zip(rows, fractions))],
                peak=dict(image_index=index, seed_fraction=fractions[index], relative_O0_eV=peak['energy_eV']-zero,
                          energy_eV=peak['energy_eV'], fmax_eV_A=leg['peak_fmax_eV_A']) if accepted else None,
                barriers_eV=dict(forward=leg['forward_barrier_eV'], reverse=leg['reverse_barrier_eV']) if accepted else None)


def neb(reader, path, model, seed, seed_pin, driver_pin):
    if not path.exists():
        return dict(model=model, status='pending', native_status=None, reason='terminal.json absent',
                    accepted=False, segments=[], diagnostic_segments=[], end_states={}, barriers_eV=None), None
    terminal, pin = reader.load(path)
    reader.header(terminal, model, NEB_SCHEMA, seed, seed_pin, driver_pin)
    status = terminal['status']
    require(status in NEB_STATUSES, f'{model}: unknown native status {status!r}')
    if status == 'native_error':
        require(isinstance(terminal['error'], str) and isinstance(terminal['detail'], str), 'Malformed native_error')
        return dict(model=model, status='partial', native_status=status, accepted=False, source=pin,
                    error=terminal['error'], failed_stage=terminal['stage'], segments=[], diagnostic_segments=[],
                    end_states={}, barriers_eV=None, last_evaluations=portable(terminal['last_evaluations'])), terminal
    topology = terminal.get('topology', {}).get('status')
    if status != 'octahedral_endpoint_unresolved':
        require(topology in TOPOLOGIES, f'{model}: missing/unknown tetra topology')
    accepted = status == 'converged'
    endpoints = terminal['endpoints']
    require('O0' in endpoints and set(endpoints) <= set(SITE_FRACTION), f'{model}: malformed endpoints')
    zero = number(endpoints['O0']['energy_eV'], 'O0 energy zero')
    states = {label: endpoint(reader, path, terminal, label, row, model, zero, topology)
              for label, row in endpoints.items()}
    if status != 'octahedral_endpoint_unresolved':
        require(set(endpoints) == set(SITE_FRACTION), f'{model}: incomplete endpoint evaluations')
    split = topology == 'tetra_local_minimum'
    plan = ['O0-T', 'T-O1'] if split else ['O0-O1']
    legs = terminal.get('segments', {})
    require(set(legs) <= set(plan), f'{model}: bands disagree with tetra topology')
    bands = [segment(reader, path, terminal, label, leg, seed, model, zero, accepted)
             for label, leg in legs.items()]
    if 'barrier_eV' in terminal and not accepted:
        require(terminal['barrier_eV'] is None and terminal['highest'] is None,
                f'{model}: partial terminal claims a whole-path barrier')
    trap = None
    if split:
        require(states['T']['accepted_end_state'], f'{model}: claimed tetra well is not converged')
        trap = {well: endpoints['T']['energy_eV']-endpoints[well]['energy_eV'] for well in ('O0', 'O1')}
        for well, value in trap.items():
            close(terminal['tetra_minus_O_eV'][well], value, 'tetra relative energy')
    barriers, highest = None, None
    if accepted:
        require(set(legs) == set(plan) and all(leg['converged'] and leg['resolved_peak'] for leg in legs.values()),
                f'{model}: accepted terminal lacks complete resolved bands')
        require(all(states[name]['accepted_end_state'] for name in ('O0', 'O1')),
                f'{model}: accepted terminal lacks accepted octahedral end states')
        require(terminal['path_kind'] == ('split_tetra' if split else 'continuous_tetra_seeded'), 'Wrong native path kind')
        label = max(legs, key=lambda name: legs[name]['peak']['energy_eV'])
        leg = legs[label]
        high = terminal['highest']
        require(high['segment'] == label and high['image_index'] == leg['peak_index']
                and all(high[k] == v for k, v in leg['peak'].items()), 'Highest image binding differs')
        same_pin(high['source'], leg['source'], 'highest source')
        close(high['neb_fmax_eV_A'], leg['peak_fmax_eV_A'], 'highest fmax')
        barriers = {direction: leg['peak']['energy_eV']-endpoints[site]['energy_eV']
                    for direction, site in (('forward', 'O0'), ('reverse', 'O1'))}
        for key, value in barriers.items():
            close(terminal['barrier_eV'][key], value, 'whole-path barrier')
        highest = dict(segment=label, image_index=leg['peak_index'],
                       seed_fraction=leg['seed_fractions'][leg['peak_index']], relative_O0_eV=barriers['forward'])
    result = dict(model='pbe-k2' if model == 'pbe' else model, status='available' if accepted else 'partial',
                  native_status=status, accepted=accepted, source=pin, binding=portable(terminal['binding']),
                  energy_zero_eV=zero, energy_zero_site='this model relaxed O0',
                  energy_convention=terminal['binding']['hamiltonian']['energy'],
                  path_kind=terminal.get('path_kind'), topology=portable(terminal.get('topology')),
                  topology_evidence_scope='producer terminal; auxiliary curvature parents may not be shipped',
                  end_states=states, retained_tetrahedral_well=split, tetra_minus_O_eV=trap,
                  segments=bands if accepted else [], diagnostic_segments=[] if accepted else bands,
                  barriers_eV=barriers, highest=highest)
    return result, terminal


def fine_landmarks(reader, path, coarse_path, coarse, seed, seed_pin, driver_pin):
    if not path.exists():
        return dict(model='pbe-k3', status='pending', reason='terminal.json absent', markers=[], connect_markers=False)
    terminal, pin = reader.load(path)
    reader.header(terminal, 'pbe', FINE_SCHEMA, seed, seed_pin, driver_pin, mesh=3)
    if terminal['status'] == 'native_error':
        return dict(model='pbe-k3', status='partial', native_status='native_error', source=pin,
                    error=terminal['error'], failed_stage=terminal['stage'], markers=[], connect_markers=False)
    require(terminal['status'] == 'single_points_completed', 'Unknown PBE k3 terminal status')
    require(coarse is not None and coarse['status'] == 'converged', 'k3 requires the exact converged k2 terminal')
    _, coarse_pin = reader.load(coarse_path, terminal['reference'])
    protocol = terminal['binding']['protocol']
    require(protocol['kind'] == 'frozen-landmark PBE sensitivity', 'Wrong k3 protocol')
    same_pin(protocol['reference'], coarse_pin, 'k3 protocol reference')
    split = coarse['topology']['status'] == 'tetra_local_minimum'
    names = ['O0', 'T', 'O1'] if split else ['O0', 'O1']
    all_peaks = flag(protocol['all_peaks'], 'all_peaks')
    peaks = list(coarse['segments']) if all_peaks else [coarse['highest']['segment']]
    names += [f'peak-{label}' for label in peaks]
    fine = terminal['frozen_landmarks']
    require(set(fine) == set(names), 'k3 landmark set differs from native all_peaks protocol')
    zero = number(fine['O0']['energy_eV'], 'k3 O0 energy zero')
    markers = []
    for name in names:
        row = fine[name]
        image(row, 'pbe', mesh=3)
        if name.startswith('peak-'):
            leg = coarse['segments'][name[5:]]
            prior = dict(leg['peak'], source=leg['source'])
            fraction = leg['seed_fractions'][leg['peak_index']]
        else:
            prior = coarse['endpoints'][name]
            fraction = SITE_FRACTION[name]
        require(row['positions_A'] == prior['positions_A'], f'k3 {name}: moved frozen k2 geometry')
        same_pin(row['k2_source'], prior['source'], f'k3 {name} coarse source')
        close(row['k2_energy_eV'], prior['energy_eV'], f'k3 {name} coarse energy')
        native, native_pin = reader.native(path, terminal, row['source'], f'fine-{name}')
        require(native['frozen_geometry'] is True and native['converged'] is True
                and len(native['images']) == 1 and all(row[k] == v for k, v in native['images'][0].items()),
                f'k3 {name}: native frozen image mismatch')
        marker = plotted_image(row, fraction, zero, native_pin, 0)
        marker.update(label=name, raw_atomic_fmax_eV_A=max(map(norm, row['forces_eV_A'])),
                      fmax_interpretation='raw force at frozen k2 geometry; not k3 relaxation/NEB convergence',
                      k2_source=portable(row['k2_source']), k2_energy_eV=row['k2_energy_eV'])
        markers.append(marker)
    differences = {}
    for name in names:
        if name in ('O0', 'O1'):
            continue
        wells = ('O0', 'O1', 'T') if name.startswith('peak-') and split else ('O0', 'O1')
        differences[name] = {}
        for well in wells:
            e = fine[name]['energy_eV']-fine[well]['energy_eV']
            k2 = fine[name]['k2_energy_eV']-fine[well]['k2_energy_eV']
            expected = dict(fine_eV=e, k2_eV=k2, fine_minus_k2_eV=e-k2)
            for key, value in expected.items():
                close(terminal['energy_differences_eV'][name][well][key], value, f'k3 {name}/{well}/{key}')
            differences[name][well] = expected
    require(set(terminal['energy_differences_eV']) == set(differences), 'Unexpected k3 energy differences')
    missing = [f'peak-{label}' for label in coarse['segments'] if f'peak-{label}' not in fine]
    return dict(model='pbe-k3', status='available', native_status=terminal['status'], source=pin,
                binding=portable(terminal['binding']), reference=coarse_pin,
                kind='fixed-geometry k3 landmark markers on converged k2 coordinates',
                energy_zero_eV=zero, energy_zero_site='k3 single point at k2 relaxed O0',
                energy_convention='force-consistent PBE free energy', connect_markers=False,
                optimized_fine_path=False, markers=markers, missing_leg_maxima=missing,
                energy_differences_eV=differences)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--source-root', type=Path, required=True, help='Extracted interface/capsule member root')
    parser.add_argument('--output', required=True, help='One new figure JSON, or - for stdout')
    for name in ('seed', 'fixed-constrained', 'producer', 'ace-d3', 'zhou', 'pbe-k2', 'pbe-k3'):
        parser.add_argument(f'--{name}', type=Path)
    args = parser.parse_args()
    root = args.source_root.resolve()
    reader = Reader(root)
    seed_path = args.seed or root / 'hop/input.json'
    fixed_path = args.fixed_constrained or root / 'hop/fixed-constrained.json'
    producer = args.producer or Path(__file__).resolve().parent.parent / 'potential-reference-source/neb/hop_neb.py'
    seed, seed_pin = seed_input(reader, seed_path)
    _, driver_pin = reader.bytes(producer)
    require(driver_pin['sha256'] == DRIVER_SHA, 'Not the original hop_neb.py producer bytes')
    panel = fixed_panel(reader, fixed_path, seed, seed_pin)
    cases, terminals, paths = [], {}, {}
    for label, model in (('ace-d3', 'ace-d3'), ('zhou', 'zhou'), ('pbe-k2', 'pbe')):
        path = getattr(args, label.replace('-', '_')) or root / 'hop' / label / 'terminal.json'
        result, terminal = neb(reader, path, model, seed, seed_pin, driver_pin)
        result['model'] = label
        cases.append(result)
        terminals[label], paths[label] = terminal, path
    k3_path = args.pbe_k3 or root / 'hop/pbe-k3/terminal.json'
    landmarks = fine_landmarks(reader, k3_path, paths['pbe-k2'], terminals['pbe-k2'], seed, seed_pin, driver_pin)
    result = dict(schema='g17-potential-hop-figure-v1', figure_id='potential-hop',
                  cohort=dict(description='one dilute periodic Pd27D cohort/cell; x=1/27',
                              physical_D_index=27, chemical_symbol_at_D_index='H',
                              **{key: seed[key] for key in GEOMETRY_KEYS}),
                  coordinate=dict(field='seed_fraction', ticks=[0., .5, 1.], tick_labels=['O0', 'T seed', 'O1'],
                                  units='dimensionless', meaning='ordered original PBE-seed reaction-coordinate labels',
                                  geometric_arclength=False, same_relaxed_coordinates_across_models=False),
                  units=dict(energy='eV per Pd27D cell', positions='angstrom', force='eV/angstrom'),
                  panels=dict(common_coordinate=panel,
                              independent_neb=dict(kind='alternative model-optimized paths on one cohort/cell',
                                                   cases=cases, pbe_k3_landmarks=landmarks)),
                  scientific_caveats=[
                      'Each series uses its own O0 zero; absolute Hamiltonian energies are not compared.',
                      'Common-coordinate G14 constrained samples are not independently optimized CI-NEB barriers.',
                      'Independent bands share seed labels, not relaxed Cartesian geometries or geometric arclength.',
                      'Both split-leg maxima and a retained tetrahedral well are preserved; a one-band path is not split artificially.',
                      'Only complete converged terminals contribute renderable peaks and barriers; partial bands are diagnostics only.',
                      'PBE k3 supplies frozen k2 landmark mesh sensitivity, not a fine-mesh path, interpolation or relaxation.',
                      'Electronic static energies and dilute barriers alone do not establish finite-loading diffusion or quantum-bead force accuracy.',
                  ], seed_source=seed_pin, producer_source=driver_pin,
                  sources=sorted(reader.sources.values(), key=lambda pin: pin['member']))
    text = json.dumps(result, indent=2, allow_nan=False) + '\n'
    if args.output == '-':
        sys.stdout.write(text)
    else:
        with Path(args.output).open('x', encoding='utf-8') as stream:
            stream.write(text)
    return 0


if __name__ == '__main__':
    try:
        raise SystemExit(main())
    except (ValueError, KeyError, TypeError, IndexError, OSError) as exc:
        print(f'read_neb_terminals: {exc}', file=sys.stderr)
        raise SystemExit(2)
