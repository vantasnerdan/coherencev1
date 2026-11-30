#!/usr/bin/env python3
"""Build one render-ready G17 thermal force-parity JSON from native point bytes.

Python standard library only: this reader never imports ASE/GPAW or runs a model.
Example (paths relative to papers/potential-reference-source)::

    python read_thermal_points.py --input thermal/thermal-input \
        --reference interface/thermal/gpaw \
        --candidates interface/thermal/candidates --output force-parity.json

--input is the sealed six-frame input directory, not a point directory. Reference
layout is k{3,4}/FRAME_ID/point.json; candidates are {ace-d3,zhou}/FRAME_ID/point.json.
Absent point files are pending, even when entire result roots do not yet exist.
An existing malformed point is an error, never a missing point. The input index
and six frame files are mandatory. Omit --output to write the single JSON to stdout.

Contract: force_parity.by_mesh.k{3,4}.{ace-d3,zhou} contains by_frame scatter arrays
and by_loading RMS tables. Every frame retains its sample, native atom order and
species. Each axis has reference_eV_A, compared_eV_A and delta_eV_A arrays; pending
arrays are null. RMS is around identity parity, never around a fitted line. Axis
RMS divides by observed atom samples; component RMS divides by 3 times that count.
Loading tables pool only the explicitly listed matched frames with equal atom
weight. Neither meshes nor loadings are pooled. x0/D is not_applicable, not zero.

points preserves native energy field names and source SHA-256. relative_energies
contains s2-minus-s1 totals only within a loading, method, mesh and named energy
convention. mesh_movement contains same-frame k4-minus-k3 forces/energies and the
change of s2-minus-s1 energies when all four genuine PBE points exist. Absolute
candidate/PBE energy parity is deliberately absent: their energy zeros differ.
Completeness and a k3-to-k4 move are not mesh or ensemble convergence certificates.
"""

import argparse
from functools import lru_cache
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import re
import sys


INDEX_SHA256 = '8aa53a5627743e4120189e570687aafb084962a4cea34154a8a835e97a3a7668'
POTENTIALS = {
    'ace-d3': 'ab6a56f93d2e89570825930299f20174b2251bd177e7d76840066bc396037705',
    'zhou': 'bd816b2f8510b1642671afd0dd15bc4590df2fb6ed3cce585b3f9ca7ae06e7b5',
}
PAW = {
    'Pd.10.PBE.gz': '3c6cfd1de7e6d6815d58c9521b2bc7cec27ede8e83554ed1f0151f979761bbb4',
    'H.PBE.gz': '3136ad73c02d471f99dd5f82e451b2061952970556a260d38b53b5020dc94ae7',
}
LOADINGS = {'x0': (0.0, 0), 'x063': (0.625, 20), 'x1': (1.0, 32)}
METHODS = ('ace-d3', 'zhou', 'gpaw-k3', 'gpaw-k4')
AXES = ('x', 'y', 'z')
SPECIES = ('Pd', 'D')
ENERGY_FIELDS = ('energy_free_eV', 'energy_extrapolated_eV')
DIGEST = re.compile(r'[0-9a-f]{64}\Z')


def require(condition, path, message):
    if not condition:
        raise ValueError(f'{path}: {message}')


def finite_float(text):
    value = float(text)
    if not math.isfinite(value):
        raise ValueError(f'non-finite JSON number: {text}')
    return value


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f'duplicate JSON key: {key}')
        result[key] = value
    return result


def reject_constant(text):
    raise ValueError(f'non-standard JSON numeric constant: {text}')


def byte_identity(path, raw):
    return {'member': path.name, 'sha256': sha256(raw).hexdigest(), 'bytes': len(raw)}


@lru_cache(maxsize=None)
def member_manifest(path):
    """Read an existing original packet manifest without modifying any bytes."""
    raw = path.read_bytes()
    entries = {}
    for line in raw.decode('utf-8').splitlines():
        match = re.fullmatch(r'([0-9a-f]{64}) [ *](.+)', line)
        require(match is not None, path, 'malformed SHA256SUMS line')
        member = match[2].removeprefix('./')
        require(member not in entries, path, f'duplicate manifest member: {member}')
        entries[member] = match[1]
    return entries, byte_identity(path, raw)


def source_identity(path, raw, root, role):
    source = dict(byte_identity(path, raw), root_role=role, member=path.relative_to(root).as_posix())
    # When a packet manifest actually lists this member, bind to its original
    # member name and hash. Unlisted newly returned points still retain byte SHA.
    for ancestor in path.parents:
        manifest = ancestor / 'SHA256SUMS'
        if manifest.is_file():
            entries, identity = member_manifest(manifest)
            member = path.relative_to(ancestor).as_posix()
            if member in entries:
                require(entries[member] == source['sha256'], path, 'original packet member SHA-256 differs')
                source.update(packet_member=member, packet_manifest=identity)
                break
    return source


def read_document(path, root, role):
    raw = path.read_bytes()
    try:
        doc = json.loads(raw, parse_float=finite_float, parse_constant=reject_constant,
                         object_pairs_hook=unique_object)
    except (ValueError, UnicodeError) as exc:
        raise ValueError(f'{path}: invalid JSON: {exc}') from exc
    require(isinstance(doc, dict), path, 'expected a JSON object')
    return doc, source_identity(path, raw, root, role)


def number(doc, key, path):
    value = doc.get(key)
    require(type(value) in (int, float) and math.isfinite(value), path,
            f'{key} must be finite and numeric')
    return value


def matrix(doc, key, rows, path):
    values = doc.get(key)
    require(isinstance(values, list) and len(values) == rows and all(
        isinstance(row, list) and len(row) == 3 and all(
            type(value) in (int, float) and math.isfinite(value) for value in row
        ) for row in values
    ), path, f'{key} must be a finite numeric ({rows}, 3) matrix')
    return values


def read_frames(root):
    path = root / 'index.json'
    index, source = read_document(path, root, 'sealed-thermal-input')
    require(source['sha256'] == INDEX_SHA256, path, 'not the sealed G17 six-frame index bytes')
    require(index.get('schema') == 'g17-thermal-index-v1', path, 'wrong index schema')
    entries = index.get('frames')
    require(isinstance(entries, list) and len(entries) == 6, path, 'expected six indexed frames')
    frames = {}
    for label, (loading, deuterons) in LOADINGS.items():
        for sample in (1, 2):
            frame_id = f'{label}-s{sample}'
            matches = [entry for entry in entries if isinstance(entry, dict) and entry.get('id') == frame_id]
            require(len(matches) == 1, path, f'expected exactly one index entry for {frame_id}')
            entry = matches[0]
            require(entry.get('loading') == loading and type(entry.get('sample')) is int
                    and entry['sample'] == sample, path, f'wrong loading/sample for {frame_id}')
            member = entry.get('file')
            require(member == f'{label}/s{sample}.json', path, f'wrong sealed member for {frame_id}')
            frame_path = root / member
            doc, frame_source = read_document(frame_path, root, 'sealed-thermal-input')
            require(frame_source['sha256'] == entry.get('sha256'), frame_path, 'frame SHA-256 differs from index')
            require(doc.get('schema') == 'g17-thermal-frame-v1' and doc.get('id') == frame_id,
                    frame_path, 'frame schema or ID differs')
            require(doc.get('loading') == loading and type(doc.get('sample')) is int
                    and doc['sample'] == sample, frame_path, 'frame loading/sample differs')
            count = 32 + deuterons
            atoms = doc.get('atoms')
            require(isinstance(atoms, list) and len(atoms) == count
                    and all(isinstance(atom, dict) for atom in atoms), frame_path, 'wrong native atoms')
            ids = [atom.get('id') for atom in atoms]
            symbols = [atom.get('species') for atom in atoms]
            require(all(type(atom_id) is int for atom_id in ids) and ids == list(range(1, count + 1))
                    and symbols == ['Pd'] * 32 + ['D'] * deuterons,
                    frame_path, 'native atom IDs/species/order differs')
            require(doc.get('pbc') == [True, True, True]
                    and all(type(flag) is bool for flag in doc['pbc']), frame_path, 'pbc must be three true flags')
            cell = matrix(doc, 'cell_A', 3, frame_path)
            positions = matrix(doc, 'positions_A', count, frame_path)
            temperature = number(doc, 'temperature_K', frame_path)
            require(temperature > 0, frame_path, 'snapshot temperature must be positive')
            frames[frame_id] = {
                'frame_id': frame_id, 'loading_label': label, 'loading': loading, 'sample': sample,
                'composition': {'Pd': 32, 'D': deuterons}, 'atom_ids': ids, 'symbols': symbols,
                'cell_A': cell, 'positions_A': positions, 'pbc': doc['pbc'], 'temperature_K': temperature,
                'step': doc['step'], 'time_ps': doc['time_ps'], 'producer': doc['producer'],
                'source_dump_sha256': doc['source_dump_sha256'], 'source': frame_source,
            }
    return frames, source


def read_point(path, root, method, frame):
    try:
        doc, source = read_document(path, root, method)
    except FileNotFoundError:
        # A dangling point symlink is present-but-unreadable, not pending output.
        if os.path.lexists(path):
            raise
        return {'status': 'pending', 'expected_member': path.relative_to(root).as_posix(),
                'root_role': method, 'reason': 'point.json absent'}
    model = 'gpaw' if method.startswith('gpaw-') else method
    require(doc.get('schema') == 'g17-thermal-point-v1' and doc.get('model') == model,
            path, f'expected native {model} thermal point')
    require(doc.get('frame_id') == frame['frame_id'] and doc.get('frame_sha256') == frame['source']['sha256'],
            path, 'frame ID or exact frame digest differs')
    ids = doc.get('atom_ids')
    require(isinstance(ids, list) and all(type(atom_id) is int for atom_id in ids)
            and ids == frame['atom_ids'] and doc.get('symbols') == frame['symbols'],
            path, 'ordered atom IDs/species differ from sealed frame')
    require(doc.get('pbc') == frame['pbc'] and all(type(flag) is bool for flag in doc['pbc']),
            path, 'periodic flags differ from sealed frame')
    for key, rows in (('cell_A', 3), ('positions_A', len(ids))):
        require(matrix(doc, key, rows, path) == frame[key], path,
                f'{key} differs from exact sealed geometry; no tolerance/reordering allowed')
    forces = matrix(doc, 'forces_eV_A', len(ids), path)
    producer = doc.get('producer')
    require(isinstance(producer, dict) and isinstance(producer.get('script_sha256'), str)
            and DIGEST.fullmatch(producer['script_sha256']), path, 'missing/invalid producer script digest')
    if model == 'gpaw':
        mesh = int(method[-1])
        require(type(doc.get('mesh')) is int and doc['mesh'] == mesh, path, 'wrong declared mesh')
        calculator = doc.get('calculator')
        require(isinstance(calculator, dict) and calculator.get('xc') == 'PBE', path, 'expected explicit PBE calculator')
        require(calculator.get('kpts') == {'size': [mesh] * 3, 'gamma': True}, path, 'calculator mesh differs')
        require(calculator.get('paw_sha256') == PAW and number(calculator, 'cutoff_eV', path) == 500,
                path, 'PBE setup bytes/cutoff differ from the thermal reference contract')
        expected = 320 + frame['composition']['D']
        require(abs(number(doc, 'electron_count', path) - expected) < 1e-8
                and calculator.get('expected_electrons') == expected, path, 'wrong Pd10+D1 electron count')
        tail = number(doc, 'maximum_last_band_occupation', path)
        require(0 <= tail <= 1e-6, path, 'last band occupation violates native acceptance bound')
        iterations, maxiter = doc.get('scf_iterations'), calculator.get('maxiter')
        require(type(iterations) is int and type(maxiter) is int and 0 < iterations <= maxiter,
                path, 'invalid SCF iteration count')
        matrix(doc, 'bz_kpoints', mesh ** 3, path)
        weights = doc.get('ibz_weights')
        require(isinstance(weights, list) and weights and all(
            type(weight) in (int, float) and math.isfinite(weight) and weight > 0 for weight in weights
        ) and abs(math.fsum(weights) - 1) < 1e-12, path, 'invalid irreducible k-point weights')
        matrix(doc, 'ibz_kpoints', len(weights), path)
        energies = {field: number(doc, field, path) for field in ENERGY_FIELDS}
    else:
        require('mesh' not in doc and doc.get('potential_sha256') == POTENTIALS[model],
                path, 'candidate mesh/potential identity differs')
        executable = doc.get('executable_sha256')
        require(isinstance(executable, str) and DIGEST.fullmatch(executable), path, 'invalid native executable digest')
        energies = {'energy_eV': number(doc, 'energy_eV', path)}
    excluded = {'forces_eV_A', 'positions_A', 'cell_A', 'atom_ids', 'symbols', *energies}
    return {'status': 'complete', 'source': source, 'native_energy_fields': energies,
            'native_metadata': {key: value for key, value in doc.items() if key not in excluded},
            '_forces': forces}


def point_key(method, frame_id):
    return f'{method}/{frame_id}'


def coverage(expected, included):
    return {'expected_frame_ids': expected, 'included_frame_ids': included,
            'missing_frame_ids': [frame_id for frame_id in expected if frame_id not in included],
            'expected_frames': len(expected), 'matched_frames': len(included)}


def availability(observed, expected):
    if expected == 0:
        return 'not_applicable'
    return 'complete' if observed == expected else ('partial' if observed else 'pending')


def rms_tables(frames, expected, included, differences):
    tables = {}
    for species in SPECIES:
        expected_atoms = sum(frames[frame_id]['composition'][species] for frame_id in expected)
        vectors = [vector for frame_id in included
                   for symbol, vector in zip(frames[frame_id]['symbols'], differences[frame_id], strict=True)
                   if symbol == species]
        count = len(vectors)
        components = [value for vector in vectors for value in vector]
        tables[species] = {
            'status': availability(count, expected_atoms),
            'expected_atom_samples': expected_atoms, 'observed_atom_samples': count,
            'component_denominator': 3 * count, 'expected_component_count': 3 * expected_atoms,
            'component_rms_eV_A': math.hypot(*components) / math.sqrt(3 * count) if count else None,
            'axes': {
                axis: {
                    'denominator': count,
                    'rms_eV_A': math.hypot(*(vector[col] for vector in vectors)) / math.sqrt(count) if count else None,
                    'mean_signed_eV_A': math.fsum(vector[col] for vector in vectors) / count if count else None,
                    'max_absolute_eV_A': max(abs(vector[col]) for vector in vectors) if count else None,
                } for col, axis in enumerate(AXES)
            },
        }
    return tables


def force_comparison(frames, points, compared, reference):
    by_frame, differences, included = {}, {}, []
    for frame_id, frame in frames.items():
        keys = [point_key(method, frame_id) for method in (compared, reference)]
        missing = [key for key in keys if points[key]['status'] != 'complete']
        axes = None
        if not missing:
            left, right = (points[key]['_forces'] for key in keys)
            differences[frame_id] = [[math.fsum((a, -b)) for a, b in zip(lrow, rrow, strict=True)]
                                     for lrow, rrow in zip(left, right, strict=True)]
            included.append(frame_id)
            axes = {axis: {'reference_eV_A': [row[col] for row in right],
                           'compared_eV_A': [row[col] for row in left],
                           'delta_eV_A': [row[col] for row in differences[frame_id]]}
                    for col, axis in enumerate(AXES)}
        matched = [] if missing else [frame_id]
        by_frame[frame_id] = {
            'status': 'pending' if missing else 'complete', 'loading': frame['loading'],
            'sample': frame['sample'], 'frame_sha256': frame['source']['sha256'],
            'point_keys': keys, 'pending_point_keys': missing,
            'atom_ids': frame['atom_ids'], 'symbols': frame['symbols'], 'axes': axes,
            'coverage': coverage([frame_id], matched),
            'rms_by_species': rms_tables(frames, [frame_id], matched, differences),
        }
    by_loading = {}
    for label, (loading, _) in LOADINGS.items():
        expected = [frame_id for frame_id, frame in frames.items() if frame['loading_label'] == label]
        matched = [frame_id for frame_id in expected if frame_id in included]
        by_loading[label] = {
            'loading': loading, 'status': availability(len(matched), len(expected)),
            'coverage': coverage(expected, matched),
            'pending_point_keys': [point_key(method, frame_id) for frame_id in expected
                                   for method in (compared, reference)
                                   if points[point_key(method, frame_id)]['status'] != 'complete'],
            'rms_by_species': rms_tables(frames, expected, matched, differences),
        }
    return {'compared_method': compared, 'reference_method': reference,
            'difference': f'{compared} minus {reference}',
            'status': availability(len(included), len(frames)),
            'coverage': coverage(list(frames), included), 'by_frame': by_frame, 'by_loading': by_loading}


def energy_difference(points, terms, fields):
    """No numeric value unless every specified point exists and was validated."""
    missing = [key for _, key in terms if points[key]['status'] != 'complete']
    return {
        'status': 'pending' if missing else 'complete',
        'point_keys': [key for _, key in terms], 'pending_point_keys': missing,
        'differences_eV': {field: None if missing else math.fsum(
            sign * points[key]['native_energy_fields'][field] for sign, key in terms
        ) for field in fields},
    }


def relative_energies(points):
    result = {}
    for method in METHODS:
        fields = ENERGY_FIELDS if method.startswith('gpaw-') else ('energy_eV',)
        result[method] = {
            label: dict(energy_difference(points, [(-1, point_key(method, f'{label}-s1')),
                                                   (1, point_key(method, f'{label}-s2'))], fields),
                        loading=loading, anchor_frame_id=f'{label}-s1', target_frame_id=f'{label}-s2')
            for label, (loading, _) in LOADINGS.items()
        }
    return {'definition': 's2 minus s1; same loading/method/mesh/native energy field only', 'by_method': result}


def build_report(input_root, reference_root, candidate_root):
    frames, index_source = read_frames(input_root)
    points = {}
    for method in METHODS:
        root = reference_root if method.startswith('gpaw-') else candidate_root
        folder = method.removeprefix('gpaw-') if method.startswith('gpaw-') else method
        for frame_id, frame in frames.items():
            points[point_key(method, frame_id)] = read_point(root / folder / frame_id / 'point.json', root, method, frame)
    force_parity = {
        f'k{mesh}': {model: force_comparison(frames, points, model, f'gpaw-k{mesh}') for model in POTENTIALS}
        for mesh in (3, 4)
    }
    movement = {
        'definition': 'PBE k4 minus PBE k3 on the identical sealed frame and ordered atoms',
        'forces': force_comparison(frames, points, 'gpaw-k4', 'gpaw-k3'),
        'native_energy_fields_by_frame': {
            frame_id: energy_difference(points, [(1, point_key('gpaw-k4', frame_id)),
                                                 (-1, point_key('gpaw-k3', frame_id))], ENERGY_FIELDS)
            for frame_id in frames
        },
        'relative_energy_movement_by_loading': {
            label: dict(energy_difference(points, [
                (1, point_key('gpaw-k4', f'{label}-s2')), (-1, point_key('gpaw-k4', f'{label}-s1')),
                (-1, point_key('gpaw-k3', f'{label}-s2')), (1, point_key('gpaw-k3', f'{label}-s1')),
            ], ENERGY_FIELDS), definition='(k4 s2-minus-s1) minus (k3 s2-minus-s1)', loading=loading)
            for label, (loading, _) in LOADINGS.items()
        },
    }
    present = sum(point['status'] == 'complete' for point in points.values())
    return {
        'schema': 'g17-thermal-force-parity-figure-v1', 'status': availability(present, len(points)),
        'reader_source': byte_identity(Path(__file__), Path(__file__).read_bytes()),
        'units': {'force': 'eV/angstrom', 'energy': 'eV total per cell', 'positions': 'angstrom', 'temperature': 'K'},
        'primary_reference': 'gpaw-k4', 'control_reference': 'gpaw-k3',
        'definitions': {
            'component_rms': 'sqrt(sum(delta_F[i,c]^2)/(3*N_atom_samples)); c=x,y,z',
            'axis_rms': 'sqrt(sum(delta_F[i,c]^2)/N_atom_samples) for the named Cartesian axis',
            'force_difference': 'candidate minus PBE; no regression fit, centering, rotation or atom remapping',
            'loading_pool': 'equal atom weight over included_frame_ids only; s1 and s2 also shown separately',
            'missing_numeric': 'null is unavailable/not applicable, never an estimated zero',
            'x0_D': 'not_applicable: the sealed x0 frames contain no D atoms',
            'native_energies': 'energy_eV=candidate total; energy_free_eV=PBE force-consistent free energy; '
                               'energy_extrapolated_eV=PBE extrapolated energy',
            'provenance': 'SHA-256 hashes original file bytes, not normalized/reserialized JSON; packet_manifest '
                          'is included only where that manifest lists and verifies the original packet_member',
        },
        'limitations': [
            'These are frozen ACE-D3-generated, 300 K-target Nose-Hoover trajectory snapshots, not exact 300 K configurations.',
            'k4 is the designated primary reference, not a claim of mesh convergence; k3 and k4 are never pooled.',
            'k3-to-k4 movement is an observed same-frame discretization change, not an error bound or convergence proof.',
            'Incomplete frame coverage is not a two-frame result; even complete coverage is not ensemble convergence.',
            'No confidence interval or independent-sample count is inferred from the two correlated trajectory snapshots.',
            'Absolute PBE/candidate energy zeros differ: no cross-method absolute energy residual or parity is defined.',
            'Thermal force agreement alone does not establish diffusion accuracy or force accuracy on quantum bead configurations.',
        ],
        'input_index': index_source, 'frames': frames,
        'source_coverage': {'expected_point_count': len(points), 'present_point_count': present,
                            'pending_point_keys': [key for key, point in points.items() if point['status'] != 'complete']},
        'points': {key: {name: value for name, value in point.items() if name != '_forces'}
                   for key, point in points.items()},
        'force_parity': {'by_mesh': force_parity}, 'relative_energies': relative_energies(points),
        'mesh_movement': movement,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--input', type=Path, required=True, help='sealed directory containing index.json and x*/s*.json')
    parser.add_argument('--reference', type=Path, required=True, help='PBE root with k3/ and k4/ (may be absent/pending)')
    parser.add_argument('--candidates', type=Path, required=True, help='root with ace-d3/ and zhou/ (may be absent/pending)')
    parser.add_argument('--output', type=Path, help='one output JSON file; default stdout; parent directory must exist')
    args = parser.parse_args()
    try:
        report = build_report(args.input, args.reference, args.candidates)
        payload = json.dumps(report, indent=2, allow_nan=False) + '\n'
        if args.output is None:
            sys.stdout.write(payload)
        else:
            # Do not overwrite a scientific input, even if accidentally supplied as --output.
            output = args.output.resolve()
            source_paths = {args.input.resolve() / report['input_index']['member']}
            source_paths.update(args.input.resolve() / f['source']['member'] for f in report['frames'].values())
            for key, value in report['points'].items():
                if 'source' in value:
                    root = args.reference if key.startswith('gpaw-') else args.candidates
                    source_paths.add(root.resolve() / value['source']['member'])
            require(output not in source_paths and output != Path(__file__).resolve(), args.output,
                    '--output would overwrite reader or scientific input')
            args.output.write_text(payload, encoding='utf-8')
    except (OSError, ValueError, OverflowError, TypeError, KeyError) as exc:
        parser.exit(1, f'{parser.prog}: {exc}\n')


if __name__ == '__main__':
    main()
