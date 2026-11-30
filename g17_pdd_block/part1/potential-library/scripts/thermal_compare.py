"""Read the six G17 thermal frames and report same-atom force and energy data.

Usage: python thermal_compare.py --input input --reference dft \
    --candidates candidates --output comparison --control-mesh 3

Index order fixes the first frame at each loading as the energy anchor for
all methods and meshes. Repeat --control-mesh to include more mesh controls.
Missing control frames are explicit; the primary mesh must cover all frames.
"""

import argparse
import csv
from dataclasses import dataclass
from hashlib import sha256
from io import StringIO
import json
from math import fsum, isclose, isfinite
from pathlib import Path

import numpy as np


LOADINGS = (0.0, 0.625, 1.0)
POTENTIALS = {
    'ace-d3': 'ab6a56f93d2e89570825930299f20174b2251bd177e7d76840066bc396037705',
    'zhou': 'bd816b2f8510b1642671afd0dd15bc4590df2fb6ed3cce585b3f9ca7ae06e7b5',
}
PBC = [True, True, True]
AXES = ('x', 'y', 'z')
DFT_ENERGIES = ('free', 'extrapolated')


@dataclass(frozen=True, eq=False)
class Frame:
    id: str
    loading: float
    sample: object
    atom_ids: list
    symbols: np.ndarray
    cell: np.ndarray
    positions: np.ndarray
    temperature_K: float
    composition: dict
    source: dict


@dataclass(frozen=True, eq=False)
class Point:
    forces: np.ndarray
    energies: dict
    source: dict
    metadata: dict


def require(condition, path, message):
    if not condition:
        raise ValueError(f'{path}: {message}')


def identity(path, raw):
    return {'path': str(path.resolve()), 'sha256': sha256(raw).hexdigest(), 'bytes': len(raw)}


def read_document(path):
    raw = path.read_bytes()
    try:
        doc = json.loads(raw)
    except ValueError as exc:
        raise ValueError(f'{path}: {exc}') from exc
    require(isinstance(doc, dict), path, 'expected a JSON object')
    return doc, identity(path, raw)


def number(doc, key, path):
    value = doc.get(key)
    require(type(value) in (int, float) and isfinite(value), path, f'{key} must be finite and numeric')
    return float(value)


def matrix(doc, key, rows, path):
    data = doc.get(key)
    require(isinstance(data, list) and len(data) == rows and all(
        isinstance(row, list) and len(row) == 3 and all(type(x) in (int, float) for x in row)
        for row in data
    ), path, f'{key} must have shape ({rows}, 3) with numeric entries')
    values = np.asarray(data, dtype=np.float64)
    require(np.isfinite(values).all(), path, f'{key} contains a non-finite value')
    return values


def is_atom_id(value):
    return type(value) is int or (isinstance(value, str) and bool(value))


def is_periodic(value):
    return isinstance(value, list) and len(value) == 3 and all(flag is True for flag in value)


def read_frames(root):
    index_path = root / 'index.json'
    index, index_source = read_document(index_path)
    entries = index.get('frames')
    require(isinstance(entries, list) and len(entries) == 6, index_path, 'expected six frame entries')
    frames = {}
    groups = {loading: [] for loading in LOADINGS}
    for entry in entries:
        require(isinstance(entry, dict), index_path, 'expected a frame entry object')
        frame_id = entry.get('id')
        require(isinstance(frame_id, str) and frame_id not in ('', '.', '..')
                and Path(frame_id).name == frame_id and frame_id not in frames,
                index_path, f'invalid or duplicate frame ID: {frame_id!r}')
        loading = number(entry, 'loading', index_path)
        require(loading in groups and 'sample' in entry, index_path, f'invalid loading or missing sample for {frame_id}')
        filename = entry.get('file')
        require(isinstance(filename, str) and bool(filename), index_path, f'missing file for {frame_id}')
        path = root / filename
        require(not Path(filename).is_absolute() and path.resolve().is_relative_to(root.resolve()),
                index_path, f'frame file must be within the input directory: {filename}')
        doc, source = read_document(path)
        require(entry.get('sha256') == source['sha256'], path, 'frame SHA-256 differs from index')
        require(doc.get('schema') == 'g17-thermal-frame-v1' and doc.get('id') == frame_id,
                path, 'frame schema or ID differs')
        require(is_periodic(doc.get('pbc')), path, f'pbc must be {PBC}')
        if 'loading' in doc:
            require(number(doc, 'loading', path) == loading, path, 'loading differs from index')
        if 'sample' in doc:
            require(doc['sample'] == entry['sample'], path, 'sample differs from index')
        atoms = doc.get('atoms')
        require(isinstance(atoms, list) and atoms and all(isinstance(atom, dict) for atom in atoms),
                path, 'expected a nonempty list of atoms')
        atom_ids = [atom.get('id') for atom in atoms]
        require(all(map(is_atom_id, atom_ids)) and len(set(map(str, atom_ids))) == len(atoms),
                path, 'atom IDs must be nonempty strings or integers and distinct in the CSV')
        symbols = [atom.get('species') for atom in atoms]
        require(all(symbol in ('Pd', 'D') for symbol in symbols), path, 'atom species must be Pd or D')
        composition = {species: symbols.count(species) for species in ('Pd', 'D')}
        require(composition['Pd'] and composition['D'] / composition['Pd'] == loading,
                path, 'D/Pd atom count ratio differs from loading')
        group = groups[loading]
        require(not group or group[0].composition == composition, path, 'composition differs within loading')
        frame = Frame(frame_id, loading, entry['sample'], atom_ids, np.asarray(symbols),
                      matrix(doc, 'cell_A', 3, path), matrix(doc, 'positions_A', len(atoms), path),
                      number(doc, 'temperature_K', path), composition, source)
        frames[frame_id] = frame
        group.append(frame)
    for loading, group in groups.items():
        require(len(group) == 2, index_path, f'expected two frames at loading {loading:g}')
    return frames, groups, index_source


def read_point(path, frame, method, mesh):
    doc, source = read_document(path)
    require(doc.get('schema') == 'g17-thermal-point-v1' and doc.get('model') == method,
            path, f'expected a {method} thermal point')
    require(doc.get('frame_id') == frame.id and doc.get('frame_sha256') == frame.source['sha256'],
            path, 'frame ID or SHA-256 differs from the indexed frame')
    atom_ids = doc.get('atom_ids')
    require(isinstance(atom_ids, list) and all(map(is_atom_id, atom_ids)) and atom_ids == frame.atom_ids
            and doc.get('symbols') == frame.symbols.tolist(), path, 'ordered atom IDs or species differ')
    if 'pbc' in doc:
        require(is_periodic(doc['pbc']), path, 'pbc differs from the indexed frame')
    count = len(frame.atom_ids)
    require(np.array_equal(matrix(doc, 'cell_A', 3, path), frame.cell)
            and np.array_equal(matrix(doc, 'positions_A', count, path), frame.positions),
            path, 'cell or ordered positions differ from the indexed frame')
    forces = matrix(doc, 'forces_eV_A', count, path)
    if method == 'gpaw':
        require(type(doc.get('mesh')) is int and doc['mesh'] == mesh, path, f'expected declared mesh {mesh}')
        calculator = doc.get('calculator')
        require(isinstance(calculator, dict), path, 'calculator must be an object')
        if 'xc' in calculator:
            require(calculator['xc'] == 'PBE', path, 'declared exchange-correlation functional must be PBE')
        iterations = doc.get('scf_iterations')
        require(type(iterations) is int and iterations > 0, path, 'scf_iterations must be a positive integer')
        electrons = number(doc, 'electron_count', path)
        expected = 10 * frame.composition['Pd'] + frame.composition['D']
        require(isclose(electrons, expected, rel_tol=0, abs_tol=1e-8), path,
                f'electron_count {electrons:g} differs from Pd10+D1 ({expected})')
        tail = number(doc, 'maximum_last_band_occupation', path)
        require(tail >= 0, path, 'maximum_last_band_occupation must be nonnegative')
        energies = {kind: number(doc, f'energy_{kind}_eV', path) for kind in DFT_ENERGIES}
        metadata = dict(calculator=calculator, scf_iterations=iterations, electron_count=electrons,
                        expected_electron_count=expected, maximum_last_band_occupation=tail)
    else:
        require('mesh' not in doc, path, 'candidate points do not declare a mesh')
        require(doc.get('potential_sha256') == POTENTIALS[method], path, f'{method} potential SHA-256 differs')
        energies = {'potential': number(doc, 'energy_eV', path)}
        metadata = {'potential_sha256': doc['potential_sha256']}
    return Point(forces, energies, source, metadata)


def read_points(root, folder, frames, method, mesh=None, *, optional=False):
    points = {}
    for frame in frames.values():
        path = root / folder / frame.id / 'point.json'
        try:
            points[frame.id] = read_point(path, frame, method, mesh)
        except FileNotFoundError:
            if not optional:
                raise
    return points


def force_stats(vectors):
    squares = vectors ** 2
    return {
        'atom_count': len(vectors),
        'component_rmse_eV_A': float(np.sqrt(squares.mean())),
        'max_atom_norm_eV_A': float(np.sqrt(squares.sum(axis=1).max())),
        'components': {
            axis: {
                'mean_signed_eV_A': float(vectors[:, col].mean()),
                'mae_eV_A': float(np.abs(vectors[:, col]).mean()),
                'rmse_eV_A': float(np.sqrt(squares[:, col].mean())),
                'max_absolute_eV_A': float(np.abs(vectors[:, col]).max()),
            }
            for col, axis in enumerate(AXES)
        },
    }


def by_species(vectors, symbols):
    return {'all': force_stats(vectors), **{
        species: force_stats(vectors[mask]) for species in ('Pd', 'D')
        if (mask := symbols == species).any()
    }}


def compare_forces(groups, left, right):
    by_frame = {}
    by_loading = {}
    for loading, group in groups.items():
        frames = [frame for frame in group if frame.id in left and frame.id in right]
        if not frames:
            by_loading[f'{loading:g}'] = {'frame_ids': [], 'statistics': {}}
            continue
        differences = [left[f.id].forces - right[f.id].forces for f in frames]
        for frame, vectors in zip(frames, differences, strict=True):
            by_frame[frame.id] = by_species(vectors, frame.symbols)
        by_loading[f'{loading:g}'] = {
            'frame_ids': [frame.id for frame in frames],
            'statistics': (by_frame[frames[0].id] if len(frames) == 1 else
                           by_species(np.concatenate(differences), np.concatenate([f.symbols for f in frames]))),
        }
    return {'by_frame': by_frame, 'by_loading': by_loading}


def mesh_comparison(groups, production, control):
    energies = {}
    for loading, (first, second) in groups.items():
        anchor, other = first.id, second.id
        missing = [frame_id for frame_id in (anchor, other) if frame_id not in control]
        measures = {}
        for kind in DFT_ENERGIES:
            p0, p1 = (production[f].energies[kind] for f in (anchor, other))
            record = {'production_difference_eV': fsum((p1, -p0)), 'control_difference_eV': None,
                      'production_minus_control_eV': None}
            if not missing:
                c0, c1 = (control[f].energies[kind] for f in (anchor, other))
                record.update(control_difference_eV=fsum((c1, -c0)),
                              production_minus_control_eV=fsum((p1, -p0, -c1, c0)))
            measures[kind] = record
        energies[f'{loading:g}'] = {'anchor_frame_id': anchor, 'other_frame_id': other,
                                  'missing_control_energy_frame_ids': missing, 'energies': measures}
    return {'force_movement': compare_forces(groups, production, control), 'energy_differences': energies}


def csv_bytes(columns, rows):
    buffer = StringIO(newline='')
    writer = csv.writer(buffer, lineterminator='\n')
    writer.writerow(columns)
    writer.writerows(rows)
    return buffer.getvalue().encode('utf-8')


def force_csv(frames, series, primary):
    fields = ('frame_id', 'loading', 'atom_id', 'species')
    fields += tuple(f'{label}_f{axis}_eV_A' for label, _ in primary for axis in AXES)
    rows = (
        (frame.id, frame.loading, atom_id, species,
         *(component for key in primary for component in series[key][frame.id].forces[i]))
        for frame in frames.values()
        for i, (atom_id, species) in enumerate(zip(frame.atom_ids, frame.symbols, strict=True))
    )
    return csv_bytes(fields, rows)


def energy_csv(frames, groups, series):
    def rows():
        for frame in frames.values():
            anchor = groups[frame.loading][0].id
            for (method, mesh), points in series.items():
                if frame.id not in points:
                    continue
                point = points[frame.id]
                for kind, total in point.energies.items():
                    relative = fsum((total, -points[anchor].energies[kind])) if anchor in points else None
                    yield (frame.id, frame.loading, method, mesh, kind, total, anchor, relative, point.source['sha256'])

    return csv_bytes(('frame_id', 'loading', 'method', 'mesh', 'energy_kind', 'total_eV',
                      'anchor_frame_id', 'relative_eV', 'point_sha256'), rows())


def compare(input_dir, reference, candidates, output, production_mesh, control_meshes):
    frames, groups, index_source = read_frames(input_dir)
    primary = [('gpaw', production_mesh), *((model, None) for model in POTENTIALS)]
    production = read_points(reference, f'k{production_mesh}', frames, 'gpaw', production_mesh)
    series = {primary[0]: production}
    for model in POTENTIALS:
        series[model, None] = read_points(candidates, model, frames, model)
    controls = {}
    for mesh in control_meshes:
        control = read_points(reference, f'k{mesh}', frames, 'gpaw', mesh, optional=True)
        require(bool(control), reference / f'k{mesh}', 'no matched control points at this mesh')
        series['gpaw', mesh] = control
        controls[f'k{mesh}'] = mesh_comparison(groups, production, control)
    tables = {'forces.csv': force_csv(frames, series, primary), 'energies.csv': energy_csv(frames, groups, series)}
    script = Path(__file__)
    report = {
        'schema': 'g17-thermal-comparison-v1',
        'production_mesh': production_mesh,
        'control_meshes': control_meshes,
        'definitions': {
            'force_error': 'candidate minus GPAW production force',
            'loading_force_statistics': 'pool atom samples over the listed frames; no frame weighting',
            'mesh_force_movement': 'GPAW production minus control force on matching ordered atoms',
            'relative_energy': 'total minus first index frame total at the same loading, method, mesh and energy kind',
            'missing_control_energy': 'no relative energy without the index anchor; no difference change without both frames',
            'mesh_energy_difference_change': 'production relative energy minus control relative energy for the second frame',
        },
        'comparison_source': identity(script, script.read_bytes()),
        'input_index': index_source,
        'candidate_potential_sha256': POTENTIALS,
        'frames': {f.id: dict(loading=f.loading, sample=f.sample, temperature_K=f.temperature_K,
                             composition=f.composition, source=f.source) for f in frames.values()},
        'point_sources': {
            (method if mesh is None else f'{method}-k{mesh}'): {
                frame_id: {'source': point.source, **point.metadata} for frame_id, point in points.items()
            }
            for (method, mesh), points in series.items()
        },
        'force_errors': {model: compare_forces(groups, series[model, None], production) for model in POTENTIALS},
        'electronic_mesh_comparisons': controls,
        'tables': {name: identity(output / name, data) for name, data in tables.items()},
    }
    summary = json.dumps(report, indent=2, allow_nan=False) + '\n'
    output.mkdir(parents=True, exist_ok=True)
    for name, data in tables.items():
        (output / name).write_bytes(data)
    (output / 'summary.json').write_text(summary, encoding='utf-8')


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0], epilog=__doc__.split('\n\n')[1])
    parser.add_argument('--input', type=Path, required=True, help='directory containing index.json and its frame files')
    parser.add_argument('--reference', type=Path, required=True, help='GPAW point root, e.g. dft')
    parser.add_argument('--candidates', type=Path, required=True, help='candidate point root')
    parser.add_argument('--output', type=Path, required=True, help='directory for forces.csv, energies.csv and summary.json')
    parser.add_argument('--production-mesh', type=int, default=4, help='GPAW mesh required for all six frames (default: 4)')
    parser.add_argument('--control-mesh', type=int, action='append', default=[],
                        help='optional, repeatable GPAW mesh with at least one indexed frame')
    args = parser.parse_args()
    meshes = [args.production_mesh, *args.control_mesh]
    if any(mesh <= 0 for mesh in meshes) or len(set(meshes)) != len(meshes):
        parser.error('production and control meshes must be positive and distinct')
    try:
        with np.errstate(over='raise', invalid='raise'):
            compare(args.input, args.reference, args.candidates, args.output, args.production_mesh, args.control_mesh)
    except (OSError, ValueError, OverflowError, FloatingPointError) as exc:
        parser.exit(1, f'{parser.prog}: {exc}\n')


if __name__ == '__main__':
    main()
