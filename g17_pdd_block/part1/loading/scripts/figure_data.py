#!/usr/bin/env python3
"""Extract plot tables from twelve immutable periodic returns; never run MD/DFT.

Usage: python scripts/figure_data.py --source-root PART1 --output TABLE_DIRECTORY
Requires NumPy. Source paths in output provenance are relative to PART1.
"""
import argparse
import csv
import hashlib
import json
import tarfile
from pathlib import Path

import numpy as np

PATH_NAMES = ['Gamma-X [100]', 'X-U (K image)', 'Gamma-K [110]',
              'Gamma-L [111]', 'Gamma-X [001]']


def identity(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda: f.read(1024 * 1024), b''):
            h.update(b)
    return {'sha256': h.hexdigest(), 'bytes': path.stat().st_size}


def write_csv(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', newline='') as f:
        w = csv.writer(f)
        w.writerow(fields)
        w.writerows(rows)


def extract(root, output):
    output.mkdir(parents=True, exist_ok=True)
    origins, dependencies, summary = {}, {}, []

    def source(p):
        name = p.relative_to(root).as_posix()
        if name not in origins:
            origins[name] = identity(p)
        return name

    def table(name, fields, rows, inputs):
        write_csv(output / name, fields, rows)
        dependencies[name] = [source(p) for p in inputs]

    paths = [root / 'evidence/gpu-returns/x063-ace-d3',
             root / 'evidence/bulk/x1/n10-seed261128/ace-d3']
    for folder in ['ace-controls-and-Pd', 'deep-ACE', 'zhou-D-corrected', 'zhou-D-B']:
        paths.extend(p.parent for p in (root / 'evidence/gpu-returns' / folder).rglob('material-result.json'))
    if len(paths) != 12:
        raise ValueError(f'Expected twelve periodic returns, found {len(paths)}')
    for p in sorted(paths):
        meta = json.loads((p / 'metadata.json').read_text())
        result = json.loads((p / 'material-result.json').read_text())
        case = meta['case'].removeprefix('bulk-').split('-' + meta['force_law'])[0]
        law = meta['force_law']
        label = case + '-' + law
        inputs = [p / n for n in ['metadata.json', 'material-result.json', 'spectrum.npz',
                                  'material.summary.json', 'native-run.json', 'return-manifest.json',
                                  'spatial/spatial-summary.json', 'spatial/nearest-tail.csv',
                                  'spatial/spatial-reduced.npz', 'thermal.data', 'final.data', 'sites.npz']]
        for item in inputs:
            source(item)
        with np.load(p / 'spectrum.npz', allow_pickle=False) as compact:
            z = {key: compact[key] for key in ['energy_meV', 'dos', 'path_id', 'path_t',
                 'path_q_index', 'path_q_rlu', 'path_q_folded_rlu', 'path_q_miss_rlu', 'path_power']}
        energy = z['energy_meV']
        species = ['Pd', 'D'][:len(z['dos'])]
        sed_rows = []
        for i, path_id in enumerate(z['path_id']):
            q = z['path_q_rlu'][i]
            for s, species_name in enumerate(species):
                for j in np.flatnonzero(energy <= 110):
                    channels = z['path_power'][i, s, j].astype(float)
                    sed_rows.append([PATH_NAMES[int(path_id)], float(z['path_t'][i]),
                                     int(z['path_q_index'][i]), *q.tolist(),
                                     *z['path_q_folded_rlu'][i].tolist(), float(z['path_q_miss_rlu'][i]),
                                     species_name, float(energy[j]), *channels.tolist(), float(channels.sum())])
        table(f'sed/{label}.csv', ['path', 'path_fraction', 'q_index', 'q_h_rlu', 'q_k_rlu', 'q_l_rlu',
              'folded_h_rlu', 'folded_k_rlu', 'folded_l_rlu', 'path_miss_rlu', 'species', 'energy_meV',
              'channel_1_mass_v2_per_meV', 'channel_2_mass_v2_per_meV', 'channel_3_mass_v2_per_meV',
              'sum_mass_v2_per_meV'], sed_rows, [p / 'spectrum.npz', p / 'material.summary.json'])
        de = float(energy[1] - energy[0])
        dos_rows = []
        for s, species_name in enumerate(species):
            norm = float(z['dos'][s].sum() * de)
            for j, e in enumerate(energy):
                v = float(z['dos'][s, j])
                dos_rows.append([species_name, float(e), v, v / norm if norm > 0 else None])
        table(f'dos/{label}.csv', ['species', 'energy_meV', 'mass_v2_per_meV', 'unit_area_per_meV'],
              dos_rows, [p / 'spectrum.npz'])
        spatial = json.loads((p / 'spatial/spatial-summary.json').read_text())
        tail = list(csv.DictReader((p / 'spatial/nearest-tail.csv').open()))
        n = int(result['D_atoms'])
        closest = min([float(t['minimum_A']) for t in tail if t.get('minimum_A')] or [float('inf')])
        closest = closest if np.isfinite(closest) else None
        below2 = sum(int(t.get('below_2A', 0)) for t in tail) if n else None
        exposure = int(spatial['nearest_histogram_exposure'])
        sdata = np.load(p / 'spatial/spatial-reduced.npz', allow_pickle=False)
        if n:
            counts = sdata['nearest_counts']
            edges = sdata['nearest_edges_A']
            rows = [[float(edges[i]), float(edges[i + 1]), int(v), exposure,
                     float(v) / exposure, float(v) / exposure / float(edges[i + 1] - edges[i])]
                    for i, v in enumerate(counts)]
            table(f'nearest/{label}.csv', ['lo_A', 'hi_A', 'directed_count', 'D_atom_frame_exposure',
                  'probability_mass', 'probability_density_per_A'], rows,
                  [p / 'spatial/spatial-reduced.npz', p / 'spatial/spatial-summary.json'])
        gamma = dos_peak = None
        if n:
            i = int(np.flatnonzero(np.linalg.norm(z['path_q_rlu'], axis=1) < 1e-12)[0])
            power = z['path_power'][i, 1].sum(axis=-1)
            band = np.flatnonzero((energy >= 25) & (energy <= 110))
            gamma = float(energy[band[np.argmax(power[band])]])
            dos_peak = float(energy[np.argmax(z['dos'][1])])
        summary.append([case, law, meta['repeats'][0], result['Pd_atoms'], n,
                        result['loading'], meta.get('vacancy_fraction', 0),
                        result['a_last_half_NPT_A'], result['NPT_mean_temperature_K'],
                        result['NPT_mean_pressure_GPa'], result['cell_A'][0][0] / meta['repeats'][0],
                        result['kinetic']['global_COM_corrected_K']['mean'],
                        result['kinetic']['Pd_raw_3N_K']['mean'],
                        result['kinetic'].get('D_raw_3N_K', {}).get('mean') if n else None,
                        gamma, dos_peak, closest, below2, exposure, spatial['coordinate_frames'],
                        spatial.get('site_referenced_MSD_A2'), spatial.get('centered_coordinate_rms_A'),
                        source(p / 'material-result.json'), source(p / 'spectrum.npz'),
                        source(p / 'spatial/nearest-tail.csv')])
        for sub, filename in [('thermal', 'thermal-means.dat'), ('native', 'in.bulk'), ('native', 'lammps.log')]:
            source(p / filename)
    table('case_summary.csv', ['case', 'force_law', 'conventional_cell_repeats', 'N_Pd', 'N_D', 'D_per_Pd',
          'initial_vacancy_fraction', 'a_last_half_NPT_A', 'NPT_mean_T_K', 'NPT_mean_p_GPa', 'a_NVE_cell_A',
          'NVE_COM_corrected_T_K', 'Pd_raw_3N_T_K', 'D_raw_3N_T_K', 'D_Gamma_optic_max_bin_meV',
          'D_DOS_max_bin_meV', 'sampled_minimum_D_nearest_A', 'directed_count_strict_below_2A',
          'D_atom_frame_exposure', 'coordinate_frames', 'D_site_MSD_A2', 'D_centered_rms_A',
          'material_source', 'spectrum_source', 'nearest_source'], summary,
          [root / s for s in origins if any(s.endswith(n) for n in ['material-result.json', 'spectrum.npz',
                                                                    'nearest-tail.csv', 'spatial-summary.json'])])
    for case in ['x0', 'deep', 'near', 'x063', 'x063_vac001', 'x1']:
        pair = [row for row in summary if row[0] == case]
        if len(pair) != 2:
            raise ValueError(f'Missing matched force-law pair: {case}')
        cohort = []
        for row in pair:
            matched = next(p for p in paths if json.loads((p / 'metadata.json').read_text())['case'] == f'bulk-{case}-{row[1]}-n{row[2]}')
            cohort.append(identity(matched / 'sites.npz'))
        if cohort[0] != cohort[1]:
            raise ValueError(f'Initial site bytes differ between force laws: {case}')
    measured = root / 'reference/neutron_pdd063.csv'
    rows = list(csv.DictReader(measured.open()))
    rows = [r for r in rows if r['source_kind'] == 'measured']
    table('measured_neutron_x063.csv', list(rows[0]), [[r[k] for k in rows[0]] for r in rows],
          [measured, root / 'reference/sources.json'])
    materials = json.loads((root / 'reference/materials.json').read_text())
    lattice = []
    for item in materials['lattice_A']:
        if item['material'] == 'PdH':
            continue
        lattice.append([item['source'], item['material'], item.get('x'),
                        json.dumps(item.get('x_interval', item.get('x_open_interval'))),
                        item.get('a_A'), item.get('temperature_K'), item.get('d_ln_a_dx'),
                        item['status'], item.get('condition', '')])
    table('measured_lattice_context.csv', ['source', 'material', 'x', 'x_interval', 'a_A', 'temperature_K',
          'd_ln_a_dx', 'meaning', 'condition'], lattice, [root / 'reference/materials.json'])
    frozen = root / 'evidence/gpu-returns/g17-frozen-pdd-gpaw-reference-original.tar.gz'
    source(frozen)
    with tarfile.open(frozen) as t:
        base = 'g17-frozen-pdd-reference/'
        comp = json.load(t.extractfile(base + 'comparison.json'))
        fm = json.load(t.extractfile(base + 'frames/frames.json'))
        def frozen_source(member):
            data = t.extractfile(base + member).read()
            name = frozen.relative_to(root).as_posix() + ':' + base + member
            origins[name] = {'sha256': hashlib.sha256(data).hexdigest(), 'bytes': len(data),
                             'asset_id': 806087459}
            return name
        comp_source = frozen_source('comparison.json')
        fields = ['method', 'balanced_frozen_D_induced_deletion_eV']
        write_csv(output / 'vacancy_balanced.csv', fields, comp['balanced_frozen_vacancy_change_eV'].items())
        dependencies['vacancy_balanced.csv'] = [comp_source, source(frozen)]
        force_rows = []
        for cohort, c in comp['local_vacancy_response'].items():
            for method, values in c['outward_force_change_eV_A'].items():
                for i, value in enumerate(values):
                    force_rows.append([cohort, method, c['source_native_ids'][i],
                                       'Pd' if c['species'][i] == 1 else 'D',
                                       c['distance_from_removed_Pd_A'][i], value])
        write_csv(output / 'vacancy_local_force_response.csv',
                  ['cohort', 'method', 'stable_native_id', 'species', 'distance_from_deleted_Pd_A',
                   'outward_force_change_eV_A'], force_rows)
        dependencies['vacancy_local_force_response.csv'] = [comp_source]
        raw_rows = []
        for mesh in [3, 4]:
            for frame in ['thermal-bulk', 'thermal-vacancy', 'matched-Pd-host', 'matched-Pd-vacancy-host']:
                member = f'native/k{mesh}/{frame}/point.json'
                point = json.load(t.extractfile(base + member))
                raw_rows.append([f'gpaw_k{mesh}', frame, point['energy_free_eV'],
                                 point['energy_extrapolated_eV'], frozen_source(member)])
        for frame, info in fm['cohorts'].items():
            if frame == 'thermal-surface':
                continue
            for method, value in info['raw_energy_eV'].items():
                raw_rows.append([method, frame, value, None, frozen_source('frames/frames.json')])
        write_csv(output / 'vacancy_absolute_energies.csv',
                  ['method', 'frame', 'force_consistent_energy_eV', 'smearing_extrapolated_energy_eV', 'source'], raw_rows)
        dependencies['vacancy_absolute_energies.csv'] = list(dict.fromkeys(row[-1] for row in raw_rows))
    payload = {'format': 'g17-loading-figure-provenance-v1', 'sources': origins, 'tables': dependencies,
               'semantics': {'nearest': '[lo,hi); directed D atom-frame counts, correlated in time; x0 absent',
                             'SED': 'mass-weighted velocity power in u(Angstrom/ps)^2/meV; Gamma xyz, elsewhere L/T1/T2',
                             'DOS': 'full q-integrated classical velocity proxy, not neutron intensity',
                             'temperature': 'summary measured NVE COM-corrected total; no rescaling to 300 K',
                             'vacancy': 'frozen matched quartet; same deleted Pd ID 128; not relaxed free energy'}}
    (output / 'provenance.json').write_text(json.dumps(payload, indent=2) + '\n')
    print(json.dumps({'cases': len(paths), 'tables': len(dependencies), 'sources': len(origins)}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-root', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    extract(args.source_root.resolve(), args.output.resolve())
