#!/usr/bin/env python3
"""Make the column figures from the two original J2r draft-return archives.

Usage: python make_figures.py COLUMN_RETURN.tar.gz LAGGED_RETURN.tar.gz
Outputs are CSV/JSON, not plots. Only compact members are loaded; the 28 GB
cube and the atomistic trajectory are not needed to reproduce these figures.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import tarfile

import numpy as np

COLUMN_SHA = 'd293a25c2588ae5daefa045ab6f9407d43f25bf6f6ee10757075a6550b38f716'
LAG_SHA = '96861018f9ab0abfcd0ca1973d20edc7702a94de10e191e72050fbab45665ebc'
MANIFEST_SHA = 'bd1757657b0a00d091a0072d40a6413b4ac9b516443275d333f0ca8bdf131eee'
ROOT = Path(__file__).resolve().parent


def file_sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def dump_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False, ensure_ascii=False) + '\n')


def dump_csv(path, header, rows):
    with path.open('w', newline='') as stream:
        out = csv.writer(stream, lineterminator='\n')
        out.writerow(header)
        out.writerows(rows)


def read_archive(path, wanted, expected_sha):
    if file_sha(path) != expected_sha:
        raise ValueError(f'Wrong input archive: {path.name}')
    selected = {}
    with tarfile.open(path, 'r|gz') as archive:
        for member in archive:
            parts = Path(member.name).parts
            name = '/'.join(parts[1:])
            if member.isfile() and wanted(name):
                if name in selected:
                    raise ValueError(f'Duplicate archive member: {name}')
                stream = archive.extractfile(member)
                if stream is None:
                    raise ValueError(f'Missing bytes for {member.name}')
                selected[name] = stream.read()
    return selected


def width(e, p, i):
    left = np.flatnonzero(p[:i] < p[i] / 2)
    right = np.flatnonzero(p[i + 1:] < p[i] / 2)
    if not len(left) or not len(right):
        return None
    j, k = int(left[-1]), int(right[0] + i + 1)
    return float(np.interp(p[i] / 2, p[k - 1:k + 1][::-1], e[k - 1:k + 1][::-1])
                 - np.interp(p[i] / 2, p[j:j + 2], e[j:j + 2]))


def main(column, lag):
    a = 'final-attempt/'
    keys = {a + name for name in ('column-result.json', 'spectrum.npz', 'spectrum.axial.npy',
            'spectral-metadata.json', 'spatial/nearest-tail.csv', 'spatial/spatial-summary.json',
            'spatial/spatial-reduced.npz', 'reduction/reduction.json')}
    keys.update({'newest-generation/manifest.json', 'newest-generation/DONE.json'})
    col = read_archive(column, lambda n: n in keys or
                       (n.startswith(a + 'window-') and n.endswith('/kinetic.dat')), COLUMN_SHA)
    diff = read_archive(lag, lambda n: n.endswith(('.csv', '.json')), LAG_SHA)
    if hashlib.sha256(col['newest-generation/manifest.json']).hexdigest() != MANIFEST_SHA:
        raise ValueError('Wrong run generation')
    spectral = np.load(io.BytesIO(col[a + 'spectrum.npz']), allow_pickle=False)
    info = json.loads(spectral['summary'].item())
    meta = json.loads(col[a + 'spectral-metadata.json'])
    status = json.loads(col[a + 'column-result.json'])
    reduction = json.loads(col[a + 'reduction/reduction.json'])
    assert reduction['first_steps'] == list(range(8, 200704, 4096))
    figure = ROOT / 'figures'
    figure.mkdir(exist_ok=True)
    energy = spectral['energy_meV']; pd, d = spectral['dos']
    norm = spectral['dos'] / (spectral['dos'].sum(axis=1)[:, None] * energy[1])
    dump_csv(figure / '01-velocity-dos.csv', ['energy_meV', 'Pd_power_amu_A2_per_ps2_per_meV',
             'D_power_amu_A2_per_ps2_per_meV', 'Pd_unit_area_per_meV', 'D_unit_area_per_meV'],
             zip(energy, pd, d, *norm))

    # Path ID zero is [100] Gamma to X as defined by the bundled native spectra.py.
    mask = spectral['path_id'] == 0
    q = spectral['path_q_rlu'][mask]; path = spectral['path_power'][mask]
    ref = [r for r in json.loads(spectral['reference_rows'].item())
           if r['dataset'] == 'Rowe1974' and r['direction'] == 'Gamma-X']
    band = energy <= 100
    dump_json(figure / '02-gamma-x.json', dict(energy_meV=energy[band].tolist(), q_h_rlu=q[:, 0].tolist(),
              q_lattice_spacing_A=info['registered_lattice_A_xyz'][0], species=['Pd', 'D'],
              components_at_nonzero_q=['longitudinal', 'transverse_1', 'transverse_2'],
              components_at_q_zero=['x', 'y', 'z'], power_unit='amu A^2 ps^-2 meV^-1',
              positive_power_order='q,species,energy,component', power=path[:, :, band].tolist(),
              neutron_markers=[{k: float(r[k]) if k != 'branch' else r[k] for k in
                  ('q_h', 'energy_meV', 'denergy_meV', 'temperature_K', 'loading', 'branch')} for r in ref],
              neutron_scope='Rowe PdD0.63 at 150 K on this direction; energy markers only, different loading and T'))

    # The D counts are actual time-origin occupancies from the 0.5-ps pair
    # denominator (200 origins). The profile chart is the prescribed initial one.
    src = ROOT / 'native' / 'evidence' / 'profile-source.json'
    chart = json.loads(src.read_bytes()); layer = chart['layers']
    rows = list(csv.DictReader(io.StringIO(diff['lagged-displacement.csv'].decode())))
    lag_info = json.loads(diff['lagged-displacement-summary.json'])
    pop = [r for r in rows if r['origin_block'] == 'all' and r['axis'] == 'x' and
           float(r['lag_ps']) == .5 and r['depth_bin_A'] != 'all depths']
    dump_json(figure / '03-column-depth.json', dict(initial_imposed_profile=[
        {'top_nm': x[0] * 1e9, 'bottom_nm': x[1] * 1e9, 'D_per_Pd': x[3] / x[6]}
        for x in layer if x[0] * 1e9 < meta['depth_A'] / 10 and x[6] > 0],
        mean_D_count_by_depth=[{'subset': r['subset'], 'depth_relative_to_Pd_surface_bin_A': r['depth_bin_A'],
                               'mean_D_atoms_per_time_origin': int(r['pairs']) / 200} for r in pop],
        local_diffusion=[{'subset': r['subset'], 'depth_bin_A': r['depth_bin_A'],
                          'D_cm2_per_s': r['all_origins']['D_3d_cm2_s'],
                          'D_axis_xyz_cm2_per_s': r['all_origins']['D_axis_cm2_s'],
                          'min_atom_origin_pairs': r['all_origins']['min_pairs']}
                         for r in lag_info['slopes'] if r['depth_bin_A'] != 'all depths' and r['all_origins'] is not None],
        note='Initial imposed concentration and actual time-origin D counts have different denominators. The latter are counts, not D/Pd or a depth-resolved spectrum.'))

    fit = [r for r in lag_info['slopes'] if r['depth_bin_A'] == 'all depths']
    temp_K = 299.; d0 = 1.7e-3; ea_eV = .206; kb = 8.617333262145e-5
    dump_json(figure / '04-tracer-diffusion.json', dict(
        sample_lag_data=[{'subset': r['subset'], 'lag_ps': float(r['lag_ps']), 'axis': r['axis'],
            'atom_origin_pairs': int(r['pairs']), 'mean_displacement_A': float(r['mean_dr_A']),
            'centered_MSD_A2': float(r['centered_dr2_A2'])} for r in rows
            if r['origin_block'] == 'all' and r['depth_bin_A'] == 'all depths'],
        simulations=fit, fit_lags_ps=lag_info['fit_lags_ps'],
        experimental_reference=dict(temperature_K=temp_K, D0_cm2_per_s=d0, activation_energy_eV=ea_eV,
            D_at_temperature_cm2_per_s=d0 * np.exp(-ea_eV / (kb * temp_K)), sample_D_atomic_percent=[.2, .6],
            method='Gorsky effect, polycrystalline Pd, Völkl et al. (1971)',
            url='http://znaturforsch.com/aa/v26a/26a0922.pdf'),
        block_scope='Three origin blocks support the 30 ps endpoint; lag intervals can cross block boundaries.'))

    e = spectral['axial_energy_meV']; p = spectral['axial_power'][0]; kz = spectral['axial_kz_rlu']
    polar = dict(); keep = e <= 2.5
    for qi, k in enumerate(kz):
        near = np.flatnonzero((e > 0) & (e < 1.2)); i = near[np.argmax(p[near, qi, 2])]
        polar[str(k)] = dict(peak_z_energy_meV=float(e[i]), z_FWHM_apparent_meV=width(e, p[:, qi, 2], i))
    dump_json(figure / '05-axial-mode.json', dict(energy_meV=e[keep].tolist(), kz_rlu=kz.tolist(),
        kz_A_inverse=(2 * np.pi * kz / info['registered_lattice_A_xyz'][2]).tolist(),
        power_unit='amu A^2 ps^-2 meV^-1', order='energy,kz,velocity_xyz',
        Pd_power=p[keep].tolist(), peaks=polar, Hann_tone_FWHM_meV=float(1.44 * e[1])))

    per_window = []
    kin = [(name, data) for name, data in sorted(col.items()) if name.endswith('/kinetic.dat')]
    for window, (_, data) in enumerate(kin):
        raw = np.loadtxt(io.BytesIO(data), ndmin=2)
        take = raw[(raw[:, 0] > 4096 * window) & (raw[:, 0] <= 4096 * (window + 1))]
        if len(take) != 512 or not np.array_equal(take[:, 0], np.arange(8, 4097, 8) + 4096 * window):
            raise ValueError(f'Kinetic sampling clock differs in window {window}')
        per_window.append((window + 1, take[0, 0] * .0005, take[-1, 0] * .0005, *take[:, [1, 2, 5]].mean(axis=0)))
    assert len(per_window) == 49
    dump_csv(figure / '06-temperature-time.csv', ['window', 'first_time_ps', 'last_time_ps',
             'Pd_kinetic_temperature_3N_K', 'D_kinetic_temperature_3N_K', 'native_global_temperature_K'], per_window)

    spatial = json.loads(col[a + 'spatial/spatial-summary.json']); tails = list(csv.DictReader(io.StringIO(col[a + 'spatial/nearest-tail.csv'].decode())))
    saved = np.asarray([int(r['frame']) for r in tails])
    if not np.array_equal(saved, np.arange(0, 200001, 1000)):
        raise ValueError('Unexpected D-coordinate clock')
    means = np.asarray([float(r['site_MSD_A2']) for r in tails])
    dump_json(figure / '07-deuterium-trails.json', dict(
        dt_ps=meta['dt_ps'], coordinate_stride_steps=meta['spatial_stride_steps'], native_steps=saved.tolist(),
        poster_steps=[0, 50000, 100000, 150000, 200000], coordinate_periodic_xyz=meta['pbc'],
        front_Pd_surface_reference_z_A=meta['physical_top_A'], initial_production_Pd_back_z_A=meta['physical_back_A'],
        lateral_periodic_box_A=[meta['cell_A'][0][0], meta['cell_A'][1][1]],
        D_atoms=meta['D_atoms'], registration='Depth = z minus fixed initial production Pd surface.',
        D_coordinate_index='source/selected-objects.json', D_coordinate_object_kind='D-coordinate',
        nearest_distance_and_site_displacement=dict(
            order=['min_nearest_A', '1st_percentile_nearest_A', 'median_nearest_A',
                   'directed_observations_below_2A', 'site_reference_MSD_A2'],
            rows=[[float(r['minimum_A']), float(r['q01_A']), float(r['median_A']),
                   int(r['below_2A']), float(r['site_MSD_A2'])] for r in tails])))
    dump_json(ROOT / 'paper-numbers.json', dict(column=dict(atoms=meta['atoms'], D_atoms=meta['D_atoms'],
        initial_depth_nm=meta['depth_A'] / 10, registered_occupied_span_nm=meta['physical_occupied_span_A'] / 10,
        aperture_depth_nm=info['aperture_depth_A'] / 10, lattice_A_xyz=info['registered_lattice_A_xyz'],
        global_D_Pd=meta['loading'], clock=status['physical_clock_ps'], averaged_species_temperature_K=status['kinetic_raw_3N_K']),
        SED=dict(q_count=info['q_count'], q_spacing_A_inverse=info['q_spacing_Ainv'], n_windows=info['segments'],
            atom_counts_in_aperture=info['used_atoms_by_species'], e_bin_meV=info['energy_bin_meV'],
            Hann_FWHM_meV=info['tone_power_fwhm_meV'], long_e_bin_meV=float(e[1]),
            Pd_DOS_peak_meV=float(energy[np.argmax(pd)]), D_DOS_peak_meV=float(energy[np.argmax(d)])),
        sampled_positions=dict(frames=spatial['coordinate_frames'], directed_exposures=spatial['finite_nearest_observations'],
            nearest_min_A=min(float(r['minimum_A']) for r in tails), below_2A=sum(int(r['below_2A']) for r in tails),
            site_MSD_slope_A2_ps=float(np.polyfit(saved * .0005, means, 1)[0])),
        source_sha256={name: hashlib.sha256(data).hexdigest() for name, data in {**col, **diff}.items()},
        imposed_profile_sha256=file_sha(src)))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('column_return', type=Path); p.add_argument('lagged_return', type=Path)
    a = p.parse_args(); main(a.column_return, a.lagged_return)
