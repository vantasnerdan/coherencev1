#!/usr/bin/env python3
"""Fit x063 ACE-D3 lag displacement from the original and continuation returns.

python read_transport.py ORIGINAL_POSITIONS.bin CONTINUATION_RETURN.tar.gz OUTPUT
No MD or force evaluation. Requires Python 3.11+ and NumPy.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import tarfile
from tempfile import TemporaryDirectory

import numpy as np

from trajectory import frames

ORIGINAL = '3bdf567c11c6ca12553066e9a8f1b818217edad6bb50a64ac32c04359f1c5378'
RETURN = 'fcb9f42616f212638f093ac73210da103ecc5557e8bb5e76aeccfe17a95f2f83'
PREFIX = 'g17-x063-ace-diffusion-continuation-return/'
CONTINUATION = 'continuation-positions.bin'
ENTRY = 'entry-position.bin'
ENDPOINT = 'endpoint-position.bin'
STEP = 'endpoint-step.txt'
LOG = 'lammps.log'
DECK = 'in.x063-ace-diffusion'
DUMP_STEPS = np.arange(0, 80101, 100)
WRAPPED = ['id', 'type', 'x', 'y', 'z', 'fx', 'fy', 'fz']
UNWRAPPED = ['id', 'type', 'xu', 'yu', 'zu']


def digest(path):
    with path.open('rb') as source:
        return hashlib.file_digest(source, 'sha256').hexdigest()


def extracts(source, directory):
    selected = {CONTINUATION, ENTRY, ENDPOINT, STEP, LOG, DECK, 'SHA256SUMS'}
    paths = {}
    with tarfile.open(source, 'r|gz') as archive:
        for member in archive:
            name = member.name.removeprefix(PREFIX)
            if name not in selected or member.name != PREFIX + name:
                continue
            if not member.isfile() or name in paths:
                raise ValueError(f'Unexpected returned member type or repeat: {name}')
            stream = archive.extractfile(member)
            if stream is None:
                raise ValueError(f'Missing returned bytes for {name}')
            path = directory / name
            with path.open('wb') as out:
                shutil.copyfileobj(stream, out, 1 << 20)
            paths[name] = path
    sums = {x.split()[1]: x.split()[0] for x in paths.pop('SHA256SUMS').read_text().splitlines() if x.strip()}
    if set(paths) != selected - {'SHA256SUMS'}:
        raise ValueError('A required returned member is missing')
    for name, path in paths.items():
        if digest(path) != sums[name]:
            raise ValueError(f'Returned member digest differs: {name}')
    return paths, {name: sums[name] for name in paths}


def load_join(original, paths):
    expected_ids = np.arange(1, 6521)
    cell = None
    cohort = None
    host = None
    guests = None
    d = np.empty((len(DUMP_STEPS), 2520, 3))
    host_com = np.empty((len(DUMP_STEPS), 3))
    max_inc = dict(original_wrapped_A=0., continuation_unwrapped_A=0.)

    def position(frame, step, columns):
        nonlocal cell, cohort, host, guests
        rows = frame['data']
        if frame['step'] != step or frame['columns'] != columns or not np.array_equal(rows[:, 0], expected_ids):
            raise ValueError(f'Wrong step, dump layout, or sorted native ids near step {step}')
        if np.any(frame['boundary']) or np.any(frame['tilt_A']):
            raise ValueError('Expected a fixed orthogonal triply periodic cell')
        if cell is None:
            cell = frame['bounds_A']
            cohort = rows[:, 1].copy()
            host, guests = cohort == 1, cohort == 2
            if host.sum() != 4000 or guests.sum() != 2520:
                raise ValueError('Incorrect original Pd/D cohort')
        assert cohort is not None
        if not np.array_equal(rows[:, 1], cohort) or not np.allclose(frame['bounds_A'], cell, rtol=0, atol=1e-10):
            raise ValueError('Cell or indexed cohort changed')
        if not np.isfinite(rows[:, 2:5]).all():
            raise ValueError('Nonfinite native coordinates')
        return rows[:, 2:5].copy()

    def save(i, xyz):
        host_com[i] = xyz[host].mean(axis=0)
        d[i] = xyz[guests] - host_com[i]

    def snapshot(name, step):
        f = list(frames(paths[name]))
        if len(f) != 1:
            raise ValueError(f'{name}: expected one native witness frame')
        return position(f[0], step, UNWRAPPED)

    g = frames(original)
    wrapped = position(next(g), 0, WRAPPED)
    assert cell is not None and host is not None and guests is not None
    unwrapped = wrapped.copy()
    box = np.diff(cell, axis=1).ravel()
    save(0, unwrapped)
    for i, step in enumerate(DUMP_STEPS[1:82], start=1):
        xyz = position(next(g), step, WRAPPED)
        dx = xyz - wrapped
        dx -= box * np.rint(dx / box)
        max_inc['original_wrapped_A'] = max(max_inc['original_wrapped_A'], float(np.max(np.abs(dx))))
        unwrapped += dx
        save(i, unwrapped)
        wrapped = xyz
    if next(g, None) is not None or int(paths[STEP].read_text()) != 80192:
        raise ValueError('Unexpected original frame count or attained endpoint')
    entry = snapshot(ENTRY, 8192)
    offset = box * np.rint((unwrapped - entry) / box)
    max_inc['last_original_to_restart_A'] = float(np.max(np.abs(entry + offset - unwrapped)))
    previous = entry
    g = frames(paths[CONTINUATION])
    for i, step in enumerate(DUMP_STEPS[82:], start=82):
        xyz = position(next(g), step, UNWRAPPED)
        gap = float(np.max(np.abs(xyz - previous)))
        if i == 82:
            max_inc['restart_to_first_continuation_A'] = gap
        max_inc['continuation_unwrapped_A'] = max(max_inc['continuation_unwrapped_A'], gap)
        save(i, xyz + offset)
        previous = xyz
    if next(g, None) is not None:
        raise ValueError('Unexpected continuation frame count')
    endpoint = snapshot(ENDPOINT, 80192)
    max_inc['last_sample_to_endpoint_A'] = float(np.max(np.abs(endpoint - previous)))
    if max(max_inc.values()) >= box.min() / 2:
        raise ValueError('Periodic branch join or frame continuity is unresolved')
    return d, {'row_counts': {'original': 82, 'continuation': 720, 'total': len(DUMP_STEPS)},
        'native_grid_steps': [0, 80100, 100], 'coordinate_interval_ps': .05, 'last_coordinate_sample_ps': 40.05,
        'attained_step': 80192, 'attained_time_ps': 40.096, 'restart_step': 8192,
        'excluded_off_grid_steps': [8192, 80192], 'cell_A': box.tolist(), 'Pd_count': int(host.sum()),
        'D_count': int(guests.sum()), 'max_abs_cartesian_increments_A': max_inc,
        'Pd_COM_drift_xyz_A': (host_com[-1] - host_com[0]).tolist()}


def read_msd(d):
    windows = {'all': (0, len(d) - 1), 'early': (0, 400), 'late': (400, 800)}
    out = {key: [] for key in windows}
    lags = np.arange(1, 301) * .05
    for k, t in enumerate(lags, start=1):
        dx = d[k:] - d[:-k]
        origin = np.einsum('tni,tni->ti', dx, dx) / d.shape[1]
        for key, (start, stop) in windows.items():
            g = origin[start:stop + 1 - k]
            mean = g.mean(axis=0)
            out[key].append([float(t), len(g), *map(float, mean), float(mean.sum())])
    fit_rows = []
    for segment, rows in out.items():
        raw = np.asarray(rows)
        for lo, hi in ((2, 5), (5, 10), (10, 15)):
            choose = (lags >= lo - 1e-12) & (lags <= hi + 1e-12)
            selected = raw[choose]
            slopes, intercepts = np.polyfit(selected[:, 0], selected[:, 2:], 1)
            fit_rows.append({'segment': segment, 'fit_lag_ps': [lo, hi], 'origin_count_at_hi': int(selected[-1, 1]),
                'MSD_slope_xyz_A2_per_ps': slopes[:3].tolist(), 'MSD_slope_3d_A2_per_ps': float(slopes[3]),
                'intercept_3d_A2': float(intercepts[3]),
                'trace_slope_over_six_cm2_per_s': float(slopes[3] * 1e-4 / 6)})
    return out, fit_rows, {k: [a * .05, b * .05] for k, (a, b) in windows.items()}


def thermo(path):
    rows = []
    for line in path.read_text().splitlines():
        cols = line.split()
        if len(cols) == 11 and cols[0].isdigit() and cols[2] == '6520':
            rows.append([int(cols[0]), *map(float, cols[1:2] + cols[3:4] + cols[6:7])])
    if not rows or rows[0][0] != 8192 or rows[-1][0] != 80192:
        raise ValueError('Native log does not span the returned continuation')
    values = np.asarray(rows)
    return {'rows': len(rows), 'first_step': rows[0][0], 'last_step': rows[-1][0],
        'sampled_total_T_mean_K': float(values[:, 2].mean()),
        'sampled_total_T_minmax_K': [float(values[:, 2].min()), float(values[:, 2].max())],
        'sampled_total_E_span_eV_in_printed_precision': float(np.ptp(values[:, 3]))}


def main(original, archive, output):
    if digest(original) != ORIGINAL or digest(archive) != RETURN:
        raise ValueError('Inputs differ from the archived native returns')
    with TemporaryDirectory() as scratch:
        paths, sums = extracts(archive, Path(scratch))
        d, grid = load_join(original, paths)
        temperature = thermo(paths[LOG])
    series, fits, windows = read_msd(d)
    output.mkdir(exist_ok=True, parents=True)
    columns = ['lag_ps', 'time_origins', 'MSD_x_A2', 'MSD_y_A2', 'MSD_z_A2', 'MSD_3d_A2']
    report = {'original_asset': '812399715', 'original_positions_sha256': ORIGINAL,
        'continuation_asset': '812622581', 'continuation_archive_sha256': RETURN, 'continuation_member_sha256': sums,
        'trajectory': grid, 'thermo_continuation': temperature, 'same_segment_endpoint_window_ps': windows,
        'estimator': 'D displacement after removing the instantaneous equal-mass Pd COM; both endpoints within each specified time segment',
        'slope_scope': 'free-intercept fits at all stored lags within the named window; slope/6 is descriptive until lag and origin stability are established',
        'correlation': 'Atoms and overlapping time origins are not independent observations; early/late contrasts are descriptive.', 'fits': fits}
    (output / 'readout.json').write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
    (output / 'figure-transport.json').write_text(json.dumps({'columns': columns, 'series': series,
        'fits': fits, 'time_segments_ps': windows, 'scope': report['correlation']}, separators=(',', ':'), allow_nan=False) + '\n')
    with (output / 'lag-msd.csv').open('w', newline='') as stream:
        writer = csv.writer(stream, lineterminator='\n'); writer.writerow(['segment', *columns])
        writer.writerows([group, *row] for group in series for row in series[group])
    print(json.dumps({'trajectory': grid, 'thermo_continuation': temperature, 'fits': fits}, indent=2))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('original', type=Path); p.add_argument('archive', type=Path); p.add_argument('output', type=Path)
    a = p.parse_args(); main(a.original, a.archive, a.output)
