#!/usr/bin/env python3
"""Read only the original x063 ACE position stream; no force calls or continuation.

python scripts/diffusion_readout.py --source-root PART1 --output OUTPUT_DIRECTORY
"""
import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np


def main(root, output):
    sys.path.insert(0, str(root))
    from trajectory import frames
    p = root / 'evidence/gpu-returns/x063-ace-d3/classical-position-force.bin'
    source_sha = hashlib.sha256(p.read_bytes()).hexdigest()
    expected = '3bdf567c11c6ca12553066e9a8f1b818217edad6bb50a64ac32c04359f1c5378'
    if source_sha != expected:
        raise ValueError('Not the archived x063 ACE classical position stream')
    xyz, steps, cells, types, ids = [], [], [], None, None
    for h in frames(p):
        columns = h['columns']
        data = h['data']
        order = np.argsort(data[:, columns.index('id')])
        these_ids = data[order, columns.index('id')].astype(int)
        these_types = data[order, columns.index('type')].astype(int)
        if ids is None:
            ids, types = these_ids, these_types
        if not np.array_equal(ids, these_ids) or not np.array_equal(types, these_types):
            raise ValueError('Changed atom cohort')
        xyz.append(data[order][:, [columns.index(c) for c in ['x', 'y', 'z']]])
        steps.append(h['step'])
        cells.append(np.diff(h['bounds_A'], axis=1).ravel())
    xyz, steps, cells = np.asarray(xyz), np.asarray(steps), np.asarray(cells)
    if not np.all(np.diff(steps) == 100) or not np.allclose(cells, cells[0], rtol=0, atol=1e-10):
        raise ValueError('NVE cell or saved stride changed')
    delta = np.diff(xyz, axis=0)
    delta -= cells[0] * np.rint(delta / cells[0])
    unwrapped = np.concatenate([xyz[:1], xyz[:1] + np.cumsum(delta, axis=0)], axis=0)
    host_com = unwrapped[:, types == 1].mean(axis=1)
    d = unwrapped[:, types == 2] - host_com[:, None, :]
    origin_rows, lag_rows = [], []
    lag_values = {}
    for lag in range(1, len(steps) // 2 + 1):
        displacement = d[lag:] - d[:-lag]
        per_origin = np.mean(np.sum(displacement * displacement, axis=2), axis=1)
        lag_values[lag] = per_origin
        mid = len(per_origin) // 2
        tau = lag * 0.05
        for i, value in enumerate(per_origin):
            origin_rows.append([tau, steps[i] * 0.0005, len(per_origin), float(value)])
        lag_rows.append([tau, len(per_origin), float(per_origin.mean()), float(per_origin.min()),
                         float(per_origin.max()), float(per_origin[:mid].mean()),
                         float(per_origin[mid:].mean())])
    fields = ['lag_ps', 'origin_count', 'MSD_A2', 'origin_min_A2', 'origin_max_A2',
              'early_origin_half_MSD_A2', 'late_origin_half_MSD_A2']
    output.mkdir(parents=True, exist_ok=True)
    for name, header, rows in [('lag_msd.csv', fields, lag_rows),
                                ('origin_msd.csv', ['lag_ps', 'origin_time_ps', 'origin_count', 'MSD_A2'], origin_rows)]:
        with (output / name).open('w', newline='') as f:
            w = csv.writer(f); w.writerow(header); w.writerows(rows)
    fits = []
    lag_rows = np.asarray(lag_rows)
    for lo, hi in [(0.25, 1.0), (0.5, 1.5), (1.0, 2.0)]:
        selection = (lag_rows[:, 0] >= lo - 1e-12) & (lag_rows[:, 0] <= hi + 1e-12)
        x = lag_rows[selection, 0]
        for column, scope in [(2, 'all origins'), (5, 'early origin half'), (6, 'late origin half')]:
            y = lag_rows[selection, column]
            slope, intercept = np.polyfit(x, y, 1)
            predicted = slope * x + intercept
            r2 = 1 - float(np.sum((y - predicted)**2) / np.sum((y - y.mean())**2))
            fits.append({'lag_min_ps': lo, 'lag_max_ps': hi, 'scope': scope,
                         'slope_A2_ps': float(slope), 'intercept_A2': float(intercept),
                         'apparent_D_m2_s': float(slope / 6 * 1e-8), 'R2': r2,
                         'interpretation': 'finite-record descriptive fit; correlated origins, no independent-error estimate'})
    times = steps * 0.0005
    result = {'source': p.relative_to(root).as_posix(), 'source_sha256': source_sha,
              'source_bytes': p.stat().st_size, 'asset_id': 812399715,
              'frames': len(steps), 'first_step': int(steps[0]), 'last_step': int(steps[-1]),
              'first_time_ps': float(times[0]), 'last_time_ps': float(times[-1]),
              'saved_stride_ps': 0.05, 'native_production_ps': 4.096,
              'N_Pd': int(np.sum(types == 1)), 'N_D': int(np.sum(types == 2)),
              'cell_lengths_A': cells[0].tolist(),
              'maximum_saved_interval_component_displacement_A': float(np.max(np.abs(delta))),
              'host_COM_displacement_A': (host_com[-1] - host_com[0]).tolist(),
              'definition': 'All-ID consecutive minimum-image unwrap in fixed NVE cell; subtract instantaneous unwrapped Pd COM; mean squared D displacement over every valid origin.',
              'origin_dependence': 'Early/late origin halves overlap in physical time and are descriptive variation, not independent confidence intervals.',
              'fits': fits}
    (output / 'diffusion_readout.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-root', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    main(args.source_root.resolve(), args.output.resolve())
