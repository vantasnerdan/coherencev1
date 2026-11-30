#!/usr/bin/env python3
"""Collapse the existing quantum figure CSVs into one self-contained JSON per figure."""
from __future__ import annotations

import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def typed(text):
    if not text:
        return None
    try:
        return int(text)
    except ValueError:
        try:
            return float(text)
        except ValueError:
            return text


def table(name):
    with (ROOT / 'figures' / name).open(newline='') as stream:
        rows = csv.reader(stream)
        return {'columns': next(rows), 'rows': [[typed(cell) for cell in row] for row in rows]}


def main():
    summary = json.loads((ROOT / 'figures' / 'summary.json').read_text())
    out = ROOT / 'plot-data'
    out.mkdir(exist_ok=True)
    payloads = {
        '01-registered-site-distribution': {
            'distribution': table('registered_site_radial_density.csv'),
            **{k: summary[k] for k in ('quantum_bead', 'quantum_centroid', 'classical', 'radial_density_definition')},
        },
        '02-spread-and-pressure': {
            'coordinate_samples': table('quantum_time.csv'), 'thermodynamic_samples': table('quantum_thermodynamics.csv'),
            **{k: summary[k] for k in ('pressure_cv_GPa', 'bead_radius_rms_A', 'bead_radius_first_10_frames_A',
              'bead_radius_last_11_frames_A', 'bead_site_rms_first_10_frames_A', 'bead_site_rms_last_11_frames_A')},
        },
        '03-D-D-probabilities': {
            'directed_nearest_distribution': table('nearest_DD_probability.csv'),
            'unordered_pair_distribution': table('all_pair_DD_probability.csv'),
            'quantum_counts_by_time_and_bead': table('quantum_bead_clusters.csv'),
            'classical_counts_by_time': table('classical_time.csv'),
            **{k: summary[k] for k in ('nearest_tail_le_2A', 'nearest_tail_lt_2A', 'all_pair_tail_le_2A',
              'shortest_quantum', 'classical_minimum_nearest_A', 'correlation')},
        },
    }
    for name, values in payloads.items():
        (out / f'{name}.json').write_text(json.dumps(values, separators=(',', ':'), ensure_ascii=False, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
