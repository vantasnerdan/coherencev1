#!/usr/bin/env python3
"""Write one self-contained plotting JSON per published loading/vacancy figure.

The CSVs under data/ are retained as provenance and for independent reuse. The
SED figure keeps each observed q and energy; axis/coordinate fields are stored
once per row block rather than copied for every power value.
"""
from __future__ import annotations

import csv
import json
from itertools import groupby
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data'


def value(text):
    if not text or text == 'null':
        return None
    try:
        return int(text)
    except ValueError:
        pass
    try:
        if text.lower() not in {'inf', '+inf', '-inf', 'nan', 'infinity', '-infinity'}:
            return float(text)
    except ValueError:
        pass
    return text


def table(path, accept=lambda row: True):
    with path.open(newline='') as stream:
        reader = csv.reader(stream)
        columns = next(reader)
        rows = [[value(cell) for cell in row] for row in reader if accept(row)]
    return {'columns': columns, 'rows': rows}


def cohort(path):
    case, _, law = path.stem.partition('-')
    return {'case': case, 'force_law': law}


def spectra(path, focus=False):
    group = cohort(path)
    with path.open(newline='') as stream:
        reader = csv.reader(stream)
        cols = next(reader)
        q_rows, energies = [], None
        for key, rows in groupby(reader, lambda r: tuple(r[:11])):
            if focus and (key[0] != 'Gamma-X [100]' or key[10] != 'D'):
                continue
            if group['case'] == 'x0' and key[10] == 'D':
                continue  # The native power array has a reserved, unpopulated D channel.
            take = [(float(r[11]), tuple(map(float, r[12:16]))) for r in rows
                    if not focus or 20 <= float(r[11]) <= 75]
            energy = [r[0] for r in take]
            if energies is None:
                energies = energy
            elif energies != energy:
                raise ValueError(f'Energy grid changes within {path.name}')
            q_rows.append([*[value(c) for c in key], [r[1] for r in take]])
    return {**group, 'q_columns': cols[:11] + ['power_by_energy'],
            'power_columns': cols[12:16], 'power_unit': 'amu Angstrom^2 ps^-2 meV^-1',
            'energy_meV': energies, 'q_rows': q_rows}


def series(name, only=None, accept=lambda _: True):
    tables = []
    for path in sorted((DATA / name).glob('*.csv')):
        group = cohort(path)
        if only is not None and group['case'] not in only:
            continue
        if name == 'dos' and group['case'] == 'x0':
            tables.append({**group, **table(path, lambda r: r[0] == 'Pd' and accept(r))})
        else:
            tables.append({**group, **table(path, accept)})
    return tables


def main():
    out = ROOT / 'figures'
    out.mkdir(exist_ok=True)
    cases = table(DATA / 'case_summary.csv')
    x063 = {'x063'}
    measured = table(DATA / 'measured_neutron_x063.csv')
    atlas = [spectra(path) for path in sorted((DATA / 'sed').glob('*.csv'))]
    summaries = {'columns': cases['columns'], 'rows': [r for r in cases['rows'] if r[0] == 'x063']}
    nearest = series('nearest')
    payloads = {
        '01-lattice-expansion': {'simulated': cases, 'measured_context': table(DATA / 'measured_lattice_context.csv')},
        '02-sed-atlas': {'simulated': atlas, 'measured_x063_neutron_markers': measured},
        '03-velocity-dos': {'simulated': series('dos')},
        '04-nearest-distances': {'simulated': nearest, 'strict_counts_and_exposures': cases},
        '05-x063-force-laws': {
            'D_Gamma_X': [spectra(path, True) for path in sorted((DATA / 'sed').glob('x063-*.csv'))],
            'velocity_DOS': series('dos', x063, lambda r: float(r[1]) <= 110),
            'nearest_D': [r for r in nearest if r['case'] == 'x063'],
            'summary': summaries, 'measured_neutron_markers': measured},
        '06-balanced-vacancy': {'balanced_deletion': table(DATA / 'vacancy_balanced.csv'),
            'radial_force_response': table(DATA / 'vacancy_local_force_response.csv'),
            'raw_same_method_energies': table(DATA / 'vacancy_absolute_energies.csv')},
    }
    for name, data in payloads.items():
        (out / f'{name}.json').write_text(json.dumps(data, separators=(',', ':'), ensure_ascii=False, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
