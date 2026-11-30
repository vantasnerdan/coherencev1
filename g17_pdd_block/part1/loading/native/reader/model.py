"""Published Zhou Pd-H EAM, evaluated as Pd-D with native LAMMPS metal units.

No short-range replacement is silently added: the Part 1 force law is the cited
setfl. The later impact model must supply its separately documented splice.
"""
from __future__ import annotations

import ctypes
import hashlib
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
POTENTIAL = HERE / 'potentials/PdH_Zhou_June29_2007_2.set'
MASS = np.array([106.42, 2.01410177812])
KB = 8.617333262145e-5  # eV/K
HBAR = 0.6582119569  # eV fs
EV_A2_AMU_TO_FS2 = 0.009648533215665328


def forcefield(name):
    """The two cited complete force laws; no undocumented blend or retuning."""
    return {'eam': ('eam/alloy', POTENTIAL),
            'ace-d3': ('pace product', HERE/'potentials/pdH_D3.yaml')}[name]


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda: f.read(2**20), b''):
            h.update(chunk)
    return h.hexdigest()


def require_native_isotopes(path,D_present=True):
    """Bind material analysis to actual exported type masses, not file intent."""
    actual={};active=False
    with Path(path).open() as source:
        for line in source:
            words=line.split('#',1)[0].split()
            if not words:continue
            if not active:
                if words==['Masses']:active=True
                continue
            if not words[0].isdigit():break
            if len(words)!=2:raise ValueError('Malformed native Masses section')
            actual[int(words[0])]=float(words[1])
    required=(1,2) if D_present else (1,)
    for kind in required:
        if kind not in actual or not np.isclose(actual[kind],MASS[kind-1],rtol=0,atol=1e-10):
            raise ValueError(f'Wrong native isotope in {path}: type {kind} mass {actual.get(kind)}, expected {MASS[kind-1]} u; preserve Pd-H evidence, never rescale it into Pd-D')
    return dict(source=Path(path).name,masses_amu={str(k):v for k,v in actual.items()},
                populated_types=list(required),D_present=bool(D_present))


def sites(repeats, a, loading, seed=1729, vacancies=None):
    """fcc(001), Pd even and octahedral D odd half-grid parity; stable site IDs.

    `loading` can be scalar or a function of physical depth in Angstrom. The
    occupancy is a fixed seeded Bernoulli draw, never regenerated per frame.
    Vacancies remove Pd sites. The expected D population scales with surviving
    Pd sites, so the requested loading remains D/Pd rather than D/original-site.
    """
    repeats = np.asarray(repeats, dtype=int)
    ijk = np.indices(2 * repeats, dtype=np.int32).reshape(3, -1).T
    parity = ijk.sum(axis=1) % 2
    xyz = ijk.astype(float) * a / 2
    rng = np.random.default_rng(seed)
    probability = np.broadcast_to(loading(xyz[:, 2]) if callable(loading) else loading, len(xyz))
    if np.any((probability < 0) | (probability > 1)):
        raise ValueError('Octahedral occupancy probability is outside [0,1]')
    v = None
    if vacancies is not None:
        v = np.broadcast_to(vacancies(xyz[:, 2]) if callable(vacancies) else vacancies, len(xyz))
        if np.any((v < -1e-12) | (v > 1)):
            raise ValueError('Vacancy fraction is outside its physical range')
        v = np.maximum(v,0.)  # Transport integrator roundoff below zero only.
        probability = probability * (1-v)
    keep = (parity == 0) | (rng.random(len(xyz)) < probability)
    vacancy_mask = np.zeros(len(xyz), bool)
    if vacancies is not None:
        # A second seeded draw removes hosts without changing stable site IDs.
        vacancy_mask = (parity == 0) & (rng.random(len(xyz)) < v)
        keep &= ~vacancy_mask
    return dict(site_id=np.flatnonzero(keep).astype(np.int64) + 1,
                id=np.arange(1, np.count_nonzero(keep) + 1, dtype=np.int64),
                species=(parity[keep] + 1).astype(np.int32), site_xyz=xyz[keep],
                half_grid=ijk[keep], vacancy_site_id=np.flatnonzero(vacancy_mask) + 1,
                cell_A=np.diag(repeats * a), repeats=repeats)


def engine(xyz, species, cell, pbc=(True, True, True), logfile=None):
    from lammps import lammps
    args = ['-screen', 'none', '-log', str(logfile) if logfile else 'none']
    lmp = lammps(cmdargs=args)
    edges = np.diag(cell)
    bottom, top = (0., edges[2]) if pbc[2] else (-20., edges[2] + 20.)
    lmp.commands_string(f'''units metal
atom_style atomic
boundary {' '.join('p' if p else 'f' for p in pbc)}
atom_modify map array sort 0 0.0
region simulation block 0 {edges[0]:.15g} 0 {edges[1]:.15g} {bottom:.15g} {top:.15g} units box
create_box 2 simulation
pair_style eam/alloy
pair_coeff * * {POTENTIAL} Pd H
mass 1 {MASS[0]:.14g}
mass 2 {MASS[1]:.14g}
neighbor 1.0 bin
neigh_modify delay 0 every 1 check yes
thermo_modify lost error
''')
    xyz = np.ascontiguousarray(xyz, dtype=np.float64)
    species = np.ascontiguousarray(species, dtype=np.int32)
    ids = np.arange(1, len(species) + 1, dtype=np.int32)
    lmp.create_atoms(len(species), ids, species, xyz.ravel())
    lmp.command('run 0')
    return lmp


def gather(lmp, name):
    n = lmp.get_natoms()
    count = 1 if name in ('id', 'type') else 3
    dtype = 0 if name in ('id', 'type') else 1
    ptr = lmp.gather_atoms(name, dtype, count)
    return np.ctypeslib.as_array(ptr, shape=(n * count,)).copy().reshape((n, count) if count > 1 else n)


def scatter(lmp, name, values):
    values = np.ascontiguousarray(values, dtype=np.float64)
    lmp.scatter_atoms(name, 1, 3, values.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))


def relax(lmp, cell=False, ftol=1e-6):
    if cell:
        lmp.command('fix boxrel all box/relax iso 0.0 vmax 0.001')
    lmp.commands_string(f'''min_style cg
minimize 1e-12 {ftol:.12g} 2000 20000
''')
    if cell:
        lmp.command('unfix boxrel')
    lmp.command('run 0')


def record(lmp, species, site_id, cell_origin=(0., 0., 0.)):
    boxlo, boxhi, xy, yz, xz, periodicity, box_change = lmp.extract_box()
    return dict(xyz_A=gather(lmp, 'x'), force_eV_A=gather(lmp, 'f'),
                species=np.asarray(species), site_id=np.asarray(site_id),
                id=np.arange(1, len(species) + 1), energy_eV=np.array(lmp.get_thermo('pe')),
                cell_A=np.diag(np.asarray(boxhi)-boxlo), box_origin_A=np.asarray(boxlo),
                cell_origin_A=np.asarray(cell_origin), pbc=np.asarray(periodicity, bool),
                model_sha256=np.array(sha256(POTENTIAL)),
                model_type=np.array('Zhou-2008-eam/alloy-Pd-H-with-D-mass'))
