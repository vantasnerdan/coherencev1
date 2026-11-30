"""Compare exact frozen GPAW coupon outputs to both candidate MD force fields."""
import argparse
import json
from math import fsum
from pathlib import Path

from ase.geometry import find_mic
import numpy as np

from frames import MODELS, QUARTET, MANIFEST_SHA, manifest, read_frame, require, shared_indices, write_json
from reference_native import PAW, SCHEMA, identity, profile


def native(root, name, m, original):
    atoms, frame, source = original
    rel = Path(f'k{m}')/name/'point.json'
    p = root / rel
    value = json.loads(p.read_bytes())
    cfg = profile(name,atoms,m)
    spec = value['specification']
    sources = [identity(Path(__file__).with_name(k)) for k in ('reference_native.py','frames.py')]
    require(value['schema']==SCHEMA and (spec['case'],spec['primitive_lateral_mesh_n'])==(name,m)
            and spec['manifest_sha256']==MANIFEST_SHA and spec['frame']==source and spec['calculator']==cfg
            and spec['producer']==sources and spec['stable_source_native_ids']==frame['source_native_id'].tolist()
            and all((spec['PAW'][k]['bytes'],spec['PAW'][k]['sha256'])==v for k,v in PAW.items()),
            f'Native frame provenance differs: {rel}')
    require(np.array_equal(value['positions_A'],atoms.positions) and np.array_equal(value['masses_u'],atoms.get_masses())
            and np.array_equal(value['cell_A'],atoms.cell.array) and np.array_equal(value['pbc'],atoms.pbc)
            and value['symbols']==atoms.get_chemical_symbols(), f'Native frame geometry differs: {rel}')
    energy = float(value['energy_free_eV'])
    f = np.asarray(value['forces_eV_A'])
    require(np.isfinite(energy) and f.shape==atoms.positions.shape and np.isfinite(f).all()
            and abs(value['electron_count']-cfg['expected_electrons'])<1e-8
            and 0<=value['maximum_last_band_occupation']<=1e-6 and 0<value['scf_iterations']<=cfg['maxiter'],
            f'Native frame calculation not qualified: {rel}')
    return energy, f, {**identity(p),'file':rel.as_posix()}


def error_vectors(values):
    return dict(RMS_eV_A=float(np.sqrt(np.mean(values**2))),
                component_RMS_eV_A=np.sqrt(np.mean(values**2,axis=0)).tolist(),
                max_atom_norm_eV_A=float(np.linalg.norm(values,axis=1).max()))


def by_species(frame, vectors):
    return {label:error_vectors(vectors[select]) for z,label in ((1,'Pd'),(2,'D'))
            if np.any(select:=frame['species']==z)}


def balanced(values):
    bulk, vacancy, host, host_vacancy = values
    return fsum([vacancy,-bulk,-host_vacancy,host])


def radial(full, vacancy, forces):
    index = shared_indices(full,vacancy)
    removed = np.setdiff1d(np.arange(len(full['species'])),index)
    require(len(removed)==1 and full['species'][removed[0]]==1,'Not a single matched Pd vacancy')
    position = full['xyz_A'][removed[0]]
    dr, r = find_mic(vacancy['xyz_A']-position,full['cell_A'],full['pbc'])
    unit = dr/r[:,None]
    near = (vacancy['species']==1)&(r<3.3) | (vacancy['species']==2)&(r<2.6)
    select = np.flatnonzero(near)
    result = {}
    for label,(ff,fv) in forces.items():
        df = fv-ff[index]
        result[label] = np.sum(df[select]*unit[select],axis=1).tolist()
    return int(full['source_native_id'][removed[0]]), dict(source_native_ids=vacancy['source_native_id'][select].tolist(),
                species=vacancy['species'][select].tolist(),distance_from_removed_Pd_A=r[select].tolist(),
                outward_force_change_eV_A=result)


def build(frame_root, root, meshes, surface):
    doc = manifest(frame_root)
    cases = ('thermal-surface',) if surface else QUARTET
    original = {c:read_frame(frame_root,c,doc) for c in cases}
    frames = {c:r[1] for c,r in original.items()}
    results = {m:{c:native(root,c,m,original[c]) for c in cases} for m in meshes}
    fields = {m:{c:r[1] for c,r in results[m].items()} for m in meshes}
    models = {label:{c:f[f'{field}_force_eV_A'] for c,f in frames.items()} for label,field in MODELS.items()}
    error = {c:{str(m):{label:by_species(frames[c],v[c]-fields[m][c]) for label,v in models.items()} for m in meshes} for c in cases}
    spread = {c:by_species(frames[c],fields[meshes[1]][c]-fields[meshes[0]][c]) for c in cases}
    out = dict(schema='g17-frozen-reference-comparison-v1',mesh_sizes=list(meshes),scope='plain PBE vs stored candidate models',
               original_manifest_sha256=MANIFEST_SHA,native_sources={str(m):{c:r[2] for c,r in results[m].items()} for m in meshes},
               force_errors=error,force_mesh_spread=spread)
    if not surface:
        out.update(vacancy_readout(frames,results,fields,models,meshes))
    return out


def vacancy_readout(frames,results,fields,models,meshes):
    energies = {f'gpaw_k{m}':balanced([results[m][c][0] for c in QUARTET]) for m in meshes}
    energies.update({k:balanced([float(frames[c][f'{v}_energy_eV']) for c in QUARTET]) for k,v in MODELS.items()})
    spread = abs(energies[f'gpaw_k{meshes[1]}']-energies[f'gpaw_k{meshes[0]}'])
    all_forces = {**models,**{f'gpaw_k{m}':v for m,v in fields.items()}}
    local = {}
    for scope,a,b in (('loaded',*QUARTET[:2]),('bare_host',*QUARTET[2:])):
        vac, sample = radial(frames[a],frames[b],{k:(f[a],f[b]) for k,f in all_forces.items()})
        local[scope] = dict(removed_Pd_stable_id=vac,**sample)
    require(local['loaded']['removed_Pd_stable_id']==local['bare_host']['removed_Pd_stable_id'],'Vacancy in a different Pd cage')
    return dict(balanced_frozen_vacancy_change_eV=energies,balanced_energy_mesh_spread_eV=spread,local_vacancy_response=local)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--frames',type=Path,required=True)
    p.add_argument('--root',type=Path,required=True)
    p.add_argument('--meshes',type=int,nargs=2,default=(3,4),choices=(3,4,5))
    p.add_argument('--surface',action='store_true')
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    require(a.meshes[0]<a.meshes[1],'Use two increasing meshes')
    write_json(a.output,build(a.frames,a.root,a.meshes,a.surface))


if __name__=='__main__':
    main()
