"""New exact thermal bulk/surface/vacancy configurations for matched GPAW.

Coupons inherit labelled thermal displacements from the completed native ACE
accuracy trajectory. Their complete periodic boundary conditions are evaluated
afresh by both force laws; cropped forces from a different cell are never used.
This writes geometry/force bytes only and never launches or commissions GPAW.
"""
from __future__ import annotations
import argparse
from datetime import datetime,timezone
import json
from pathlib import Path
import subprocess
import numpy as np
from model import HERE,MASS,forcefield,sha256
from ase import Atoms
from ase.io import write as ase_write
from trajectory import frames as native_frames


def geometries():
    source=HERE/'evidence/pace-x063'
    h=next(native_frames(source/'thermal-frame.bin'))
    s=np.load(source/'sites.npz');raw=h['data']
    if not np.array_equal(raw[:,0],s['id']):raise ValueError('Thermal frame lost source identity')
    full=np.diff(h['bounds_A'],axis=1).ravel();origin=h['bounds_A'][:,0]
    initial=np.diag(s['cell_A']);scale=full/initial
    ideal=s['site_xyz']*scale+origin
    images=-np.rint((raw[:,2:5]-ideal)/full).astype(np.int64)
    xyz=raw[:,2:5]+images*full-origin
    half=s['half_grid'];sp=s['species']
    bulk=np.all(half<4,axis=1)
    surface=(half[:,0]<4)&(half[:,1]<4)
    remove=(sp==1)&np.all(half==[2,2,2],axis=1)
    if remove.sum()!=1:raise ValueError('Vacancy source site is not unique')
    masks={'thermal-bulk':bulk,'thermal-vacancy':bulk&~remove,
           'thermal-surface':surface,'matched-Pd-host':bulk&(sp==1),
           'matched-Pd-vacancy-host':bulk&(sp==1)&~remove}
    cohorts={}
    for name,take in masks.items():
        pos=xyz[take].copy();cell=full/2
        shift=np.zeros(3)
        if name=='thermal-surface':
            # Free surfaces with a 40 A separation between periodic replicas.
            # This exceeds both native cutoffs, while allowing standard PW DFT.
            cell=full.copy();cell[:2]/=2;cell[2]+=40
            shift[2]=20;pos+=shift
        cohorts[name]=dict(site_xyz=pos,cell_A=np.diag(cell),species=sp[take],
                           id=np.arange(1,take.sum()+1,dtype=np.int64),
                           source_native_id=s['id'][take],source_site_id=s['site_id'][take],
                           source_periodic_image=images[take],source_box_origin_A=origin,
                           cohort_translation_A=shift,original_index=np.flatnonzero(take),
                           source_full_cell_A=np.diag(full))
    return cohorts,dict(source='evidence/pace-x063/thermal-frame.bin',
                        source_sha256=sha256(source/'thermal-frame.bin'),
                        source_site_registry_sha256=sha256(source/'sites.npz'),
                        source_native_step=h['step'],source_loading=168/256,
                        source_ensemble='300 K target NPT, final thermal state; observed last-half mean 301.2141 K',
                        source_scope='Native periodic ACE accuracy cohort, not the full-target equilibrium trajectory',
                        coordinate_identity='source_unwrapped_xyz_A=q_source[source_native_id-1]+source_periodic_image @ source_full_cell_A-source_box_origin_A+cohort_translation_A',
                        boundary_scope='New complete small-cell boundary conditions are re-evaluated; original large-cell cropped forces are not reused')


def build(lmp,read_native=False):
    out=HERE/'evidence/dft-frames';out.mkdir(exist_ok=True)
    cohorts,provenance=geometries();deck=[]
    for name,s in cohorts.items():
        atoms=Atoms(numbers=np.where(s['species']==1,46,1),positions=s['site_xyz'],
                    cell=s['cell_A'],pbc=True,masses=MASS[s['species']-1])
        ase_write(out/(name+'.data'),atoms,format='lammps-data',atom_style='atomic',
                  specorder=['Pd','H'],masses=True,units='metal')
        for law in ('eam','ace-d3'):
            style,potential=forcefield(law)
            stem=(out/(name+'-'+law)).relative_to(HERE)
            data=(out/(name+'.data')).relative_to(HERE)
            deck.append(f'''clear
units metal
atom_style atomic
boundary p p p
atom_modify map array sort 0 0.0
read_data {data}
pair_style {style}
pair_coeff * * {potential.relative_to(HERE)} Pd H
mass 1 {MASS[0]:.14g}
mass 2 {MASS[1]:.14g}
neighbor 1.0 bin
thermo 1
thermo_style custom step atoms pe
run 0
print "$(pe:%.17g)" file {stem}.energy
write_dump all custom {stem}.bin id type x y z fx fy fz modify sort id
''')
    (out/'in.frames').write_text('\n'.join(deck))
    if not read_native:
        subprocess.run([lmp,'-in',str(out/'in.frames'),'-screen','none','-log',str(out/'lammps.log')],cwd=HERE,check=True)
    prior=json.loads((out/'frames.json').read_text()) if read_native else None
    timestamp=prior['timestamp_UTC'] if prior else datetime.now(timezone.utc).isoformat()
    result=dict(provenance=provenance,timestamp_UTC=timestamp,
                models={law:{'pair_style':forcefield(law)[0],'sha256':sha256(forcefield(law)[1])} for law in ('eam','ace-d3')},
                cohorts={},chemical_reference={
                    'definition':'[E(thermal-vacancy)-E(thermal-bulk)]-[E(matched-Pd-vacancy-host)-E(matched-Pd-host)]',
                    'meaning':'D-induced change in the vacancy cost, conditioned on these exact frozen thermal Pd coordinates; all Pd/D counts and chemical energy zeros cancel',
                    'not_claimed':'Not a thermodynamic vacancy formation free energy or a relaxed segregation energy'})
    identity=('source_sha256','source_site_registry_sha256','source_native_step')
    if prior and (any(prior['provenance'][k]!=provenance[k] for k in identity) or prior['models']!=result['models']):
        raise ValueError('Saved native forces belong to another source or model')
    for name,s in cohorts.items():
        values=dict(s);energies={}
        values['source_unwrapped_xyz_A']=values.pop('site_xyz')
        values['native_id']=values.pop('id')
        for law in ('eam','ace-d3'):
            h=next(native_frames(out/(name+'-'+law+'.bin')))
            data=h['data']
            if not np.array_equal(data[:,0],s['id']):raise ValueError('Model force frame changed original ordering')
            if not np.allclose(np.diff(h['bounds_A'],axis=1).ravel(),np.diag(s['cell_A']),rtol=2e-14,atol=2e-14):
                raise ValueError('Saved native forces belong to another periodic/vacuum cell')
            delta=data[:,2:5]-s['site_xyz']
            delta-=np.diag(s['cell_A'])*np.rint(delta/np.diag(s['cell_A']))
            if np.max(np.abs(delta))>1e-11 or not np.array_equal(data[:,1],s['species']):
                raise ValueError('Saved native geometry/species do not match the exact source cut')
            if 'xyz_A' in values and not np.array_equal(values['xyz_A'],data[:,2:5]):
                raise ValueError('The two models did not consume identical coordinates')
            values['xyz_A']=data[:,2:5]
            energy=float((out/(name+'-'+law+'.energy')).read_text());energies[law]=energy
            values[law.replace('-','_')+'_force_eV_A']=data[:,5:8]
            values[law.replace('-','_')+'_energy_eV']=np.array(energy)
            values[law.replace('-','_')+'_model_sha256']=np.array(result['models'][law]['sha256'])
        values['cohort_periodic_image']=np.rint(
            (values['source_unwrapped_xyz_A']-values['xyz_A'])/np.diag(s['cell_A'])).astype(np.int64)
        gap=values['eam_force_eV_A']-values['ace_d3_force_eV_A']
        values.update(masses_u=MASS[s['species']-1],pbc=np.ones(3,dtype=bool),
                      model_timestamp_UTC=np.array(result['timestamp_UTC']),
                      source_sha256=np.array(provenance['source_sha256']))
        np.savez_compressed(out/(name+'.npz'),**values)
        result['cohorts'][name]=dict(atoms=len(s['id']),Pd=int(np.count_nonzero(s['species']==1)),
                                    D=int(np.count_nonzero(s['species']==2)),cell_A=s['cell_A'].tolist(),
                                    pbc=[True,True,True],raw_energy_eV=energies,
                                    preparation='New boundary/counterfactual vacancy on frozen thermal-coordinate source; not re-equilibrated after the cut',
                                    model_force_gap_max_eV_A=float(np.max(np.linalg.norm(gap,axis=1))),
                                    model_force_gap_rms_component_eV_A=float(np.sqrt(np.mean(gap*gap))),
                                    npz_sha256=sha256(out/(name+'.npz')))
    for law in ('eam','ace-d3'):
        e=lambda name:result['cohorts'][name]['raw_energy_eV'][law]
        result['chemical_reference'][law+'_connected_eV']=e('thermal-vacancy')-e('thermal-bulk')-e('matched-Pd-vacancy-host')+e('matched-Pd-host')
    (out/'frames.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--lmp')
    p.add_argument('--read-native',action='store_true',help='Rebuild the handoff from existing native force bytes, without force work')
    a=p.parse_args()
    if not a.lmp and not a.read_native:p.error('--lmp is required for new force evaluation')
    build(a.lmp,a.read_native)
