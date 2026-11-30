"""Native selected-potential energies/forces on immutable accepted GPAW frames.

All differences use matched composition/geometry quartets. Absolute energies
are retained but their Hamiltonian-dependent zero is never compared directly.
No pair law, local oscillator or replacement material model is fitted here.
"""
from __future__ import annotations
import argparse
from datetime import datetime,timezone
import json
from pathlib import Path
import subprocess
import numpy as np
from ase import Atoms
from ase.io import write as ase_write
from ase.calculators.lammps.coordinatetransform import Prism
from model import HERE,MASS,sha256
from trajectory import frames

ROOT=HERE.parents[1]


def requests():
    out={}
    p=ROOT/'g10_quantum_site/pdd-nearest-pair'
    zero=json.loads((p/'references/Pd_zero.json').read_text())
    g=zero['profile']['geometry'];symbols=['Pd' if z==46 else 'H' for z in g['atomic_numbers']]
    xyz=np.asarray(zero['positions_A']);cell=g['cell_A']
    out['bulk-0']=dict(xyz=xyz,cell=cell,symbols=symbols,source='g10_quantum_site/pdd-nearest-pair/references/Pd_zero.json',dft_e=zero['energy_free_eV'],dft_f=zero['forces_eV_A'])
    wells=json.loads((p/'pair-wells.json').read_text())
    for row in wells['rows']:
        u=row['u_A']
        for role in ('A','B','AB'):
            native=row[{'A':'one_A','B':'one_B','AB':'pair_AB'}[role]]
            key=f'bulk-{role}-{u:.2f}'
            out[key]=dict(xyz=native['positions_A'],cell=cell,symbols=symbols,source='g10_quantum_site/pdd-nearest-pair/pair-wells.json',
                          dft_e=native['energy_free_eV'],dft_f=native['forces_eV_A'])
    p=ROOT/'g10_quantum_site/pd-vacancy-r4-six-D-pair/native'
    for file in sorted(p.glob('*.json')):
        if file.name.startswith('m3-'):continue
        r=json.loads(file.read_text())
        if 'positions_A' not in r:continue
        label='vacancy-0' if file.name=='reference.json' else 'vacancy-'+file.stem
        out[label]=dict(xyz=r['positions_A'],cell=r['cell_A'],symbols=r['symbols'],source=str(file.relative_to(ROOT)),dft_e=r['energy_free_eV'],dft_f=r['forces_eV_A'])
    for cohort in ('occ','vac'):
        p=ROOT/f'g6_collision/runs/base-{cohort}/calculation'
        g=json.loads((p/'ground/ground.json').read_text())
        b=json.loads((p/'bo/excitation.json').read_text())
        t=json.loads((p/'trajectory/trajectory.json').read_text())
        host=b['neutral_host_reference']
        out[f'g6-{cohort}-host']=dict(xyz=host['positions_A'],cell=host['cell_A'],symbols=host['symbols'],source=str((p/'bo/excitation.json').relative_to(ROOT)),dft_e=host['energy']['free_energy_eV'],dft_f=None)
        for r in b['checkpoints']:
            checkpoint=next(c for c in t['checkpoints'] if abs(c['R_A']-r['R_A'])<1e-12)
            out[f'g6-{cohort}-{r["R_A"]:.2f}']=dict(xyz=checkpoint['positions_A'],cell=g['cell_A'],symbols=g['symbols'],source=str((p/'trajectory/trajectory.json').relative_to(ROOT)),dft_e=r['bo']['free_energy_eV'],dft_f=None)
    return out


def evaluate(lmp,force_law):
    from model import forcefield
    style,potential=forcefield(force_law)
    out=HERE/'evidence/bo-comparison'/force_law;out.mkdir(parents=True,exist_ok=True)
    req=requests();deck=[];prisms={}
    for name,r in req.items():
        atoms=Atoms(r['symbols'],positions=r['xyz'],cell=r['cell'],pbc=True)
        atoms.set_masses(np.where(atoms.numbers==46,MASS[0],MASS[1]))
        prism=Prism(atoms.cell);prisms[name]=prism
        ase_write(out/(name+'.data'),atoms,format='lammps-data',atom_style='atomic',
                  specorder=['Pd','H'],masses=True,units='metal',force_skew=True,prismobj=prism)
        rel=(out/name).relative_to(HERE)
        deck.append(f'''clear
units metal
atom_style atomic
boundary p p p
atom_modify map array sort 0 0.0
box tilt large
read_data {rel}.data
pair_style {style}
pair_coeff * * {potential.relative_to(HERE)} Pd H
mass 1 {MASS[0]:.14g}
mass 2 {MASS[1]:.14g}
neighbor 1.0 bin
thermo 1
thermo_style custom step atoms pe
run 0
print "$(pe:%.17g)" file {rel}.energy
write_dump all custom {rel}.bin id type x y z fx fy fz modify sort id
''')
    (out/'in.compare').write_text('\n'.join(deck))
    subprocess.run([lmp,'-in',str(out/'in.compare'),'-screen','none','-log',str(out/'lammps.log')],cwd=HERE,check=True)
    summary={'force_law':force_law,'model_sha256':sha256(potential),'timestamp_UTC':datetime.now(timezone.utc).isoformat(),'frames':{}}
    for name,r in req.items():
        h=next(frames(out/(name+'.bin')));data=h['data'];ids=data[:,0].astype(int)-1
        force=np.empty((len(data),3));force[ids]=data[:,5:8]
        force=prisms[name].vector_to_ase(force)
        e=float((out/(name+'.energy')).read_text())
        fp=None if r['dft_f'] is None else np.asarray(r['dft_f'])
        np.savez_compressed(out/(name+'.npz'),original_xyz_A=r['xyz'],original_cell_A=r['cell'],
                            force_eV_A=force,energy_eV=e,native_id=np.arange(1,len(data)+1),
                            original_index=np.arange(len(data)),symbols=np.array(r['symbols']),
                            model_sha256=np.array(summary['model_sha256']),source=np.array(r['source']),
                            original_to_native_rotation=prisms[name].rot_mat,
                            timestamp_UTC=np.array(summary['timestamp_UTC']))
        summary['frames'][name]=dict(energy_eV=e,dft_energy_free_eV=r['dft_e'],source=r['source'],
                                    force_RMS_difference_eV_A=float(np.sqrt(np.mean((force-fp)**2))) if fp is not None else None,
                                    force_max_difference_eV_A=float(np.max(np.linalg.norm(force-fp,axis=1))) if fp is not None else None)
    e=lambda name:summary['frames'][name]['energy_eV']
    summary['bulk_pair']=[]
    wells=json.loads((ROOT/'g10_quantum_site/pdd-nearest-pair/pair-wells.json').read_text())
    for r in wells['rows']:
        u=r['u_A'];a=e(f'bulk-A-{u:.2f}')-e('bulk-0');b=e(f'bulk-B-{u:.2f}')-e('bulk-0');ab=e(f'bulk-AB-{u:.2f}')-e('bulk-0')
        summary['bulk_pair'].append(dict(separation_A=r['separation_A'],native_total_eV=ab,native_connected_eV=ab-a-b,dft_connected_eV=r['pair_nonadditive_energy_eV']))
    summary['vacancy_pair']=[]
    r=json.loads((ROOT/'g10_quantum_site/pd-vacancy-r4-six-D-pair/pair.json').read_text())
    for row in r['rows']:
        u=row['displacement_per_D_A'];suffix=f'{round(u*100):d}'
        a=e('vacancy-m2-a-'+suffix)-e('vacancy-0');b=e('vacancy-m2-b-'+suffix)-e('vacancy-0');ab=e('vacancy-m2-ab-'+suffix)-e('vacancy-0')
        summary['vacancy_pair'].append(dict(separation_A=row['separation_A'],native_total_eV=ab,native_connected_eV=ab-a-b,dft_total_eV=row['AB_eV'],dft_connected_eV=row['connected_eV']))
    short=json.loads((ROOT/'g6_collision/curves/baseline_BO_pair.json').read_text())
    summary['G6_short_range']=[]
    for R,V in zip(short['R_A'],short['V_pair_total_eV']):
        name=f'{R:.2f}'
        value=e('g6-occ-'+name)-e('g6-vac-'+name)-e('g6-occ-host')+e('g6-vac-host')
        de=lambda tag:summary['frames'][tag]['dft_energy_free_eV']
        periodic_dft=de('g6-occ-'+name)-de('g6-vac-'+name)-de('g6-occ-host')+de('g6-vac-host')
        summary['G6_short_range'].append(dict(R_A=R,native_periodic_quartet_eV=value,
                        original_periodic_GPAW_quartet_eV=periodic_dft,
                        accepted_isolated_GPAW_quartet_eV=V,
                        comparison='Primary comparison is matched periodic geometry/neutral quartet; accepted isolated G6 curve is a separately corrected target for Part 2, not a fitted radial force here'))
    (out/'comparison.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--lmp',required=True)
    p.add_argument('--force-laws',nargs='+',choices=['eam','ace-d3'],default=['eam','ace-d3'])
    a=p.parse_args()
    for law in a.force_laws: evaluate(a.lmp,law)
