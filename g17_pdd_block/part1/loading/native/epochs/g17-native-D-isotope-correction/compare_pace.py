"""Matched native ACE-D3 periodic witness, not a replacement for the target.

Use one real thermal state and its native velocities to decide force-law phase
and sustained force cost. Runtime/launcher are explicit operator arguments.
"""
from __future__ import annotations
import argparse
import json
import subprocess
import time
import numpy as np
from model import HERE, MASS, sites, sha256
from prepare import write_data


def prepare(name,x):
    # Exactly the same occupancy seed/size as the Zhou comparison.
    s=sites((4,4,4),3.89+.20*x,x)
    out=HERE/'evidence'/('pace-'+name);out.mkdir(exist_ok=True)
    write_data(out/'block.data',s,free_surface=False)
    np.savez_compressed(out/'sites.npz',**s)
    rel=out.relative_to(HERE)
    text=f'''units metal
atom_style atomic
boundary p p p
atom_modify map array sort 0 0.0
read_data {rel/'block.data'}
pair_style pace product
pair_coeff * * potentials/pdH_D3.yaml Pd H
mass 1 {MASS[0]:.14g}
mass 2 {MASS[1]:.14g}
neighbor 1.0 bin
neigh_modify delay 0 every 1 check yes
thermo 1000
thermo_style custom step time temp pe ke etotal press vol lx ly lz
thermo_modify flush yes lost error
fix boxrel all box/relax iso 0 vmax 0.001
min_style cg
minimize 1e-12 1e-6 2000 20000
unfix boxrel
velocity all create 300 172901 mom yes rot no dist gaussian
timestep 0.0005
fix equil all npt temp 300 300 0.05 iso 0 0 0.5
variable avol equal vol
variable atemp equal temp
variable apress equal press
fix average all ave/time 10 100 1000 v_avol v_atemp v_apress file {rel/'thermo.dat'}
run 20000
unfix equil
unfix average
write_dump all custom {rel/'thermal-frame.bin'} id type x y z fx fy fz modify sort id
write_data {rel/'thermal.data'}
fix move all nve
dump velocities all custom 8 {rel/'velocity.bin'} id vx vy vz
dump_modify velocities sort id
run 8192
write_dump all custom {rel/'final-frame.bin'} id type x y z fx fy fz modify sort id
write_data {rel/'final.data'}
'''
    (out/'in.compare').write_text(text)
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--lmp',required=True)
    p.add_argument('--mpiexec')
    p.add_argument('--ranks',type=int,default=1)
    p.add_argument('--cases',nargs='+',choices=['x063','x1'],default=['x063','x1'])
    args=p.parse_args()
    saved=HERE/'evidence/pace-selection.json'
    summary=json.loads(saved.read_text()) if saved.exists() else {'model':'ACE-D3','model_sha256':sha256(HERE/'potentials/pdH_D3.yaml'),'cases':{}}
    if summary['model_sha256']!=sha256(HERE/'potentials/pdH_D3.yaml'):
        raise ValueError('Existing comparison belongs to a different force law')
    for name in args.cases:
        x={'x063':.63,'x1':1.}[name]
        out=prepare(name,x)
        cmd=([args.mpiexec,'-launcher','fork','-n',str(args.ranks)] if args.mpiexec else [])+[args.lmp,'-in',str(out/'in.compare'),'-log',str(out/'lammps.log'),'-screen','none']
        start=time.perf_counter()
        subprocess.run(cmd,cwd=HERE,check=True)
        means=np.loadtxt(out/'thermo.dat'); means=means[len(means)//2:]
        s=np.load(out/'sites.npz')
        summary['cases'][name]={'requested_loading':x,'loading':float(np.mean(s['species']==2)/np.mean(s['species']==1)),
             'a_300K_A':float(np.mean(np.cbrt(means[:,1]))/4),
             'a_block_means_A':(np.cbrt(means[:,1])/4).tolist(),
             'T_K':float(means[:,2].mean()),'p_GPa':float(means[:,3].mean()*1e-4),
             'internal_wall_s':time.perf_counter()-start,'native_steps':28192,
             'native_ps':14.096,'atoms':int(len(s['species']))}
        (HERE/'evidence/pace-selection.json').write_text(json.dumps(summary,indent=2)+'\n')
        print(name,summary['cases'][name],flush=True)


if __name__=='__main__':
    main()
