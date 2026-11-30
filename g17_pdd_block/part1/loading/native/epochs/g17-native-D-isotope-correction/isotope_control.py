"""Native integrated isotope/reset witness; never a material-equilibrium claim."""
from __future__ import annotations
import argparse,json,os,shutil,subprocess
from pathlib import Path
import numpy as np
from model import HERE,MASS,KB,EV_A2_AMU_TO_FS2,sha256,require_native_isotopes
from bulk import native_deck
from trajectory import frames


def check(source,out,lmp,mpiexec=None,ranks=1):
    source=Path(source).resolve();out=Path(out).resolve();out.relative_to(HERE)
    if out.exists():raise FileExistsError('Preserve this genuine native control; do not replay it')
    out.mkdir(parents=True);shutil.copyfile(source,out/'block.data')
    prefix=native_deck(out,out,'eam',0.,128).split('fix boxrel',1)[0]
    # Exercise the exact permanent bulk post-coefficient mass/neighbor block
    # twice, including an actual native restart, without reusing source momenta.
    setup=prefix[prefix.index('pair_style'):prefix.index('timer timeout')]
    rel=out.relative_to(HERE)
    def portion(suffix):
        return f'''group Pd type 1
group D type 2
compute tp Pd temp
compute td D temp
compute_modify tp extra/dof 0
compute_modify td extra/dof 0
thermo 8
thermo_style custom step temp c_tp c_td pe ke
thermo_modify flush yes lost error
fix integrate all nve
dump integrated all custom 8 {rel/('velocity-'+suffix+'.bin')} id type mass vx vy vz
dump_modify integrated sort id first yes
run 64
write_data {rel/('native-'+suffix+'.data')}
write_restart {rel/'native.restart'}
'''
    text=prefix+'''reset_timestep 0
velocity all create 300 261130 mom yes rot no dist gaussian
timestep 0.0005
'''+portion('first')+f'''clear
units metal
atom_style atomic
atom_modify map array sort 0 0.0
read_restart {rel/'native.restart'}
'''+setup+portion('restart')
    (out/'in.isotope-control').write_text(text)
    env=dict(os.environ);env.pop('LD_LIBRARY_PATH',None);env.pop('PYTHONPATH',None)
    env['OPENBLAS_NUM_THREADS']='1';env['OMP_NUM_THREADS']='1'
    command=([mpiexec,'-launcher','fork','-n',str(ranks)] if mpiexec else [])+[lmp,'-in',str(out/'in.isotope-control'),'-screen','none','-log',str(out/'lammps.log')]
    with (out/'process.log').open('w') as log:
        process=subprocess.run(command,cwd=HERE,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=180)
    if process.returncode:raise RuntimeError('Native integrated isotope witness failed; preserve logs')
    exported={name:require_native_isotopes(out/name) for name in ('native-first.data','native-restart.data')}
    thermo={}
    for line in (out/'lammps.log').read_text().splitlines():
        words=line.split()
        if len(words)!=6:continue
        try:values=list(map(float,words))
        except ValueError:continue
        if values[0].is_integer():thermo[int(values[0])]=values
    rows=[];coefficient=1e-6/EV_A2_AMU_TO_FS2/KB
    for suffix in ('first','restart'):
        for h in frames(out/f'velocity-{suffix}.bin'):
            data=h['data'];types=data[:,1].astype(int);masses=data[:,2]
            if not np.allclose(masses,MASS[types-1],rtol=0,atol=1e-10):raise AssertionError('Integrated native masses changed')
            native=thermo[int(h['step'])];temperatures=[]
            for kind in (1,2):
                take=types==kind
                temperatures.append(float(coefficient*np.sum(masses[take,None]*data[take,3:6]**2)/(3*np.count_nonzero(take))))
            difference=np.abs(np.asarray(temperatures)-native[2:4])
            # LAMMPS metal constants are rounded relative to this CODATA reader.
            if np.max(difference)>.001:raise AssertionError('Integrated native/readout kinetic temperatures disagree')
            rows.append(dict(step=int(h['step']),phase=suffix,reader_raw_3N_K=temperatures,native_raw_3N_K=native[2:4],maximum_difference_K=float(difference.max())))
    result=dict(native_exit=process.returncode,geometry_source_sha256=sha256(source),
                geometry_source_interpretation='Geometry only from retained Pd-H data; momenta freshly initialized after physical D mass reset',
                input_sha256=sha256(out/'in.isotope-control'),exported_native_isotopes=exported,
                integrated_steps=128,timestep_fs=.5,temperatures=rows,
                velocity_sha256={suffix:sha256(out/f'velocity-{suffix}.bin') for suffix in ('first','restart')},
                maximum_temperature_difference_K=max(row['maximum_difference_K'] for row in rows),
                interpretation='Positive mass/coefficient/restart/kinetic consumer witness, not equilibrium or spectral evidence')
    (out/'isotope-control.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2));return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True);p.add_argument('--lmp',required=True)
    p.add_argument('--mpiexec');p.add_argument('--ranks',type=int,default=1);a=p.parse_args()
    check(a.source,a.out,a.lmp,a.mpiexec,a.ranks)
