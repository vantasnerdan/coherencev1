"""Recover the interrupted local CPU bulk record from its verified NVE checkpoint.

Original native bytes are preserved. Only a matching, actually present restart
frame is dropped, and the full original producer clock must still be covered.
"""
from __future__ import annotations
import argparse
import json
import os
import shutil
import subprocess
import time
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from model import HERE,MASS,forcefield,sha256
from trajectory import frames
from run_block import emit_segments


def frame_at(path,step):
    for h in frames(path):
        if h['step']==step:return h
        if h['step']>step:break
    raise ValueError(f'No actual native frame at checkpoint step {step}: {path}')


def compose(original,resumed,target,checkpoint,columns,cell):
    old=frame_at(original,checkpoint);new=next(frames(resumed))
    if old['columns']!=columns or new['columns']!=columns:raise ValueError('Native schema changed across restart')
    if not np.array_equal(old['data'][:,0],new['data'][:,0]):raise ValueError('Native restart IDs changed')
    if not np.allclose(old['bounds_A'],new['bounds_A'],rtol=0,atol=1e-12):raise ValueError('Native restart periodic box changed')
    dropped=False;skip=0
    if new['step']==checkpoint:
        difference=new['data']-old['data']
        if columns[1]=='type':
            if not np.array_equal(old['data'][:,1],new['data'][:,1]):raise ValueError('Native restart species changed')
            delta=difference[:,2:5];delta-=cell*np.rint(delta/cell)
            if np.max(np.abs(delta))>1e-11:raise ValueError('Native restart positions differ')
        elif np.max(np.abs(difference[:,1:]))>1e-11:
            raise ValueError('Native restart velocities differ')
        skip=new['byte_end'];dropped=True
    elif new['step']!=checkpoint+(8 if columns[1]=='vx' else 100):
        raise ValueError('First resumed native frame has a gap/overlap')
    with target.open('wb') as dest,original.open('rb') as source:
        remaining=old['byte_end']
        while remaining:
            chunk=source.read(min(8*1024**2,remaining))
            if not chunk:raise EOFError('Original native prefix shortened')
            dest.write(chunk);remaining-=len(chunk)
        with resumed.open('rb') as source:
            source.seek(skip);shutil.copyfileobj(source,dest,8*1024**2)
    return dict(original_sha256=sha256(original),resumed_sha256=sha256(resumed),
                combined_sha256=sha256(target),checkpoint_step=checkpoint,
                actual_matching_duplicate_dropped=dropped,original_prefix_end_byte=old['byte_end'])


def recover(directory,lmp,mpiexec,ranks):
    out=Path(directory).resolve();m=json.loads((out/'metadata.json').read_text())
    if m.get('gpu'):raise ValueError('This recovery is for the existing CPU writer, not untested GPU restarts')
    if (out/'native-recovery.json').exists():raise FileExistsError('Do not replay a native recovery')
    style,potential=forcefield(m['force_law'])
    if sha256(potential)!=m['model_sha256']:raise ValueError('Published force bytes changed')
    thermal_time=(out/'thermal.restart').stat().st_mtime_ns
    candidates=[p for p in out.glob('preparation-*.restart') if p.stat().st_mtime_ns>thermal_time]
    if not candidates:raise ValueError('No verified post-thermal NVE checkpoint; do not stitch incompatible frames')
    source=max(candidates,key=lambda p:p.stat().st_mtime_ns)
    checkpoint=out/'interrupted-source.restart';shutil.copyfile(source,checkpoint)
    original={name:out/name for name in ('velocity.bin','classical-position-force.bin','production-means.dat')}
    rel=out.relative_to(HERE)
    deck=f'''units metal
atom_style atomic
atom_modify map array sort 0 0.0
read_restart {checkpoint.relative_to(HERE)}
variable restored equal $(step)
print "${{restored}}" file {rel/'restored-step.txt'}
write_dump all custom {rel/'restored-state.bin'} id type mass x y z vx vy vz modify sort id
pair_style {style}
pair_coeff * * {potential.relative_to(HERE)} Pd H
mass 1 {MASS[0]:.14g}
mass 2 {MASS[1]:.14g}
neighbor 1.0 bin
neigh_modify delay 0 every 1 check yes
timestep {m['dt_ps']}
timer timeout 00:40:00 every 100
thermo 100
thermo_style custom step time atoms temp pe ke etotal press lx ly lz
thermo_modify lost error flush yes
fix dynamics all nve
variable t equal temp
variable p equal press
variable e equal pe
variable k equal ke
fix production_average all ave/time 1 100 100 v_t v_p v_e v_k file {rel/'production-resumed-means.dat'}
dump velocity all custom 8 {rel/'velocity-resumed.bin'} id vx vy vz
dump_modify velocity sort id first yes
dump coordinates all custom 100 {rel/'coordinates-resumed.bin'} id type x y z fx fy fz
dump_modify coordinates sort id first yes
run {m['native_last_step']} upto
write_dump all custom {rel/'final-frame.bin'} id type x y z fx fy fz modify sort id
write_data {rel/'final.data'}
write_restart {rel/'final.restart'}
'''
    (out/'in.recovery').write_text(deck)
    env=dict(os.environ);env.pop('PYTHONPATH',None);env.pop('LD_LIBRARY_PATH',None)
    env['OPENBLAS_NUM_THREADS']='1';env['OMP_NUM_THREADS']='1'
    original_input=(out/'in.bulk').read_text()
    if 'fix dynamics all nve\n' not in original_input or 'unfix thermal\n' not in original_input:
        raise ValueError('The source checkpoint phase is not the declared stateless NVE integrator')
    inspection=deck.split('timer timeout',1)[0]+'quit 0\n'
    (out/'in.inspect-restart').write_text(inspection)
    subprocess.run([mpiexec,'-launcher','fork','-n',str(ranks),lmp,'-in',str(out/'in.inspect-restart'),'-screen','none','-log',str(out/'inspection.log')],cwd=HERE,env=env,check=True)
    step=int((out/'restored-step.txt').read_text());state=next(frames(out/'restored-state.bin'))
    sites=np.load(out/'sites.npz');cell=np.diff(state['bounds_A'],axis=1).ravel()
    if not np.array_equal(state['data'][:,0],sites['id']) or not np.array_equal(state['data'][:,1],sites['species']):raise ValueError('Restored identity changed')
    if not np.allclose(state['data'][:,2],MASS[sites['species']-1],rtol=0,atol=1e-11):raise ValueError('Restored nuclear masses changed')
    oldp=frame_at(original['classical-position-force.bin'],step);oldv=frame_at(original['velocity.bin'],step)
    if not np.array_equal(state['bounds_A'],oldp['bounds_A']) or not np.array_equal(state['bounds_A'],oldv['bounds_A']):raise ValueError('Checkpoint periodic cell differs from the earlier NVE frame')
    delta=state['data'][:,3:6]-oldp['data'][:,2:5];delta-=cell*np.rint(delta/cell)
    if np.max(np.abs(delta))>1e-11 or not np.allclose(state['data'][:,6:9],oldv['data'][:,1:4],rtol=0,atol=1e-11):raise ValueError('Checkpoint is not the earlier physical state')
    for name,path in list(original.items()):
        archived=out/(path.stem+'-interrupted'+path.suffix)
        if archived.exists():raise FileExistsError('Interrupted native evidence already archived')
        path.rename(archived);original[name]=archived
    command=[mpiexec,'-launcher','fork','-n',str(ranks),lmp,'-in',str(out/'in.recovery'),'-screen','none','-log',str(out/'recovery.log')]
    started=time.monotonic()
    with (out/'recovery-process.log').open('w') as log:
        process=subprocess.Popen(command,cwd=HERE,env=env,stdout=log,stderr=subprocess.STDOUT)
        try:code=process.wait(timeout=2700)
        except subprocess.TimeoutExpired:
            process.terminate();process.wait(timeout=30);raise
    if code:raise RuntimeError(f'Native recovery exited {code}; all source bytes preserved')
    bindings={}
    bindings['velocity']=compose(original['velocity.bin'],out/'velocity-resumed.bin',out/'velocity.bin',step,['id','vx','vy','vz'],cell)
    bindings['positions']=compose(original['classical-position-force.bin'],out/'coordinates-resumed.bin',out/'classical-position-force.bin',step,['id','type','x','y','z','fx','fy','fz'],cell)
    before=np.loadtxt(original['production-means.dat'],ndmin=2);after=np.loadtxt(out/'production-resumed-means.dat',ndmin=2)
    joined=np.vstack((before[before[:,0]<=step],after[after[:,0]>step]))
    np.savetxt(out/'production-means.dat',joined,header='Composed exact-step native means; step temperature_K pressure_bar PE_eV KE_eV')
    recovery=dict(cause='Initial tool wrapper imposed3600s timeout on the authorized sub2h case',checkpoint_source=source.name,
                  checkpoint_sha256=sha256(checkpoint),restored_step=step,model_sha256=m['model_sha256'],
                  identities_positions_velocities_masses_verified=True,bindings=bindings,native_final_exit=code,
                  integrator_state='Stateless NVE at a completed step; source NPT fix removed; positions/velocities/box/IDs/masses verified before integration',
                  original_native_input_sha256=sha256(out/'in.bulk'),
                  internal_additional_wall_s=time.monotonic()-started,original_supervisor_timeout_s=3600)
    (out/'native-recovery.json').write_text(json.dumps(recovery,indent=2)+'\n')
    means=np.loadtxt(out/'thermal-means.dat',ndmin=2);late=means[len(means)//2:];n=m['repeats'][0]
    record=dict(native_exit=code,completed=False,recovery=recovery,ranks=ranks,threads_per_rank=1,
                a_last_half_A=float(np.mean(np.cbrt(late[:,3]))/n),T_last_half_K=float(late[:,1].mean()),
                p_last_half_GPa=float(late[:,2].mean()*1e-4),a_block_means_A=(np.cbrt(means[:,3])/n).tolist(),
                scope='Original full physical clock, continued from matching native state; not an equilibrium inference')
    (out/'native-run.json').write_text(json.dumps(record,indent=2)+'\n')
    record['stream']=emit_segments(out/'velocity.bin',out/'sites.npz',m,out,count=m['expected_segments'],n=m['segment_frames'],native_process=process)
    from observables import native
    record['spatial']=native(out/'classical-position-force.bin',out/'spectral-sites.npz',out/'spatial')
    record['completed']=True
    (out/'native-run.json').write_text(json.dumps(record,indent=2)+'\n')
    print(json.dumps(record,indent=2));return record


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--run',type=Path,required=True)
    p.add_argument('--lmp',required=True);p.add_argument('--mpiexec',required=True);p.add_argument('--ranks',type=int,default=6)
    a=p.parse_args();recover(a.run,a.lmp,a.mpiexec,a.ranks)
