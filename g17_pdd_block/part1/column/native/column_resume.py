"""Native full-column continuation with checkpoint-scheduled Langevin windows.

Every execution (including uninterrupted runs) starts a fresh native process at
4096-step production boundaries and reinitializes the bath with seed(window).
This does NOT claim restoration of standard fix langevin's continuous RNG.
Durable groups may contain k windows; only DONE generations are visible.
"""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import threading
import time
import uuid
import numpy as np
from model import HERE,MASS,forcefield,sha256
from trajectory import frames,spectral_reference
from column_state import Accumulator,Generations,json_bytes,write_json

WINDOW=4096
SAMPLES=512
STRIDE=8
DT=.0005


def bath_seed(window):
    return 261129+104729*window


def common(source,m,gpu,restart):
    style,potential=forcefield('eam')
    boundary='p p p' if m['pbc'][2] else 'p p m'
    read=f'read_restart "{source}"' if restart else f'boundary {boundary}\nread_data "{source}"'
    return f'''units metal
atom_style atomic
atom_modify map array sort 0 0.0
{read}
pair_style {style}
pair_coeff * * "{potential}" Pd H
mass 1 {MASS[0]:.14g}
mass 2 {MASS[1]:.14g}
neighbor {0.5 if gpu else 1.0} bin
neigh_modify delay 0 every 1 check yes
group Pd type 1
group D type 2
compute pd_top Pd reduce min z
compute pd_back Pd reduce max z
compute raw_Pd_temperature Pd temp
compute raw_D_temperature D temp
compute_modify raw_Pd_temperature extra/dof 0
compute_modify raw_D_temperature extra/dof 0
thermo 100
thermo_style custom step time atoms temp pe ke etotal press pxx pyy pzz vol
thermo_modify lost error flush yes
timestep {DT}
'''


NPT='fix equil all npt temp 300 300 0.05 x 0 0 0.5 y 0 0 0.5 couple xy\n'


def preparation_deck(source,m,gpu,start,stop,directory):
    text=common(source,m,gpu,restart=start>0)
    if start==0:
        if not m['pbc'][2]:text+=f'change_box all z final -200 {m["cell_A"][2][2]+200:.12g} boundary p p m units box\n'
        text+='min_style cg\nmin_modify dmax 0.05 norm max\nminimize 1e-9 1e-4 1000 10000\nreset_timestep 0\nvelocity all create 300 261128 mom yes rot no dist gaussian\n'
    text+=NPT+f'run {stop-start}\nwrite_restart "{directory}/native.restart"\n'
    text+=f'print "$(step:%.0f) $(atoms:%.0f)" file "{directory}/native-clock.txt" screen no\n'
    return text


def production_deck(source,m,gpu,window,total,directory,pipe,sample_ids):
    start=window*WINDOW;end=start+WINDOW
    text=common(source,m,gpu,restart=True)
    if window==0:
        # Consume the same NPT restart identity, then end preparation explicitly.
        text+=NPT+'unfix equil\nreset_timestep 0\nrun 0\n'
        text+=f'variable physical_top equal $(c_pd_top:%.16g)\nvariable physical_back equal $(c_pd_back:%.16g)\nvariable guard_back equal ${{physical_back}}-150\n'
        text+=f'print "${{physical_top}} ${{physical_back}} ${{guard_back}}" file "{directory}/production-bounds.txt"\n'
        text+=f'write_data "{directory}/thermal.data"\nwrite_dump all custom "{directory}/production-reference.bin" id type x y z fx fy fz modify sort id\n'
        if m['pbc'][2]:
            text+='group bath type 1\n'
        else:
            text+='''region back block INF INF INF INF ${guard_back} INF units box
variable left equal xlo+30
region xlow block INF ${left} INF INF INF INF units box
variable right equal xhi-30
region xhigh block ${right} INF INF INF INF INF units box
variable lower equal ylo+30
region ylow block INF INF INF ${lower} INF INF units box
variable upper equal yhi-30
region yhigh block INF INF ${upper} INF INF INF units box
region outer union 5 back xlow xhigh ylow yhigh
group bath region outer
'''
            text+=f'write_dump bath custom "{directory}/damped-ids.txt" id modify sort id\n'
        text+=f'write_dump all custom "{directory}/velocity-zero.bin" id vx vy vz modify sort id\n'
    text+=f'''fix motion all nve
fix absorb bath langevin 300 300 0.2 {bath_seed(window)} zero yes
dump velocities all custom 8 "{pipe}" id vx vy vz
dump_modify velocities sort id first no delay {start+8}
dump configurations D custom 1000 "{directory}/D.bin" id x y z
dump_modify configurations sort id first {'yes' if window==0 else 'no'} delay {0 if window==0 else start+1}
variable next_full_witness equal "ternary(step<190000,(floor(step/10000)+1)*10000,{total*WINDOW+1})"
dump forces all custom 10000 "{directory}/force.bin" id type x y z fx fy fz
dump_modify forces sort id first no delay {start+1} every v_next_full_witness
variable native_temperature equal temp
variable count_Pd equal count(Pd)
variable count_D equal count(D)
fix kinetic_samples all ave/time 1 1 8 c_raw_Pd_temperature c_raw_D_temperature v_count_Pd v_count_D v_native_temperature file "{directory}/kinetic.dat"
'''
    if window==0:
        text+=f'''variable witness_step equal "ternary(step<32,step+8,1000000000)"
dump witness all custom 8 "{directory}/velocity-witness.bin" id vx vy vz
dump_modify witness sort id first no delay 8 every v_witness_step
'''
    text+=f'run {WINDOW}\nwrite_restart "{directory}/native.restart"\n'
    text+=f'group isotope_witness id {" ".join(map(str,sample_ids))}\nwrite_dump isotope_witness custom "{directory}/masses.bin" id type mass modify sort id\n'
    text+=f'print "$(step:%.0f) $(atoms:%.0f)" file "{directory}/native-clock.txt" screen no\n'
    if window+1==total:
        text+=f'write_dump all custom "{directory}/final-frame.bin" id type x y z fx fy fz modify sort id\nwrite_data "{directory}/final.data"\n'
    return text


def dump_cursor(path,columns,steps,ids=None):
    observed=[]
    if Path(path).exists():
        for h in frames(path):
            if h['columns']!=columns:raise ValueError(f'Wrong native output schema: {path}')
            if ids is not None and not np.array_equal(h['data'][:,0],ids):raise ValueError('Native output ID order changed')
            observed.append(int(h['step']))
    if observed!=list(steps):raise ValueError(f'Native output clock differs at {path}: {observed}')
    return {'first':observed[0] if observed else None,'last':observed[-1] if observed else None,'count':len(observed),'steps':observed}


def execute(directory,text,lmp,gpu,deadline,ids=None,first_step=None):
    directory=Path(directory);directory.mkdir(parents=True)
    (directory/'in.native').write_text(text)
    env=dict(os.environ);env['OMP_NUM_THREADS']='1';env['OPENBLAS_NUM_THREADS']='1'
    if not gpu:env.pop('PYTHONPATH',None);env.pop('LD_LIBRARY_PATH',None)
    flags=['-k','on','g','1','-sf','kk','-pk','kokkos','neigh','half','newton','on'] if gpu else []
    pipe=directory/'velocity.pipe.bin';keeper=None
    if ids is not None:os.mkfifo(pipe);keeper=os.open(pipe,os.O_RDWR|os.O_NONBLOCK)
    with (directory/'process.log').open('w') as log:
        p=subprocess.Popen([str(lmp),*flags,'-in',str(directory/'in.native'),'-screen','none','-log',str(directory/'lammps.log')],stdout=log,stderr=subprocess.STDOUT,env=env)
        timer=threading.Timer(max(.01,deadline-time.monotonic()),p.terminate);timer.start()
        if keeper is not None:
            def close_keeper():p.wait();os.close(keeper)
            threading.Thread(target=close_keeper,daemon=True).start()
        try:
            count=0;bounds=None
            if ids is not None:
                v=np.lib.format.open_memmap(directory/'velocity.npy',mode='w+',dtype=np.float32,shape=(SAMPLES,len(ids),3))
                for h in frames(pipe):
                    if h['columns']!=['id','vx','vy','vz'] or not np.array_equal(h['data'][:,0],ids):raise ValueError('Native velocity cohort/schema differs')
                    if count>=SAMPLES or h['step']!=first_step+count*STRIDE:raise ValueError('Repeated/missing global native velocity step')
                    if not np.isfinite(h['data'][:,1:]).all():raise ValueError('Nonfinite native velocity')
                    if bounds is None:bounds=dict(h,data=None)
                    elif not np.allclose(h['bounds_A'][:2],bounds['bounds_A'][:2],rtol=0,atol=1e-10):raise ValueError('Production periodic box changed')
                    v[count]=h['data'][:,1:];count+=1
                v.flush();del v
                if count!=SAMPLES:raise ValueError('Incomplete native spectral window')
            code=p.wait(timeout=max(1,deadline-time.monotonic()))
            if code:raise RuntimeError(f'Native process failed ({code}); retain {directory}')
            return bounds
        finally:
            timer.cancel()
            if p.poll() is None:p.terminate();p.wait(timeout=30)
            if pipe.exists():pipe.unlink()


def retire_native_temporaries(attempt,current):
    """Only local restart temporaries superseded by a verified generation."""
    for old in Path(attempt).glob('*/native.restart'):
        if old!=current:
            with (Path(attempt)/'retired-temporaries.jsonl').open('a') as audit:
                audit.write(json.dumps({'path':str(old.relative_to(attempt)),'size':old.stat().st_size,
                                        'reason':'superseded after verified commit; Native logs/cursors retained'})+'\n')
            old.unlink()


def run(out,lmp,*,checkpoint_root=None,commit_every=1,gpu=False,segments=49,thermal_ps=50.,
        wall_seconds=6900,stop_after_preparation=False,remote_verifier=None,require_remote=False,
        _witness=False,_prep_chunk=WINDOW,_fault_window=None,_keep_velocity=False):
    out=Path(out).resolve();lmp=Path(lmp).resolve();deadline=time.monotonic()+wall_seconds
    m=json.loads((out/'metadata.json').read_text());s=np.load(out/'sites.npz',allow_pickle=False)
    if commit_every<1 or int(commit_every)!=commit_every:raise ValueError('commit-every must be an integer >=1')
    if not _witness and (m['case']!='graded' or m['repeats']!=[52,52,464] or segments!=49 or thermal_ps!=50.):
        raise ValueError('Production resume preserves the exact full graded geometry and physical clock')
    if not _witness:
        from run_block import column_resources
        column_resources(out,m,gpu)
    physics={'format':'g17-windowed-langevin-v1','metadata':m,'block_sha256':sha256(out/'block.data'),
             'sites_sha256':sha256(out/'sites.npz'),'model_sha256':sha256(forcefield('eam')[1]),
             'executable_sha256':sha256(lmp),'gpu':gpu,'segments':segments,'thermal_ps':thermal_ps,
             'dt_ps':DT,'window_steps':WINDOW,'frame_stride':STRIDE,'bath_seed_base':261129,
             'bath_seed_increment':104729,'native_process':'fresh identical setup every window, including uninterrupted schedule',
             'sources':{name:sha256(HERE/name) for name in ['column_resume.py','column_state.py','spectra.py','model.py','trajectory.py']}}
    binding=__import__('hashlib').sha256(json_bytes(physics)).hexdigest()
    store=Generations(checkpoint_root or out/'checkpoints',binding,remote_verifier,require_remote,deadline)
    previous,saved=store.latest()
    attempt=out/'attempts'/uuid.uuid4().hex[:12];attempt.mkdir(parents=True)
    history=[] if saved is None else list(saved['history'])
    state={'phase':'preparing','preparation_step':0,'windows':0} if saved is None else dict(saved['state'])
    native_source=out/'block.data' if saved is None else previous/'native.restart'
    prep_steps=round(thermal_ps/DT)
    while state['phase']=='preparing':
        start=state['preparation_step'];stop=min(start+_prep_chunk,prep_steps)
        d=attempt/f'prep-{start:06d}'
        text=preparation_deck(native_source,m,gpu,start,stop,d)
        execute(d,text,lmp,gpu,deadline)
        if list(np.loadtxt(d/'native-clock.txt',dtype=int,ndmin=1))!=[stop,len(s['id'])]:raise ValueError('Native NPT checkpoint step/count differs')
        history.extend(store.object(d/name,'preparation',{'first':start,'last':stop}) for name in ['in.native','lammps.log','process.log','native-clock.txt'])
        state.update(preparation_step=stop,phase='prepared' if stop==prep_steps else 'preparing')
        previous,saved=store.commit(state,{'native.restart':d/'native.restart'},history,previous)
        native_source=d/'native.restart'
        if not _keep_velocity:retire_native_temporaries(attempt,native_source)
    if stop_after_preparation:return {'completed_preparation':True,'generation':str(previous),'state':state}
    accumulator=None
    if state['windows']:
        spectral_meta=json.loads((previous/'spectral-metadata.json').read_text())
        shutil.copyfile(previous/'spectral-sites.npz',attempt/'spectral-sites.npz')
        accumulator=Accumulator(attempt/'reduction',attempt/'spectral-sites.npz',spectral_meta,
                                taper=0 if m['pbc'][2] else 4,restore=previous)
    sample_ids=[int(s['id'][np.flatnonzero(s['species']==kind)[0]]) for kind in (1,2) if np.any(s['species']==kind)]
    pending=[];group_start=state['windows']
    for window in range(state['windows'],segments):
        if time.monotonic()>=deadline:raise TimeoutError('Job wall bound reached before next native window; last DONE unchanged')
        d=attempt/f'window-{window:03d}';start=window*WINDOW;end=start+WINDOW
        header=execute(d,production_deck(native_source,m,gpu,window,segments,d,d/'velocity.pipe.bin',sample_ids),
                       lmp,gpu,deadline,ids=s['id'],first_step=start+STRIDE)
        if list(np.loadtxt(d/'native-clock.txt',dtype=int,ndmin=1))!=[end,len(s['id'])]:raise ValueError('Native production checkpoint step/count differs')
        masses=next(frames(d/'masses.bin'))
        if masses['columns']!=['id','type','mass'] or not np.array_equal(masses['data'][:,0],sample_ids):
            raise ValueError('Native isotope sample identity/schema differs')
        if any(abs(row[2]-MASS[int(row[1])-1])>1e-10 for row in masses['data']):raise ValueError('Actual native checkpoint isotope differs')
        if accumulator is None:
            if m['pbc'][2]:spectral_meta,registered=spectral_reference(out/'sites.npz',m,header,d)
            else:spectral_meta,registered=spectral_reference(out/'sites.npz',dict(m,require_relaxed_reference=True),header,d)
            write_json(attempt/'spectral-metadata.json',spectral_meta)
            shutil.copyfile(registered,attempt/'spectral-sites.npz')
            accumulator=Accumulator(attempt/'reduction',attempt/'spectral-sites.npz',spectral_meta,taper=0 if m['pbc'][2] else 4)
        dsteps=([0] if window==0 else [])+list(range((start//1000+1)*1000,end+1,1000))
        dc=dump_cursor(d/'D.bin',['id','x','y','z'],dsteps,s['id'][s['species']==2])
        fsteps=list(range((start//10000+1)*10000,min(end,190000)+1,10000))
        fc=dump_cursor(d/'force.bin',['id','type','x','y','z','fx','fy','fz'],fsteps,s['id'])
        kinetic=np.loadtxt(d/'kinetic.dat',ndmin=2)
        excluded_kinetic=[]
        if kinetic[0,0]==start:
            prior=[item for item in history+pending if item['kind']=='kinetic']
            if prior:
                boundary=np.loadtxt(store.root/prior[-1]['object'],ndmin=2)[-1]
                if not np.array_equal(boundary,kinetic[0]):raise ValueError('Restart kinetic boundary differs from prior exact checkpoint')
            excluded_kinetic=[start];kinetic=kinetic[1:]
        if not np.array_equal(kinetic[:,0],np.arange(start+8,end+1,8)):raise ValueError('Native kinetic clock differs')
        pending.extend(store.object(d/name,kind,cursor) for name,kind,cursor in [
            ('D.bin','D-coordinate',dc),('force.bin','force',fc),('kinetic.dat','kinetic',{'first':start+8,'last':end,'count':512,'excluded_native_boundary':excluded_kinetic}),
            ('lammps.log','native-log',{'first':start,'last':end}),('process.log','native-process',{}),
            ('in.native','native-input',{'bath_seed':bath_seed(window)}),('masses.bin','actual-isotope',{'step':end})] if (d/name).exists())
        for name in ['production-reference.bin','production-bounds.txt','damped-ids.txt','thermal.data','velocity-zero.bin','velocity-witness.bin','final-frame.bin','final.data']:
            if (d/name).exists():pending.append(store.object(d/name,name,{'window':window}))
        accumulator.add(d/'velocity.npy',start+8)
        if not _keep_velocity:(d/'velocity.npy').unlink()
        native_source=d/'native.restart';state.update(phase='production',windows=window+1)
        if window+1-group_start>=commit_every or window+1==segments:
            files={'native.restart':native_source,'spectral-sites.npz':accumulator.sites_path}
            write_json(attempt/'spectral-metadata.json',spectral_meta);files['spectral-metadata.json']=attempt/'spectral-metadata.json'
            files.update(accumulator.files())
            state['accepted_velocity']={'first':8,'last':end,'count':(window+1)*512}
            state['committed_window_range']=[group_start,window+1]
            previous,saved=store.commit(state,files,history+pending,previous,fault_before_done=_fault_window==window+1)
            if not _keep_velocity:retire_native_temporaries(attempt,native_source)
            history+=pending;pending=[];group_start=window+1
    prefix=attempt/'spectrum'
    refs=[HERE/'reference'/name for name in ['neutron_pdd063.csv','gpaw_gamma_x.csv']]
    accumulator.finalize(prefix,refs)
    from observables import native_D
    coordinates=attempt/'D-joined.bin'
    with coordinates.open('wb') as target:
        for item in history:
            if item['kind']=='D-coordinate':
                with (store.root/item['object']).open('rb') as source:shutil.copyfileobj(source,target,8<<20)
    spatial=native_D(coordinates,accumulator.sites_path,attempt/'spatial',frame_stride=1000,
                     first_step=0,last_step=segments*WINDOW//1000*1000)
    kinetic_parts=[]
    for item in history:
        if item['kind']=='kinetic':
            values=np.loadtxt(store.root/item['object'],ndmin=2)
            kinetic_parts.append(values[(values[:,0]>=item['cursor']['first'])&(values[:,0]<=item['cursor']['last'])])
    kinetic=np.concatenate(kinetic_parts)
    if not np.array_equal(kinetic[:,0],np.arange(8,segments*WINDOW+1,8)):
        raise ValueError('Committed kinetic group prefixes repeat or miss a global sample')
    result={'completed':True,'generation':str(previous),'windows':segments,'binding':binding,
            'final_spectrum_prefix':str(prefix),'physical_clock_ps':{'preparation':thermal_ps,'production':segments*WINDOW*DT},
            'bath_scope':'checkpoint-scheduled per-window seeds/setup, NOT original continuous Langevin RNG restoration',
            'durability':json.loads((previous/'DONE.json').read_text())}
    result.update(spatial=spatial,kinetic_raw_3N_K={'Pd':float(kinetic[:,1].mean()),'D':float(kinetic[:,2].mean())},
                  native_global_temperature_K=float(kinetic[:,5].mean()),global_temperature_convention='Native3N-3, no explicit COM subtraction')
    write_json(attempt/'column-result.json',result)
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case',default='graded');p.add_argument('--lmp',required=True)
    p.add_argument('--checkpoint-root',type=Path);p.add_argument('--commit-every',type=int,default=1)
    p.add_argument('--gpu',action='store_true');p.add_argument('--wall-seconds',type=float,default=6900)
    p.add_argument('--stop-after-preparation',action='store_true')
    p.add_argument('--remote-verifier');p.add_argument('--require-remote',action='store_true')
    a=p.parse_args()
    print(json.dumps(run(HERE/'evidence'/a.case,a.lmp,checkpoint_root=a.checkpoint_root,
                         commit_every=a.commit_every,gpu=a.gpu,wall_seconds=a.wall_seconds,
                         stop_after_preparation=a.stop_after_preparation,
                         remote_verifier=a.remote_verifier,require_remote=a.require_remote),indent=2))


if __name__=='__main__':main()
