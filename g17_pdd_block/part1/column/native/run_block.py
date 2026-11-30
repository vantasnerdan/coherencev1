"""Run native full-size LAMMPS and the one all-q velocity consumer.

This is a real MD process, not a surrogate. The native binary FIFO prevents a
multi-terabyte intermediate. Only filled, closed NPY segments are exposed;
analysis EOF is sent only after exact trajectory coverage and native exit 0.
Run long production only inside the owner's authorized window/platform.
"""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import threading
import shutil
import time
import uuid
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from model import HERE,sha256,require_native_isotopes
from prepare import deck,column_budget
from trajectory import frames,spectral_reference


def acknowledge(process,path,log):
    while True:
        line=process.stdout.readline()
        if not line:raise RuntimeError('Spectral consumer ended before closing its segment')
        log.write(line);log.flush()
        event=json.loads(line)
        if 'segment_consumed' in event:
            received=Path(event['segment_consumed'])
            if not received.is_absolute():received=HERE/received
            if received.resolve()!=Path(path).resolve():
                raise ValueError('Spectral acknowledgement belongs to another segment')
            return event


def spectral_scratch(out):
    path=Path(out)/'spectral-scratch'
    path.mkdir(parents=True,exist_ok=True)
    return path


def emit_segments(native,sites_path,metadata,out,*,count=49,n=512,first_step=8,
                  handoff_step=0,native_process=None,retain_first=True):
    """Consume complete native frames; exact clock, identity and xy-cell scope.

    `native_process` must be the real writer. For a closed-file audit, omit it;
    the output then remains labelled a closed-file readout, never a new MD run.
    """
    out=Path(out).resolve();out.mkdir(parents=True,exist_ok=True)
    scratch=spectral_scratch(out)
    segment_dir=out/'segments';segment_dir.mkdir(exist_ok=True)
    with np.load(sites_path,allow_pickle=False) as source:
        ids=source['id']
    m=dict(metadata);stride=int(m['frame_stride']);dt=float(m['frame_dt_ps'])
    expected=count*n
    consumed=0;segments=0;previous=None;shared=[];maxv=0.;buffer=None
    consumer=None;published=[];base_bounds=None
    m.update(native_first_step=first_step,native_last_step=first_step+(expected-1)*stride,
             frames=expected,segment_frames=n,expected_segments=count,
             trajectory_kind='classical finite-temperature MD; no fictitious PIMD bead velocities')
    log_path=out/'spectral-consumer.log'
    with (out/'segments.tsv').open('w') as manifest,log_path.open('w') as log:
        try:
            for h in frames(native):
                if h['columns']!=['id','vx','vy','vz'] or h['atoms']!=len(ids):
                    raise ValueError('Native velocity schema/cohort changed')
                if not np.array_equal(h['data'][:,0],ids):
                    raise ValueError('Sorted native IDs differ from immutable site registry')
                if np.any(h['tilt_A']):raise ValueError('Native orthogonal force cell sheared')
                step=int(h['step'])
                if previous is not None and step!=previous+stride:
                    raise ValueError('Native velocity clock has a gap, overlap or duplicate')
                previous=step
                if base_bounds is None:
                    base_bounds=h['bounds_A'].copy()
                    if m.get('require_relaxed_reference'):
                        require_native_isotopes(out/'thermal.data',D_present=m['D_atoms']>0)
                    m,registered=spectral_reference(sites_path,m,h,out)
                    m['allow_z_buffer_changes']=not m['pbc'][2]
                    (out/'stream-metadata.json').write_text(json.dumps(m,indent=2)+'\n')
                    command=[sys.executable,str(HERE/'spectra.py'),'--reduce',
                        '--segment-manifest','-','--expected-segments',str(count),
                        '--first-step',str(first_step),'--segment-frames',str(n),
                        '--sites',str(registered),'--metadata',str(out/'stream-metadata.json'),
                        '--scratch',str(scratch),'--out',str(out/'spectrum')]
                    command+=['--z-taper-cells','0' if m['pbc'][2] else '4']
                    for reference in ('neutron_pdd063.csv','gpaw_gamma_x.csv'):
                        command+=['--reference',str(HERE/'reference'/reference)]
                    consumer=subprocess.Popen(command,cwd=HERE,stdin=subprocess.PIPE,
                                              stdout=subprocess.PIPE,stderr=log,text=True,bufsize=1)
                # Only the dynamical periodic dimensions must remain fixed.
                # The nonperiodic empty z buffer may follow an escaping atom.
                axes=3 if m['pbc'][2] else 2
                if not np.allclose(h['bounds_A'][:axes],base_bounds[:axes],rtol=0,atol=1e-10):
                    raise ValueError('Native periodic force cell changed during production')
                if consumed==0 and step==handoff_step and handoff_step<first_step:
                    shared.append(step)
                    if len(shared)>1:raise ValueError('Repeated thermal handoff frame')
                    continue
                if step!=first_step+consumed*stride:
                    raise ValueError('Native first/last step differs from the declared schedule')
                if consumed>=expected:raise ValueError('Native trajectory exceeds declared segment count')
                if consumed%n==0:
                    segment_first=step
                    final=segment_dir/f'velocity-{segments:04d}.npy'
                    partial=segment_dir/f'velocity-{segments:04d}.partial.npy'
                    buffer=np.lib.format.open_memmap(partial,mode='w+',dtype=np.float32,shape=(n,len(ids),3))
                values=h['data'][:,1:4]
                lo=float(values.min());hi=float(values.max())
                if not np.isfinite(lo+hi):raise ValueError('Nonfinite native velocity')
                maxv=max(maxv,abs(lo),abs(hi))
                buffer[consumed%n]=values
                consumed+=1
                if consumed%n==0:
                    buffer.flush();del buffer;buffer=None
                    partial.replace(final)
                    relative=str(final.relative_to(HERE))
                    line=f'{segment_first}\t{relative}\n'
                    manifest.write(line);manifest.flush()
                    consumer.stdin.write(line);consumer.stdin.flush()
                    acknowledge(consumer,final,log)
                    published.append(dict(first_step=segment_first,frames=n,
                                          path=relative,retained=bool(retain_first and segments==0)))
                    if not (retain_first and segments==0):final.unlink()
                    segments+=1
            if consumed!=expected or segments!=count or previous!=m['native_last_step']:
                raise ValueError('Native EOF did not cover the complete declared physical record')
            if native_process is not None and native_process.wait()!=0:
                raise RuntimeError('Native MD failed after producing velocity data')
            # A full-segment count is not success until native MD itself exits 0.
            consumer.stdin.close()
            for line in consumer.stdout:log.write(line)
            code=consumer.wait()
            if code:raise RuntimeError('All-q reduction failed after native normal exit')
            result=dict(native_normal_exit=native_process is not None,
                        source='live native MD' if native_process is not None else 'closed native file audit',
                        retained_frames=consumed,segments=segments,first_step=first_step,last_step=previous,
                        excluded_shared_native_steps=shared,frame_dt_ps=dt,
                        velocity_float32_component_absolute_roundoff_bound_A_ps=2**-24*maxv+2**-150,
                        max_native_component_speed_A_ps=maxv,segment_history=published,
                        model_sha256=m['model_sha256'],
                        physical_record_ps=consumed*dt,
                        equilibrium_claim='Requires the actual native thermal/production diagnostics; stream success alone is not equilibration')
            (out/'stream-result.json').write_text(json.dumps(result,indent=2)+'\n')
            return result
        finally:
            if buffer is not None:
                buffer.flush();del buffer
            if consumer is not None and consumer.poll() is None:
                # Do not send a clean EOF on any producer/native failure.
                consumer.terminate();consumer.wait(timeout=30)


def unblock_after_exit(process,keeper):
    """Release the FIFO's temporary writer on every native exit, even early."""
    process.wait()
    os.close(keeper)


def column_resources(out,metadata,gpu):
    budget=column_budget(metadata)
    available=int(next(line.split()[1] for line in Path('/proc/meminfo').read_text().splitlines()
                       if line.startswith('MemAvailable:')))*1024
    free=shutil.disk_usage(out).free
    result=dict(budget=budget,available_host_RAM_bytes=available,free_disk_bytes=free)
    if free<budget['minimum_free_disk_bytes'] or available<budget['minimum_available_host_RAM_bytes']:
        raise RuntimeError('Column resource contract not met; preserve the geometry/clock and do not launch')
    if gpu:
        device=os.environ.get('CUDA_VISIBLE_DEVICES','0').split(',')[0]
        memory=subprocess.check_output(['nvidia-smi','-i',device,'--query-gpu=memory.free','--format=csv,noheader,nounits'],text=True)
        result['free_GPU_VRAM_bytes']=int(memory.strip())*1024**2
        if result['free_GPU_VRAM_bytes']<budget['minimum_free_GPU_VRAM_bytes']:
            raise RuntimeError('Column VRAM contract not met; do not shrink the atomistic target')
    return result


def run(case,lmp,mpiexec=None,ranks=1,segments=49,thermal_ps=50.,gpu=False,check_only=False):
    out=HERE/'evidence'/case
    metadata=json.loads((out/'metadata.json').read_text())
    if gpu and (mpiexec or ranks!=1):raise ValueError('One nompi driver and one GPU are prescribed')
    resources=column_resources(out,metadata,gpu)
    if check_only:return resources
    if (out/'column-run.json').exists():raise FileExistsError('Never overwrite an actual column lineage')
    from model import forcefield
    style,potential=forcefield('eam')
    metadata.update(force_law='eam',model_sha256=sha256(potential),frame_stride=8,
                    frame_dt_ps=.004,require_relaxed_reference=True,resources=resources,
                    spatial_stride_steps=1000,neighbor_skin_A=.5 if gpu else 1.,
                    force_witness_scope='Full raw MD force includes bath Langevin terms; undamped interior is separate, no cropped BO claim')
    pipe=out/('.velocity-'+uuid.uuid4().hex+'.bin')
    os.mkfifo(pipe)
    # The temporary writer closes on native exit, including early parse errors.
    keeper=os.open(pipe,os.O_RDWR|os.O_NONBLOCK)
    runtime=deck(out,{'cell_A':np.asarray(metadata['cell_A'])},thermal_ps,
                 segments*512*.004,force_law='eam',velocity_file=pipe.relative_to(HERE),neighbor_skin=.5 if gpu else 1.)
    (out/'in.runtime').write_text(runtime)
    environment=dict(os.environ)
    if not gpu:environment.pop('LD_LIBRARY_PATH',None);environment.pop('PYTHONPATH',None)
    environment['OMP_NUM_THREADS']='1';environment['OPENBLAS_NUM_THREADS']='1'
    gpu_arguments=['-k','on','g','1','-sf','kk','-pk','kokkos','neigh','half','newton','on'] if gpu else []
    command=([mpiexec,'-launcher','fork','-n',str(ranks)] if mpiexec else [])+[lmp]+gpu_arguments+['-in',str(out/'in.runtime'),'-screen','none','-log',str(out/'lammps.log')]
    process=None;started=time.monotonic()
    record=dict(completed=False,scope='Native full column; no equilibrium claim from completion',
                runtime_input_sha256=sha256(out/'in.runtime'),resources=resources,force_law='eam',
                physical_clock_ps=dict(preparation=thermal_ps,production=segments*512*.004))
    (out/'column-run.json').write_text(json.dumps(record,indent=2)+'\n')
    try:
        with (out/'native-process.log').open('w') as log:
            process=subprocess.Popen(command,cwd=HERE,stdout=log,stderr=subprocess.STDOUT,env=environment)
            watcher=threading.Thread(target=unblock_after_exit,args=(process,keeper),daemon=True)
            watcher.start()
            stream=emit_segments(pipe,out/'sites.npz',metadata,out,count=segments,native_process=process,retain_first=False)
            from observables import native_D
            final_step=segments*512*8
            spatial=native_D(out/'classical-D-position.bin',out/'spectral-sites.npz',out/'spatial',
                             frame_stride=1000,first_step=0,last_step=final_step//1000*1000)
            isotopes={name:require_native_isotopes(out/name,D_present=metadata['D_atoms']>0)
                      for name in ('thermal.data','classical-final.data')}
            kinetic=np.loadtxt(out/'species-kinetic.dat',ndmin=2)
            selected=kinetic[kinetic[:,0]>=8]
            if not np.array_equal(selected[:,0],np.arange(8,final_step+1,8)):
                raise ValueError('Native kinetic trace does not match the complete velocity clock')
            record.update(completed=True,native_exit=process.returncode,stream=stream,spatial=spatial,
                          actual_native_isotopes=isotopes,
                          kinetic=dict(Pd_raw_3N_mean_K=float(selected[:,1].mean()),
                                       D_raw_3N_mean_K=float(selected[:,2].mean()) if metadata['D_atoms'] else None,
                                       global_native_mean_K=float(selected[:,5].mean()),
                                       global_convention='Native 3N-3 denominator, not an explicit COM velocity subtraction',
                                       first_step=int(selected[0,0]),last_step=int(selected[-1,0])),
                          internal_wall_s=time.monotonic()-started)
            (out/'column-run.json').write_text(json.dumps(record,indent=2)+'\n')
            return record
    finally:
        if process is None:
            os.close(keeper)
        elif process.poll() is None:
            process.terminate();process.wait(timeout=30)
        pipe.unlink(missing_ok=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case',required=True);p.add_argument('--lmp',required=True)
    p.add_argument('--mpiexec');p.add_argument('--ranks',type=int,default=1)
    p.add_argument('--segments',type=int,default=49);p.add_argument('--thermal-ps',type=float,default=50.)
    p.add_argument('--gpu',action='store_true');p.add_argument('--check-only',action='store_true')
    a=p.parse_args()
    print(json.dumps(run(a.case,a.lmp,a.mpiexec,a.ranks,a.segments,a.thermal_ps,a.gpu,a.check_only),indent=2))
