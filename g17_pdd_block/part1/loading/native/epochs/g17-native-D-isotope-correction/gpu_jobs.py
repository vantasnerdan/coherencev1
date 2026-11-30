"""Build/collect the approved Axiom-operated periodic GPU jobs, not benchmarks.

No GPU or remote process is started by building or collecting this packet.
"""
from __future__ import annotations
import argparse
import gzip
import hashlib
import io
import json
from pathlib import Path
import tarfile
from model import HERE,forcefield,sha256,require_native_isotopes
from bulk import prepare,prepare_run

BASE='00cf5fe1613d90c204119c8ed147e5acad9c0bd4'
PLAN='coherencev1-g17-atomistic-pdd-block-20261128'
SOURCES=('bulk.py','bulk_report.py','gpu_jobs.py','readout_bulk.py','model.py','prepare.py','trajectory.py','run_block.py','spectra.py','observables.py')


def case_job(case,law,card,revision):
    root,composition=prepare(case)
    out,m=prepare_run(root,composition,law,4.,1,True)
    rel=out.relative_to(HERE)
    command=f'OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python bulk.py --case {case} --force-law {law} --n {m["repeats"][0]} --thermal-ps 4 --segments 1 --gpu --lmp lmp'
    job=dict(purpose='Actual all-mobile periodic material trajectory; not an equilibrium acceptance or a benchmark',
             gpu=card,operator='axiom only; Dan-approved local device',
             device='RTX3060 12GB' if card=='A' else 'RTX3070 8GB',
             accepted_base_commit=BASE,governing_plan=PLAN,plan_revision_at_packaging=revision,
             case=case,initial_cohort=composition,force_law=law,
             force_law_role='primary material model' if law=='ace-d3' else 'same-initial-cohort Zhou comparator',
             pair_style='pace product chunksize 1024' if law=='ace-d3' else 'eam/alloy',
             potential_sha256=sha256(forcefield(law)[1]),
             run_command=command,
             native_command='lmp -k on g 1 -sf kk -pk kokkos neigh half newton on -in '+str(rel/'in.bulk')+' -screen none -log '+str(rel/'lammps.log'),
             analysis_command='python bulk_report.py --run '+str(rel),
             collection_command='python gpu_jobs.py --collect '+str(rel),
             resources=dict(gpus=1,MPI_required=False,driver_ranks=1,OMP_threads=1,BLAS_threads=1,
                            recommended_free_RAM_bytes=3*1024**3,minimum_free_working_disk_bytes=2*1024**3,
                            working_directory='Extract on the approved sustained run volume, not quota-limited scratch'),
             runtime=dict(LAMMPS='22Jul2025 Update6, conda-forge cuda129 nompi',CUDA='12.9',KOKKOS='CUDA double',ACE_observed='2025.12.4p1',Python='NumPy/SciPy/ASE/Matplotlib'),
             physical_clock=dict(NPT_ps=4.,NVE_ps=4.096,timestep_fs=.5,velocity_stride_steps=8,position_force_stride_steps=100,
                                 retained_velocity_steps=[8,8192],retained_frames=1024,coherent_window_ps=4.096,nonoverlap_windows=1,
                                 energy_bin_meV=m['spectral_bin_meV'],equilibrium='Not inferred from completion; inspect actual species traces/structure'),
             storage_bytes=m['expected_output_bytes'],
             memory_layout=m['memory_layout'],
             expected_outputs=dict(native=['lammps.log','native-run.json','thermal-means.dat','production-means.dat','thermal.data','thermal.restart','thermal-frame.bin','velocity.bin','classical-position-force.bin','final.data','final.restart','final-frame.bin'],
                                   analysis=['stream-result.json','stream-metadata.json','spectral-sites.npz','spectrum.npz','spectrum.sed.npy','spectrum.axial.npy','spatial/spatial-summary.json','spatial/spatial-reduced.npz','spatial/nearest-tail.csv','material-result.json','kinetic-temperature.csv','kinetic-autocorrelation.csv','finite-q-acoustic.csv','material.png','material-full-dos.png','material-spatial.png']),
             retention='Return compact report/native witnesses/logs with the collection manifest. Retain velocity, full all-q power, coordinate trajectory and cached segment locally with hashes; transfer those when requested, do not silently discard them.',
             restrictions=['No ACE x1 duplicate: its CPU trajectory/checkpoint remains AtomisticBlock-owned; EAM is a different-law comparator','No column or Part2 in this packet','No GPU-backed i-PI run; fix ipi being listed is not coordinate/force synchronization evidence','Do not install MPI for this one-GPU nompi job','Use the internal native/launcher bound; no accidental one-hour outer wrapper','Preserve failure logs and partial native data; only native exit0 plus complete clock produces complete analysis'],
             references=['https://doi.org/10.1002/adma.202410951','https://arxiv.org/html/2606.09341v1','reference/sources.json'])
    paths=[HERE/p for p in SOURCES]+[HERE/'README.md',HERE/'inputs_ledger.md',HERE/'evidence/profile-source.json']
    paths+=list((HERE/'reference').glob('*.json'))+list((HERE/'reference').glob('*.csv'))
    paths+=[forcefield('ace-d3')[1],forcefield('eam')[1]]
    paths+=[root/n for n in ('composition.json','block.data','sites.npz')]
    paths+=[out/n for n in ('metadata.json','in.bulk','sites.npz')]
    return job,paths


def build(cases,card,revision,laws):
    if len(set(cases))!=len(cases) or len(set(laws))!=len(laws):raise ValueError('Duplicate submitted case/law')
    if 'x1' in cases and 'ace-d3' in laws:raise ValueError('The actual ACE x1 CPU case is already owned/running')
    target=HERE/'evidence'/f'g17-periodic-{"-".join(cases)}-gpu-{card}.tar.gz'
    if target.exists():raise FileExistsError('Frozen input packets are immutable; never overwrite or duplicate x063')
    jobs=[];paths=[]
    for case in cases:
        for law in laws:
            job,inputs=case_job(case,law,card,revision)
            jobs.append(job);paths.extend(inputs)
    schedule=dict(purpose='One source bundle for the declared periodic material cases and force laws',
                  execution_order=[dict(case=case,force_law=law) for law in laws for case in cases],
                  one_GPU_per_job=True,concurrent_jobs_on_this_GPU=1,jobs=jobs)
    content={str(p.relative_to(HERE)):p.read_bytes() for p in sorted(set(paths))}
    content['job.json']=(json.dumps(schedule,indent=2)+'\n').encode()
    manifest=dict(purpose=schedule['purpose'],accepted_base_commit=BASE,plan_id=PLAN,plan_revision=revision,
                  files=[dict(path=p,size=len(b),sha256=hashlib.sha256(b).hexdigest()) for p,b in content.items()])
    content['manifest.json']=(json.dumps(manifest,indent=2)+'\n').encode()
    with target.open('wb') as raw,gzip.GzipFile(fileobj=raw,mode='wb',filename='',mtime=0) as zipped,tarfile.open(fileobj=zipped,mode='w') as archive:
        for name,data in content.items():
            info=tarfile.TarInfo(name);info.size=len(data);info.mode=0o644;info.mtime=0
            archive.addfile(info,io.BytesIO(data))
    if target.stat().st_size>50_000_000:raise ValueError('Input packet exceeds core cap')
    receipt=dict(path=str(target.relative_to(HERE)),size=target.stat().st_size,sha256=sha256(target),
                 inside_manifest='manifest.json',members=len(content),gpu=card,cases=cases,force_laws=laws,
                 commands=[job['run_command'] for law in laws for job in jobs if job['force_law']==law],
                 expected_storage_bytes=[dict(case=job['case'],force_law=job['force_law'],storage=job['storage_bytes'],memory=job['memory_layout']) for job in jobs],
                 GPU_started=False)
    (HERE/'evidence'/f'gpu-{"-".join(cases)}-{card}-packet.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2));return receipt


def collect(directory):
    directory=Path(directory).resolve();directory.relative_to(HERE)
    result=json.loads((directory/'native-run.json').read_text())
    if not result.get('completed'):raise ValueError('Incomplete record: preserve and report it, do not package as completed')
    metadata=json.loads((directory/'metadata.json').read_text())
    for name in ('thermal.data','final.data'):
        require_native_isotopes(directory/name,D_present=metadata['D_atoms']>0)
    rows=[]
    retained={'velocity.bin','classical-position-force.bin','spectrum.sed.npy','spectrum.axial.npy'}
    for path in sorted(directory.rglob('*')):
        if not path.is_file() or path.name=='return-manifest.json' or 'spectral-scratch' in path.parts or '.partial.' in path.name:continue
        if path.is_symlink():raise ValueError('Do not include links outside the exact case')
        role='retain_locally' if path.name in retained or 'segments' in path.parts or path.suffix=='.restart' else 'return_compact'
        rows.append(dict(path=str(path.relative_to(directory)),size=path.stat().st_size,sha256=sha256(path),role=role))
    manifest=dict(case=str(directory.relative_to(HERE)),files=rows,completed_native_record=True,
                  result_acceptance=False,meaning='Actual returned byte/clock evidence, not scientific acceptance')
    (directory/'return-manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps(manifest,indent=2));return manifest


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--collect',type=Path)
    p.add_argument('--case',nargs='+',default=['x063']);p.add_argument('--card',choices=['A','B'],default='A')
    p.add_argument('--force-law',nargs='+',choices=['ace-d3','eam'],default=['ace-d3'])
    p.add_argument('--plan-revision')
    a=p.parse_args()
    if a.collect:collect(a.collect)
    elif not a.plan_revision:p.error('--plan-revision must be the current recorded revision')
    else:build(a.case,a.card,a.plan_revision,a.force_law)
