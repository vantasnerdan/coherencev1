"""Infinite-crystal bulk lane: all-mobile periodic Pd-D, not a cropped column.

ACE-D3 is primary; EAM consumes the identical quenched initial geometry.
The first bounded finite-T record is preliminary, not automatic equilibration.
"""
from __future__ import annotations
import argparse
import json
import os
import shutil
import subprocess
import time
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from model import HERE,MASS,sites,forcefield,sha256,require_native_isotopes
from prepare import cases,write_data
from run_block import emit_segments


def parameters(case):
    values=cases()
    if case=='x063_vac001':return .63,.01
    if case not in ('x0','near','deep','x063','x1'):raise ValueError(case)
    return values[case][0],0.


def prepare(case,n=None,seed=261128):
    n=(18 if case=='deep' else 10) if n is None else n
    x,v=parameters(case)
    root=HERE/'evidence/bulk'/case/f'n{n}-seed{seed}'
    settings=dict(case=case,repeats=[n]*3,seed=seed,requested_loading=x,vacancy_fraction=v)
    if (root/'composition.json').exists():
        old=json.loads((root/'composition.json').read_text())
        if any(old[k]!=value for k,value in settings.items()):raise ValueError('Frozen bulk input differs')
        return root,old
    root.mkdir(parents=True,exist_ok=True)
    a=float(np.interp(x,[0,.63,1],[3.895,4.053,4.084]))
    full=sites((n,n,n),a,1.)
    rng=np.random.default_rng(seed)
    pd=np.flatnonzero(full['species']==1);d=np.flatnonzero(full['species']==2)
    nv=round(v*len(pd));removed=rng.choice(pd,nv,replace=False)
    nd=round(x*(len(pd)-nv))
    if case=='deep' and not nd:raise ValueError('A zero-D cell is not the requested deep-loaded bulk')
    selected=rng.choice(d,nd,replace=False)
    keep=np.zeros(len(full['id']),dtype=bool);keep[pd]=True;keep[removed]=False;keep[selected]=True
    s={k:full[k][keep] for k in ('site_id','species','site_xyz','half_grid')}
    s.update(id=np.arange(1,keep.sum()+1,dtype=np.int64),cell_A=full['cell_A'],repeats=full['repeats'],
             vacancy_site_id=full['site_id'][removed],pbc=np.ones(3,dtype=bool))
    np.savez_compressed(root/'sites.npz',**s);write_data(root/'block.data',s,free_surface=False)
    m=dict(**settings,Pd_atoms=len(pd)-nv,D_atoms=nd,atoms=int(keep.sum()),loading=nd/(len(pd)-nv),
           a_initial_A=a,cell_A=s['cell_A'].tolist(),cell_origin_A=[0.,0.,0.],pbc=[True]*3,
           temperature_K=300.,temperature_kind='requested target, not an inferred kinetic measurement',
           composition_ensemble='Exact fixed Pd/D counts with uniformly sampled static initial sites; all atoms subsequently free',
           physical_system='Fully periodic infinite-crystal supercell; not the graded/surface shot column',
           original_site_registry_sha256=sha256(root/'sites.npz'),block_sha256=sha256(root/'block.data'),
           q_spacing_rlu=1/n,deep_pair_scope=f'{nd} D: finite-population/quenched-cohort evidence is required; not a converged infinite-volume CDF' if case=='deep' else None)
    (root/'composition.json').write_text(json.dumps(m,indent=2)+'\n')
    return root,m


def native_deck(out,root,law,thermal_ps,production_steps,gpu=False):
    style,potential=forcefield(law);rel=out.relative_to(HERE);geometry=root.relative_to(HERE)
    if gpu and law=='ace-d3':style+=' chunksize 1024'
    return f'''units metal
atom_style atomic
boundary p p p
atom_modify map array sort 0 0.0
read_data {geometry/'block.data'}
pair_style {style}
pair_coeff * * {potential.relative_to(HERE)} Pd H
# EAM pair_coeff loads setfl protium masses; isotope declarations must follow it.
mass 1 {MASS[0]:.14g}
mass 2 {MASS[1]:.14g}
neighbor 1.0 bin
neigh_modify delay 0 every 1 check yes
timer timeout 01:45:00 every 100
thermo 100
thermo_style custom step time atoms temp pe ke etotal press lx ly lz
thermo_modify lost error flush yes
fix boxrel all box/relax iso 0 vmax 0.001
min_style cg
min_modify dmax 0.05 norm max
minimize 1e-9 1e-4 500 5000
unfix boxrel
reset_timestep 0
velocity all create 300 261129 mom yes rot no dist gaussian
timestep 0.0005
variable t equal temp
variable p equal press
variable v equal vol
variable e equal pe
variable k equal ke
fix thermal all npt temp 300 300 0.05 iso 0 0 0.5
fix average all ave/time 10 50 500 v_t v_p v_v file {rel/'thermal-means.dat'}
restart 2000 {rel/'preparation-a.restart'} {rel/'preparation-b.restart'}
run {round(thermal_ps/.0005)}
unfix thermal
unfix average
write_data {rel/'thermal.data'}
write_restart {rel/'thermal.restart'}
write_dump all custom {rel/'thermal-frame.bin'} id type x y z fx fy fz modify sort id
reset_timestep 0
fix dynamics all nve
fix production_average all ave/time 1 100 100 v_t v_p v_e v_k file {rel/'production-means.dat'}
dump velocity all custom 8 {rel/'velocity.bin'} id vx vy vz
dump_modify velocity sort id first yes
dump coordinates all custom 100 {rel/'classical-position-force.bin'} id type x y z fx fy fz
dump_modify coordinates sort id first yes
run {production_steps}
write_dump all custom {rel/'final-frame.bin'} id type x y z fx fy fz modify sort id
write_data {rel/'final.data'}
write_restart {rel/'final.restart'}
'''


def output_budget(m):
    n=m['atoms'];frames=m['frames'];window=m['segment_frames'];nf=window//2+1
    cache=window*n*3*4+1024
    values=dict(native_velocity=(frames+1)*(n*4*8+1024),
                native_positions=(m['native_last_step']//100+1)*(n*8*8+1024),
                retained_velocity_cache=cache,
                largest_species_FFT=nf*max(m['Pd_atoms'],m['D_atoms'])*3*8+1024,
                all_q_power=2*nf*int(np.prod(m['repeats']))*4*3*4+1024)
    values['estimated_peak_with_16MB_other']=sum(values.values())+(cache if m['expected_segments']>1 else 0)+16_000_000
    return values


def prepare_run(root,composition,law,thermal_ps=4.,segments=1,gpu=False):
    m=dict(composition);n=int(m['repeats'][0]);case=m['case'];out=root/law
    if (out/'native-run.json').exists() or (out/'lammps.log').exists():
        raise FileExistsError('Preserve existing native bulk evidence; do not rerun or overwrite it')
    out.mkdir(exist_ok=True);shutil.copyfile(root/'sites.npz',out/'sites.npz')
    steps=segments*1024*8
    m.update(case=f'bulk-{case}-{law}-n{n}',force_law=law,model_sha256=sha256(forcefield(law)[1]),
             dt_ps=.0005,frame_stride=8,frame_dt_ps=.004,native_first_step=8,native_last_step=steps,velocity_unit='A/ps',
             thermal_preparation_ps=thermal_ps,production_ps=steps*.0005,frames=segments*1024,
             expected_segments=segments,segment_frames=1024,require_relaxed_reference=False,
             spectral_bin_meV=4.135667696/(1024*.004),spectral_windows='Nonoverlapping; one window has no between-window uncertainty',
             gpu=gpu,native_gpu_arguments=['-k','on','g','1','-sf','kk','-pk','kokkos','neigh','half','newton','on'] if gpu else [])
    m.update(masses_amu=MASS.tolist(),
             native_deck_lineage='post-pair_coeff-isotope-reset-20261128',
             native_mass_acceptance='Actual thermal.data and final.data Masses must match populated Pd/D types; metadata intent is insufficient')
    m['expected_output_bytes']=output_budget(m)
    budget=m['expected_output_bytes']
    m['memory_layout']=dict(memory_mapped_disk_peak_bytes=sum(budget[k] for k in ('retained_velocity_cache','largest_species_FFT','all_q_power')),
                            host_RAM_allowance_bytes=3*1024**3, GPU_VRAM_allowance_bytes=2*1024**3 if gpu else 0,
                            residency='Velocity mmap, largest species FFT stage and accumulated all-q power are disk-backed; bounded transform tiles and frame buffers are RAM',
                            evidence='Conservative analytical allowances for this small bulk case, not measured RSS/VRAM. Observe actual native startup and FFT peaks before broadening.')
    (out/'metadata.json').write_text(json.dumps(m,indent=2)+'\n')
    comments='# Uncompressed output budget bytes: '+json.dumps(m['expected_output_bytes'],sort_keys=True)+'\n'
    comments+='# Memory residency and analytical allowances: '+json.dumps(m['memory_layout'],sort_keys=True)+'\n'
    (out/'in.bulk').write_text(comments+native_deck(out,root,law,thermal_ps,steps,gpu))
    return out,m


def run(case,law,lmp,mpiexec,ranks,n=None,seed=261128,thermal_ps=4.,segments=1,gpu=False):
    if gpu and (mpiexec or ranks!=1):raise ValueError('This GPU recipe uses one nompi driver and one GPU')
    root,composition=prepare(case,n,seed)
    out,m=prepare_run(root,composition,law,thermal_ps,segments,gpu);n=int(m['repeats'][0])
    env=dict(os.environ)
    if not gpu:env.pop('PYTHONPATH',None);env.pop('LD_LIBRARY_PATH',None)
    env['OPENBLAS_NUM_THREADS']='1';env['OMP_NUM_THREADS']='1'
    command=([mpiexec,'-launcher','fork','-n',str(ranks)] if mpiexec else [])+[lmp]+m['native_gpu_arguments']+['-in',str(out/'in.bulk'),'-screen','none','-log',str(out/'lammps.log')]
    start=time.monotonic()
    with (out/'native-process.log').open('w') as log:
        process=subprocess.Popen(command,cwd=HERE,env=env,stdout=log,stderr=subprocess.STDOUT)
        try:code=process.wait(timeout=6900)
        except subprocess.TimeoutExpired:
            process.terminate();process.wait(timeout=30);raise
    elapsed=time.monotonic()-start
    observed=dict(native_exit=code,internal_wall_s=elapsed,ranks=ranks,threads_per_rank=1,
                  scope='Bounded genuine periodic finite-T record; equilibrium requires the actual diagnostics',completed=False)
    (out/'native-run.json').write_text(json.dumps(observed,indent=2)+'\n')
    if code:raise RuntimeError(f'Native bulk MD exited {code}; raw evidence preserved')
    observed['native_isotopes']={name:require_native_isotopes(out/name,D_present=m['D_atoms']>0)
                                 for name in ('thermal.data','final.data')}
    means=np.loadtxt(out/'thermal-means.dat',ndmin=2);late=means[len(means)//2:]
    observed.update(a_last_half_A=float(np.mean(np.cbrt(late[:,3]))/n),T_last_half_K=float(late[:,1].mean()),
                    p_last_half_GPa=float(late[:,2].mean()*1e-4),a_block_means_A=(np.cbrt(means[:,3])/n).tolist())
    (out/'native-run.json').write_text(json.dumps(observed,indent=2)+'\n')
    stream=emit_segments(out/'velocity.bin',out/'sites.npz',m,out,count=segments,n=1024,native_process=process)
    from observables import native
    spatial=native(out/'classical-position-force.bin',out/'spectral-sites.npz',out/'spatial')
    observed.update(completed=True,stream=stream,spatial=spatial)
    (out/'native-run.json').write_text(json.dumps(observed,indent=2)+'\n')
    print(json.dumps(observed,indent=2))
    return observed


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case',required=True,choices=['x0','near','deep','x063','x1','x063_vac001'])
    p.add_argument('--force-law',choices=['ace-d3','eam'],default='ace-d3')
    p.add_argument('--n',type=int);p.add_argument('--seed',type=int,default=261128)
    p.add_argument('--thermal-ps',type=float,default=4.);p.add_argument('--segments',type=int,default=1)
    p.add_argument('--lmp');p.add_argument('--mpiexec');p.add_argument('--ranks',type=int,default=1)
    p.add_argument('--gpu',action='store_true')
    a=p.parse_args()
    if a.lmp:run(a.case,a.force_law,a.lmp,a.mpiexec,a.ranks,a.n,a.seed,a.thermal_ps,a.segments,a.gpu)
    else:
        root,m=prepare(a.case,a.n,a.seed);print(json.dumps(m,indent=2))
