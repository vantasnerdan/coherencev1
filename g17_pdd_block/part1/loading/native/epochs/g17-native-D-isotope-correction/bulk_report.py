"""Read the actual completed periodic trajectory; never launch model forces."""
from __future__ import annotations
import argparse
import csv
import json
import os
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from model import HERE,MASS,KB,EV_A2_AMU_TO_FS2,require_native_isotopes
from trajectory import frames


def block_summary(values,block_frames):
    a=np.asarray(values,dtype=float)
    if not len(a) or not np.isfinite(a).all():return None
    n=len(a)//block_frames
    blocks=a[:n*block_frames].reshape(n,block_frames).mean(axis=1) if n else np.array([])
    return dict(mean=float(a.mean()),block_frames=int(block_frames),complete_blocks=n,
                block_means=blocks.tolist(),block_SE=float(blocks.std(ddof=1)/np.sqrt(n)) if n>1 else None)


def kinetic_correlations(rows,dt_ps,directory):
    """Measured finite-record correlations, without an independence gate."""
    n=len(rows);lag=np.arange(n//4+1);columns=[lag*dt_ps]
    names=['lag_ps'];blocking={}
    for key in ('global_COM_corrected_K','Pd_raw_3N_K','D_raw_3N_K'):
        values=np.array([r[key] if r[key] is not None else np.nan for r in rows])
        if not np.isfinite(values).all():continue
        centered=values-values.mean();size=1<<(2*n-1).bit_length()
        f=np.fft.rfft(centered,size)
        cov=np.fft.irfft(f*f.conj(),size)[:len(lag)]/(n-lag)
        if cov[0]>0:
            columns.append(cov/cov[0]);names.append(key)
        blocking[key]=[block_summary(values,b) for b in (16,32,64,128,256,512,1024) if b<=n]
    with (directory/'kinetic-autocorrelation.csv').open('w') as out:
        out.write(','.join(names)+'\n');np.savetxt(out,np.column_stack(columns),delimiter=',')
    return blocking


def acoustic_bins(compact,meta,directory):
    """Finite-q dominant Pd bins, not a fitted branch or q-to-zero sound."""
    energy=compact['energy_meV'];spacing=float(energy[1]);rows=[]
    lattice=np.diag(np.asarray(meta['cell_A']))/np.asarray(meta['repeats'])
    band=np.flatnonzero(energy<=25)
    for index,(path,q) in enumerate(zip(compact['path_id'],compact['path_q_rlu'])):
        if path!=0 or not 0<np.linalg.norm(q)<=.251:continue
        k=float(np.linalg.norm(2*np.pi*q/lattice))
        for pol,name in enumerate(('L','T1','T2')):
            power=compact['path_power'][index,0,band,pol]
            peak=int(band[np.argmax(power)])
            rows.append(dict(q_h=q[0],q_k=q[1],q_l=q[2],q_norm_Ainv=k,polarization=name,
                             dominant_energy_meV=float(energy[peak]),
                             phase_velocity_m_s=float(100*energy[peak]/(.6582119569*k)) if peak else None,
                             velocity_half_bin_m_s=100*spacing/(2*.6582119569*k),
                             Hann_ENBW_meV=1.5*spacing,unresolved_DC_peak=bool(not peak),
                             interpretation='Dominant finite-q Pd velocity bin, not branch fit or q-to-zero elastic sound'))
    with (directory/'finite-q-acoustic.csv').open('w') as out:
        if rows:
            w=csv.DictWriter(out,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    return rows


def temperatures(native,species,dt_ps):
    mass=MASS[np.asarray(species)-1];m=mass.sum();n=len(mass)
    coefficient=1e-6/EV_A2_AMU_TO_FS2
    rows=[]
    for h in frames(native):
        if h['step']==0:continue
        if h['columns']!=['id','vx','vy','vz'] or not np.array_equal(h['data'][:,0],np.arange(1,n+1)):
            raise ValueError('Kinetic readout requires the complete sorted native cohort')
        v=h['data'][:,1:4];v2=np.einsum('ij,ij->i',v,v)
        mv=np.einsum('i,ij->j',mass,v)
        total=coefficient*(mass@v2-mv@mv/m)/((3*n-3)*KB)
        partial=[]
        for sp in (1,2):
            take=np.asarray(species)==sp;count=int(take.sum())
            partial.append(float(coefficient*(mass[take]@v2[take])/(3*count*KB)) if count else None)
        rows.append(dict(step=h['step'],time_ps=h['step']*dt_ps,global_COM_corrected_K=float(total),Pd_raw_3N_K=partial[0],D_raw_3N_K=partial[1]))
    return rows


def report(directory):
    directory=Path(directory).resolve()
    meta=json.loads((directory/'stream-metadata.json').read_text())
    record=json.loads((directory/'native-run.json').read_text())
    if not record.get('completed'):raise ValueError('No complete native physical record to report')
    species=np.load(directory/'sites.npz')['species']
    for name in ('thermal.data','final.data'):
        require_native_isotopes(directory/name,D_present=bool(np.any(species==2)))
    rows=temperatures(directory/'velocity.bin',species,meta['dt_ps'])
    with (directory/'kinetic-temperature.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    block_frames=max(1,round(2.048/meta['frame_dt_ps']))
    kinetic={key:block_summary([r[key] if r[key] is not None else np.nan for r in rows],block_frames)
             for key in ('global_COM_corrected_K','Pd_raw_3N_K','D_raw_3N_K')}
    blocking=kinetic_correlations(rows,meta['frame_dt_ps'],directory)
    nPd=int(np.count_nonzero(species==1));nD=int(np.count_nonzero(species==2))
    cell=np.asarray(meta['cell_A']);volume=float(np.linalg.det(cell))
    density=float(MASS[species-1].sum()*1.66053906660e-27/(volume*1e-30))
    with (directory/'spatial/nearest-tail.csv').open() as f:spatial_rows=list(csv.DictReader(f))
    clock=np.array([float(r['frame'])*meta['dt_ps'] for r in spatial_rows])
    spacing=float(np.diff(clock).min()) if len(clock)>1 else None
    spatial_blocks=max(1,round(2.048/spacing)) if spacing else len(spatial_rows)
    spatial_statistics={}
    for key in ('site_MSD_A2','site_fraction_r_gt_048','site_fraction_r_gt_080'):
        values=[float(r[key]) if r.get(key) else np.nan for r in spatial_rows]
        spatial_statistics[key]=block_summary(values,spatial_blocks)
    summary=dict(case=meta['case'],force_law=meta['force_law'],model_sha256=meta['model_sha256'],
                 loading=nD/nPd,Pd_atoms=nPd,D_atoms=nD,pbc=meta['pbc'],cell_A=cell.tolist(),density_kg_m3=density,
                 a_last_half_NPT_A=record['a_last_half_A'],NPT_mean_temperature_K=record['T_last_half_K'],
                 NPT_mean_pressure_GPa=record['p_last_half_GPa'],production_ps=meta['production_ps'],
                 spectral_bin_meV=4.135667696/(meta['segment_frames']*meta['frame_dt_ps']),
                 spectral_nonoverlap_windows=meta['expected_segments'],kinetic=kinetic,spatial=spatial_statistics,
                 kinetic_blocking_curve=blocking,
                 canonical_instantaneous_species_scale_K={'Pd':float(300*np.sqrt(2/(3*nPd))),'D':float(300*np.sqrt(2/(3*nD))) if nD else None},
                 uncertainty_scope='Approximate nonoverlapping ~2.048ps time-block SE, not a confidence enclosure. Does not include quenched-cohort, volume, force-model or quantum errors; two blocks do not establish convergence.',
                 quantum_scope='Classical NVE velocities and static classical coordinate moments; not fictitious PIMD velocities or quantum dynamics')
    from spectra import plot,consume
    with np.load(directory/'spectrum.npz',allow_pickle=False) as source:compact={k:source[k] for k in source.files}
    energy=compact['energy_meV']
    summary['DOS_above_105meV_fraction']={sp:float(d[energy>105].sum()/d.sum()) if d.sum()>0 else None for sp,d in zip(('Pd','D'),compact['dos'])}
    summary['finite_q_acoustic']=acoustic_bins(compact,meta,directory)
    (directory/'material-result.json').write_text(json.dumps(summary,indent=2)+'\n')
    info=json.loads(str(compact['summary']))
    info['temperature_K']=kinetic['global_COM_corrected_K']['mean'];info['case']+=' (classical NVE)'
    compact['summary']=np.array(json.dumps(info))
    refs=json.loads(str(compact['reference_rows']))
    for row in refs:
        row['model_temperature_target_K']=row.get('model_temperature_K')
        row['model_temperature_K']=info['temperature_K'];row['model_temperature_kind']='observed native COM-corrected kinetic mean'
    compact['reference_rows']=np.array(json.dumps(refs))
    consume(compact,directory/'material');plot(compact,directory/'material')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    figure,axis=plt.subplots(figsize=(6.5,3.6),layout='constrained')
    for sp,power in zip(('Pd','D'),compact['dos']):
        if power.sum()>0:axis.plot(energy,power/(power.sum()*energy[1]),label=sp)
    axis.set(xlabel='Energy (meV)',ylabel='Full-band velocity DOS (meV⁻¹)',xlim=(0,float(energy[-1])))
    axis.legend();axis.set_title(meta['case']+' — calculated full band, no measured DOS',fontsize=9)
    figure.savefig(directory/'material-full-dos.png',dpi=140);plt.close(figure)
    with np.load(directory/'spatial/spatial-reduced.npz',allow_pickle=False) as s:
        edges=s['nearest_edges_A'];counts=s['nearest_counts'];per_frame=s['nearest_by_frame']
    fig,axes=plt.subplots(1,2,figsize=(9,3.6),layout='constrained')
    display_radius=12.
    if nD>1:
        cdf=np.cumsum(counts)/(nD*len(spatial_rows))
        ix=min(int(np.searchsorted(cdf,.99)),len(edges)-3)
        display_radius=max(12.,float(edges[ix+1]))
        axes[0].step(edges[1:-1],cdf[:-1],where='post',label='actual trajectory')
        nblock=len(per_frame)//spatial_blocks
        if nblock>1:
            bc=per_frame[:nblock*spatial_blocks].reshape(nblock,spatial_blocks,-1).sum(axis=1)
            bc=np.cumsum(bc,axis=1)/(nD*spatial_blocks)
            se=bc.std(axis=0,ddof=1)/np.sqrt(nblock)
            axes[0].fill_between(edges[1:-1],np.maximum(0,cdf[:-1]-se[:-1]),np.minimum(1,cdf[:-1]+se[:-1]),alpha=.25,label='time-block SE only')
    else:
        axes[0].text(.5,.5,'Fewer than two D: nearest distance undefined',ha='center',transform=axes[0].transAxes)
    if nD:
        msd=np.array([float(r['site_MSD_A2']) for r in spatial_rows])
        axes[1].plot(clock,np.sqrt(msd))
    else:
        axes[1].text(.5,.5,'No D: spread undefined',ha='center',transform=axes[1].transAxes)
    axes[0].set(xlabel='D–D nearest distance (Å)',ylabel='Directed-atom empirical CDF',xlim=(0,display_radius),ylim=(0,1))
    axes[1].set(xlabel='Native production time (ps)',ylabel='Site-reference RMS (Å)')
    axes[0].legend(fontsize=7) if nD>1 else None
    fig.suptitle(meta['case']+' — classical finite-volume record, not convergence proof',fontsize=10)
    fig.savefig(directory/'material-spatial.png',dpi=140);plt.close(fig)
    print(json.dumps(summary,indent=2))
    return summary


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--run',required=True,type=Path)
    report(p.parse_args().run)
