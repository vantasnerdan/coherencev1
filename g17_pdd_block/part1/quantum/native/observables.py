"""D-D nearest tails and position spread from actual native target coordinates.

No force law or surrogate trajectory lives here. PIMD bead coordinates sample
spatial equilibrium; they are never read as dynamical close-approach events.
"""
from __future__ import annotations
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from trajectory import frames


class SpatialReadout:
    def __init__(self,species,reference,cell,edges=None,kind='native classical coordinate samples',pbc=(True,True,False)):
        self.selection=np.asarray(species)==2
        self.reference=np.asarray(reference)[self.selection]
        self.cell=np.asarray(cell)
        self.pbc=np.asarray(pbc,dtype=bool)
        self.kind=kind
        self.edges=np.linspace(0,6,301) if edges is None else np.asarray(edges)
        radius=np.linalg.norm(np.diag(self.cell)*np.where(self.pbc,.5,1.))
        self.nearest_edges=np.r_[self.edges,np.geomspace(self.edges[-1],max(self.edges[-1]*1.0001,radius),129)[1:],np.inf]
        self.nearest_counts=np.zeros(len(self.nearest_edges)-1,dtype=np.int64)
        self.pair_counts=np.zeros(len(self.edges)-1,dtype=np.int64)
        self.sum=np.zeros_like(self.reference)
        self.sum_square=np.zeros_like(self.reference)
        self.nframes=0
        self.rows=[]
        self.nearest_by_frame=[]

    def add(self,xyz,label):
        q=np.asarray(xyz)[self.selection].copy();n=len(q)
        if not n:
            self.rows.append(dict(frame=label,D_atoms=0,minimum_A=None))
            self.nearest_by_frame.append(np.zeros_like(self.nearest_counts))
            self.nframes+=1;return
        lengths=np.diag(self.cell);lx,ly=lengths[:2]
        for axis in np.flatnonzero(self.pbc):q[:,axis]%=lengths[axis]
        treeq=q.copy();box=lengths.copy()
        if not self.pbc[2]:
            # A fictitious z period > twice every z separation preserves the
            # nonperiodic slab distance, unlike the fully periodic bulk branch.
            zmin=q[:,2].min();zspan=np.ptp(q[:,2]);box[2]=2*zspan+max(lx,ly)+1
            treeq[:,2]-=zmin
        tree=cKDTree(treeq,boxsize=box)
        nearest=tree.query(treeq,k=2,workers=1)[0][:,1] if n>1 else np.array([np.inf])
        finite=nearest[np.isfinite(nearest)]
        histogram=np.histogram(finite,self.nearest_edges)[0]
        self.nearest_counts+=histogram;self.nearest_by_frame.append(histogram)
        # Disjoint bins avoid repeating a large dual-tree traversal per edge.
        # Self counts are removed, but a distinct coincident pair is retained.
        binned=tree.count_neighbors(tree,self.edges,cumulative=False)
        zero=np.searchsorted(self.edges,0,side='left')
        if zero<len(binned):binned[zero]-=n
        pair=binned[1:].copy()
        if self.edges[0]==0:pair[0]+=binned[0]
        self.pair_counts+=pair//2
        disp=q-self.reference
        for axis in np.flatnonzero(self.pbc):
            disp[:,axis]-=lengths[axis]*np.rint(disp[:,axis]/lengths[axis])
        self.sum+=disp;self.sum_square+=disp*disp
        self.nframes+=1
        quantiles=np.quantile(finite,[0,.000001,.0001,.01,.5]).tolist() if len(finite) else [None]*5
        r2=np.einsum('ij,ij->i',disp,disp)
        msd=float(r2.mean())
        self.rows.append(dict(frame=label,D_atoms=n,minimum_A=quantiles[0],
                              q1e_6_A=quantiles[1],q1e_4_A=quantiles[2],
                              q01_A=quantiles[3],median_A=quantiles[4],
                              below_2A=int(np.count_nonzero(nearest<2)),
                              below_1_6A=int(np.count_nonzero(nearest<1.6)),
                              site_MSD_A2=msd,site_rms_A=float(np.sqrt(msd)),
                              site_fraction_r_gt_048=float(np.mean(r2>.48**2)),
                              site_fraction_r_gt_080=float(np.mean(r2>.80**2))))

    def save(self,out):
        out=Path(out);out.mkdir(parents=True,exist_ok=True)
        n=len(self.reference)
        mean=self.sum/max(1,self.nframes)
        second=self.sum_square/max(1,self.nframes)
        # Roundoff-only cancellation can be slightly negative; expose its
        # magnitude before taking the RMS, never hide a physical denominator.
        variance=second-mean*mean
        rounding_defect=float(max(0.,-variance.min())) if variance.size else 0.
        np.savez_compressed(out/'spatial-reduced.npz',pair_edges_A=self.edges,nearest_edges_A=self.nearest_edges,
                            nearest_counts=self.nearest_counts,pair_counts=self.pair_counts,
                            nearest_by_frame=np.asarray(self.nearest_by_frame),
                            coordinate_frame_labels=np.asarray([str(r['frame']) for r in self.rows]),
                            mean_displacement_A=mean,second_displacement_A2=second,
                            reference_D_xyz_A=self.reference,frames=self.nframes)
        keys=list(dict.fromkeys(k for row in self.rows for k in row))
        with (out/'nearest-tail.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(self.rows)
        summary=dict(D_atoms=n,coordinate_frames=self.nframes,
                     site_referenced_MSD_A2=float(np.mean(np.sum(second,axis=1))) if n else None,
                     site_referenced_rms_A=float(np.sqrt(np.mean(np.sum(second,axis=1)))) if n else None,
                     centered_coordinate_rms_A=float(np.sqrt(np.mean(np.sum(np.maximum(variance,0),axis=1)))) if n and self.nframes>1 else None,
                     negative_variance_roundoff_A2=rounding_defect,
                     nearest_denominator='one nearest distance per D atom per coordinate frame; directed by distinct tracked atom ID',
                     nearest_histogram_exposure=n*self.nframes,
                     finite_nearest_observations=int(self.nearest_counts.sum()),pbc=self.pbc.tolist(),
                     pair_denominator='unordered D-D pairs within 0–6 Angstrom; first bin includes zero, other bins (lo,hi]; no density-derived g(r)',
                     coordinate_interpretation=self.kind,
                     zero_count_interpretation='An observed zero is not a zero-probability or unobserved-tail bound')
        (out/'spatial-summary.json').write_text(json.dumps(summary,indent=2)+'\n')
        return summary


def native(native,sites,out):
    s=np.load(sites)
    readout=SpatialReadout(s['species'],s['site_xyz'],s['cell_A'],pbc=s.get('pbc',[True,True,False]))
    for h in frames(native):
        names=h['columns']
        if names is None: raise ValueError('Native position column names are required')
        data=h['data'];ids=data[:,names.index('id')].astype(np.int64)-1
        if not np.array_equal(np.sort(ids),np.arange(len(s['id']))): raise ValueError('Coordinate IDs are not complete')
        xyz=np.empty((len(ids),3))
        xyz[ids]=data[:,[names.index(c) for c in ('x','y','z')]]
        readout.add(xyz,int(h['step']))
    return readout.save(out)


def native_D(native_path,sites,out,frame_stride=1000,first_step=None,last_step=None):
    """Read the exact permanent native D-ID subset, retaining the actual clock."""
    if frame_stride<=0:raise ValueError('D coordinate stride must be positive')
    with np.load(sites,allow_pickle=False) as source:
        species=source['species'];full_ids=source['id'];take=species==2
        ids=full_ids[take];reference=source['site_xyz'][take]
        cell=source['cell_A'];pbc=source.get('pbc',np.array([True,True,False]))
    readout=SpatialReadout(np.full(len(ids),2,dtype=np.uint8),reference,cell,pbc=pbc,
                           kind='retained native D-only sampled configurations; not resolved collision events')
    observed=[]
    for h in frames(native_path):
        if h['columns']!=['id','x','y','z'] or not np.array_equal(h['data'][:,0],ids):
            raise ValueError('D coordinate stream differs from the permanent complete-registry ID subset')
        axes=3 if pbc[2] else 2
        if not np.array_equal(np.all(h['boundary']==0,axis=1),pbc):
            raise ValueError('D coordinate native PBC differs from its complete registry')
        if np.any(h['tilt_A']) or not np.allclose(np.diff(h['bounds_A'],axis=1)[:axes,0],np.diag(cell)[:axes],rtol=0,atol=1e-9):
            raise ValueError('D coordinate native periodic cell differs from its physical registry')
        step=int(h['step'])
        if first_step is None:
            if step not in (0,frame_stride):raise ValueError('Unexpected first D coordinate step')
            first_step=step
        if step!=first_step+len(observed)*frame_stride:raise ValueError('D coordinate clock has a gap or overlap')
        readout.add(h['data'][:,1:4],step);observed.append(step)
        if len(observed)==1:first_bounds=h['bounds_A'].tolist()
        final_bounds=h['bounds_A'].tolist()
    if not observed or (last_step is not None and observed[-1]!=last_step):
        raise ValueError('D coordinate EOF does not cover the declared sampling clock')
    result=readout.save(out)
    result.update(native_D_only=True,complete_registry_atoms=len(full_ids),first_native_step=observed[0],
                  last_native_step=observed[-1],native_coordinate_stride_steps=frame_stride,
                  boundary_step_zero_present=observed[0]==0,
                  native_periodic_cell_checked=True,first_native_force_bounds_A=first_bounds,
                  last_native_force_bounds_A=final_bounds)
    (Path(out)/'spatial-summary.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


def xyz_frames(path):
    with Path(path).open() as f:
        while True:
            line=f.readline()
            if not line:return
            n=int(line);comment=f.readline()
            xyz=np.empty((n,3));symbols=[]
            for i in range(n):
                row=f.readline().split()
                if len(row)<4:raise EOFError('Truncated native i-PI XYZ frame')
                symbols.append(row[0]);xyz[i]=list(map(float,row[1:4]))
            yield xyz,symbols,comment


def pimd(directory,sites,out,burn_in_frames=0):
    directory=Path(directory);s=np.load(sites)
    m=json.loads((directory/'quantum-input.json').read_text())
    translation=np.asarray(m['ipi_to_original_translation_A'])
    files=sorted(directory.glob('pimd.beads_*.xyz'))
    if len(files)!=m['beads']: raise ValueError('Missing physical ring-polymer bead file')
    streams=[iter(xyz_frames(p)) for p in files]
    readout=SpatialReadout(s['species'],s['site_xyz'],s['cell_A'],pbc=m['pbc'],
                          kind='PIMD equal-imaginary-time bead coordinates; not physical collision events')
    bead_rg=[];frame=0;centroid_sum=np.zeros_like(readout.reference);centroid_square=np.zeros_like(readout.reference)
    while True:
        batch=[next(st,None) for st in streams]
        if all(b is None for b in batch):break
        if any(b is None for b in batch):raise ValueError('Bead trajectory lengths differ')
        coordinates=np.array([b[0] for b in batch])+translation
        if len(coordinates[0])!=len(s['id']):raise ValueError('PIMD and native target atom counts differ')
        if frame>=burn_in_frames:
            # Unwrap around bead zero in every physically periodic direction.
            for d in np.flatnonzero(m['pbc']):
                L=s['cell_A'][d,d]
                delta=coordinates[:,:,d]-coordinates[0,:,d]
                coordinates[:,:,d]-=L*np.rint(delta/L)
            centroid=coordinates.mean(axis=0)
            d=coordinates[:,s['species']==2]-centroid[s['species']==2]
            if d.size:
                bead_rg.append(float(np.mean(np.sum(d*d,axis=2))))
            for b,q in enumerate(coordinates):readout.add(q,f'{frame}:bead{b}')
            cd=centroid[s['species']==2]-readout.reference
            for axis in np.flatnonzero(m['pbc']):
                L=s['cell_A'][axis,axis];cd[:,axis]-=L*np.rint(cd[:,axis]/L)
            centroid_sum+=cd;centroid_square+=cd*cd
        frame+=1
    result=readout.save(out)
    result.update(beads=m['beads'],discarded_initial_coordinate_frames=burn_in_frames,
                  retained_time_frames=frame-burn_in_frames,
                  quantum_bead_rms_about_centroid_A=float(np.sqrt(np.mean(bead_rg))) if bead_rg else None)
    nt=frame-burn_in_frames
    if nt>1 and len(readout.reference):
        v=centroid_square/nt-(centroid_sum/nt)**2
        result['centroid_temporal_centered_rms_A']=float(np.sqrt(np.mean(np.sum(np.maximum(v,0),axis=1))))
    else:
        result['centroid_temporal_centered_rms_A']=None
    (Path(out)/'spatial-summary.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sites',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    source=p.add_mutually_exclusive_group(required=True)
    source.add_argument('--native',type=Path);source.add_argument('--pimd',type=Path)
    source.add_argument('--native-D',type=Path)
    p.add_argument('--burn-in-frames',type=int,default=0)
    p.add_argument('--frame-stride',type=int,default=1000)
    p.add_argument('--first-step',type=int);p.add_argument('--last-step',type=int)
    a=p.parse_args()
    if a.native_D:result=native_D(a.native_D,a.sites,a.out,a.frame_stride,a.first_step,a.last_step)
    elif a.native:result=native(a.native,a.sites,a.out)
    else:result=pimd(a.pimd,a.sites,a.out,a.burn_in_frames)
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
