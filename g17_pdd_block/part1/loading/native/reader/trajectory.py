"""Read native 2025 LAMMPS custom binary dumps without inventing missing frames.

The float32 velocity product preserves actual frame cadence, IDs and box. The
native files remain scientific evidence; this module never computes forces.
"""
from __future__ import annotations
import argparse
import json
import struct
from pathlib import Path
import numpy as np
from model import HERE, sha256


def _one(stream,fmt):
    n=struct.calcsize(fmt);raw=stream.read(n)
    if len(raw)!=n: raise EOFError('Truncated native LAMMPS binary dump')
    return struct.unpack('<'+fmt,raw)


def _text(stream):
    n,=_one(stream,'i')
    if n<0 or n>100000: raise ValueError('Invalid native header string length')
    raw=stream.read(n)
    if len(raw)!=n: raise EOFError('Truncated native header string')
    return raw.decode('ascii')


def frames(path,read_data=True):
    """Yield complete real frames, rejecting missing/partial chunks.

    The installed x86-64 LAMMPS uses 64-bit bigint and little-endian native
    binary. Unsupported triclinic-general headers are rejected, not guessed.
    """
    with Path(path).open('rb') as stream:
        while True:
            begin=stream.tell() if stream.seekable() else None
            first=stream.read(8)
            if not first: return
            if len(first)!=8: raise EOFError('Partial frame marker')
            marker,=struct.unpack('<q',first)
            version=0;columns=None;units=None;time_ps=None
            if marker<0:
                magic=stream.read(-marker)
                if magic!=b'DUMPCUSTOM': raise ValueError('Not a native DUMPCUSTOM binary dump')
                endian,version=_one(stream,'ii')
                step,=_one(stream,'q')
            else:
                step=marker
            n,=_one(stream,'q');triclinic,=_one(stream,'i')
            boundary=np.asarray(_one(stream,'6i')).reshape(3,2)
            bounds=np.asarray(_one(stream,'6d')).reshape(3,2)
            if triclinic==1:
                tilt=np.asarray(_one(stream,'3d'))
            elif triclinic==0:
                tilt=np.zeros(3)
            else:
                raise ValueError('Triclinic-general dump needs a different header')
            ncol,=_one(stream,'i')
            if version>=2:
                units=_text(stream)
                flag,=_one(stream,'c')
                if flag!=b'\0': time_ps,=_one(stream,'d')
                columns=_text(stream).split()
            chunks,=_one(stream,'i')
            data=np.empty((n,ncol)) if read_data else None
            count=0
            for _ in range(chunks):
                nvalue,=_one(stream,'i')
                if nvalue<0 or nvalue%ncol: raise ValueError('Invalid native rank chunk size')
                rows=nvalue//ncol
                if count+rows>n: raise ValueError('Rank chunks exceed frame atom count')
                if read_data:
                    target=memoryview(data[count:count+rows]).cast('B')
                    read=0
                    while read<len(target):
                        got=stream.readinto(target[read:])
                        if not got: raise EOFError('Partial native atom chunk')
                        read+=got
                else:
                    stream.seek(8*nvalue,1)
                    if stream.tell()>Path(path).stat().st_size: raise EOFError('Partial native atom chunk')
                count+=rows
            if count!=n: raise ValueError('Rank chunks do not cover every atom')
            yield dict(step=step,atoms=n,bounds_A=bounds,boundary=boundary,tilt_A=tilt,
                       columns=columns,units=units,time_ps=time_ps,data=data,
                       byte_start=begin,byte_end=stream.tell() if begin is not None else None)


def spectral_reference(sites_path,metadata,header,directory):
    """Register physical occupied lattice, never the empty z padding."""
    directory=Path(directory)
    with np.load(sites_path,allow_pickle=False) as source:
        saved={key:source[key] for key in source.files}
    m=dict(metadata)
    actual=np.diag(np.diff(header['bounds_A'],axis=1).ravel())
    initial=saved['cell_A']
    scale=np.diag(actual)/np.diag(initial)
    origin=header['bounds_A'][:,0].copy()
    m['velocity_cell_A']=actual.tolist()
    m['velocity_box_origin_A']=origin.tolist()
    if not m.get('pbc',[True,True,False])[2]:
        scale[2]=1.;origin[2]=0.
        reference=directory/'production-reference.bin'
        if reference.exists():
            h=next(frames(reference))
            data=h['data']
            if h['columns']!=['id','type','x','y','z','fx','fy','fz']:
                raise ValueError('Unknown physical registration frame')
            if not np.array_equal(data[:,0],saved['id']):
                raise ValueError('Registration frame and immutable IDs differ')
            pd=saved['species']==1
            old=saved['site_xyz'][pd,2];new=data[pd,4]
            oldmean=float(old.mean());newmean=float(new.mean())
            variance=float(old@old/len(old)-oldmean*oldmean)
            scale[2]=float((old@new/len(old)-oldmean*newmean)/variance)
            if scale[2]<=0: raise ValueError('Occupied normal lattice reversed')
            origin[2]=newmean-scale[2]*oldmean
            m['normal_registration']='Least-squares affine fit to the same Pd IDs after mobile relaxation; residual includes thermal/nonuniform strain'
            m['normal_registration_scale']=float(scale[2])
            m['normal_registration_rms_A']=float(np.sqrt(np.mean((new-(scale[2]*old+origin[2]))**2)))
        elif m.get('require_relaxed_reference'):
            raise ValueError('Missing actual relaxed physical registration frame')
    saved['site_xyz']=saved['site_xyz']*scale+origin
    saved['cell_A']=np.diag(np.diag(initial)*scale)
    saved['pbc']=np.asarray(m['pbc'],dtype=bool)
    m['cell_A']=saved['cell_A'].tolist();m['cell_origin_A']=origin.tolist()
    bounds=directory/'production-bounds.txt'
    if bounds.exists():
        top,back,guard=np.loadtxt(bounds)
        m.update(physical_top_A=float(top),physical_back_A=float(back),
                 guard_start_z_A=float(guard),physical_occupied_span_A=float(back-top))
    damped=directory/'damped-ids.txt'
    if damped.exists():
        ids=np.loadtxt(damped,skiprows=9,dtype=np.int64,ndmin=1)
        if len(ids) and (ids.min()<1 or ids.max()>len(saved['id'])):
            raise ValueError('Damped group contains an unknown native ID')
        saved['damped']=np.zeros(len(saved['id']),dtype=bool)
        saved['damped'][ids-1]=True
    target=directory/'spectral-sites.npz'
    np.savez_compressed(target,**saved)
    return m,target


def velocity_product(native,out,dt_ps,sites_path,metadata_path=None):
    headers=list(frames(native,read_data=False))
    if not headers: raise ValueError('Empty native trajectory')
    steps=np.array([h['step'] for h in headers]);n=headers[0]['atoms']
    if len(steps)>1 and (np.diff(steps)<=0).any(): raise ValueError('Non-increasing native frame times')
    if len(steps)>2 and np.ptp(np.diff(steps))!=0: raise ValueError('Nonuniform native trajectory cadence')
    velocity=np.lib.format.open_memmap(out,mode='w+',dtype=np.float32,shape=(len(headers),n,3))
    species_site=np.load(sites_path)
    if len(species_site['id'])!=n: raise ValueError('Trajectory and immutable sites differ in atom count')
    first_ids=None
    for frame,h in enumerate(frames(native)):
        if h['columns'] not in (None,['id','vx','vy','vz']): raise ValueError('Not a velocity-only native dump')
        data=h['data'];ids=data[:,0].astype(np.int64)
        if frame==0:
            if not np.array_equal(np.sort(ids),np.arange(1,n+1)): raise ValueError('ID map is not a bijection')
            first_ids=ids
        elif not np.array_equal(ids,first_ids):
            if not np.array_equal(np.sort(ids),np.arange(1,n+1)): raise ValueError('Native frame lost or duplicated an ID')
        velocity[frame,ids-1]=data[:,1:4]
    velocity.flush()
    m=json.loads(Path(metadata_path).read_text()) if metadata_path else {}
    m.update(frames=len(headers),atoms=n,frame_dt_ps=float((steps[1]-steps[0])*dt_ps) if len(steps)>1 else None,
             frame_stride=int(steps[1]-steps[0]) if len(steps)>1 else None,
             velocity_unit='A/ps',velocity_dtype='float32',velocity_shape=[len(headers),n,3],
             native_first_step=int(steps[0]),native_last_step=int(steps[-1]),
             velocity_cell_A=np.diag(np.diff(headers[0]['bounds_A'],axis=1).ravel()).tolist(),
             velocity_box_origin_A=headers[0]['bounds_A'][:,0].tolist(),
             native_velocity_sha256=sha256(native))
    m,target=spectral_reference(sites_path,m,headers[0],Path(native).parent)
    Path(out).with_suffix('.json').write_text(json.dumps(m,indent=2)+'\n')
    return m


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('native',type=Path);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--sites',type=Path,required=True);p.add_argument('--metadata',type=Path)
    p.add_argument('--dt-ps',type=float,default=.0005)
    a=p.parse_args()
    print(json.dumps(velocity_product(a.native,a.out,a.dt_ps,a.sites,a.metadata),indent=2))


if __name__=='__main__': main()
