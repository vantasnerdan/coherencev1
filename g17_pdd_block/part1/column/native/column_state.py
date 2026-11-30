"""SHA-bound column generations and the unchanged raw all-q reduction state.

A DONE marker is written last. Stages without it are never resume candidates.
Filesystem fsync is not represented as Google Drive server acknowledgement.
"""
from __future__ import annotations
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import time
import uuid
import numpy as np
from model import sha256
import spectra


def json_bytes(value):
    return (json.dumps(value,sort_keys=True,indent=2)+'\n').encode()


def sync_dir(path):
    descriptor=os.open(path,os.O_RDONLY|os.O_DIRECTORY)
    try:os.fsync(descriptor)
    finally:os.close(descriptor)


def write_json(path,value):
    with Path(path).open('wb') as target:
        target.write(json_bytes(value));target.flush();os.fsync(target.fileno())


def file_hash(path,deadline=None):
    digest=hashlib.sha256()
    with Path(path).open('rb') as source:
        while chunk:=source.read(8<<20):
            if deadline is not None and time.monotonic()>=deadline:
                raise TimeoutError('Checkpoint I/O wall bound reached; no new DONE')
            digest.update(chunk)
    return digest.hexdigest()


def copy_closed(source,target,deadline=None):
    """Hash while staging; independent closed destination readback before publish."""
    digest=hashlib.sha256();target=Path(target);target.parent.mkdir(parents=True,exist_ok=True)
    with Path(source).open('rb') as src,target.open('xb') as dst:
        while chunk:=src.read(8<<20):
            if deadline is not None and time.monotonic()>=deadline:
                raise TimeoutError('Checkpoint staging wall bound reached; predecessor retained')
            digest.update(chunk);dst.write(chunk)
        dst.flush();os.fsync(dst.fileno())
    actual=digest.hexdigest()
    if file_hash(target,deadline)!=actual:raise IOError(f'Closed checkpoint readback differs: {target}')
    target.chmod(0o444)
    return {'sha256':actual,'size':target.stat().st_size}


class Generations:
    def __init__(self,root,binding,remote_verifier=None,require_remote=False,deadline=None):
        self.root=Path(root).resolve();self.root.mkdir(parents=True,exist_ok=True)
        self.binding=binding;self.verifier=remote_verifier;self.require_remote=require_remote
        self.deadline=deadline
        if require_remote and not remote_verifier:
            raise ValueError('Drive/server durability needs a run-agent verifier; mount fsync is not that proof')

    def validate(self,directory):
        directory=Path(directory)
        done=json.loads((directory/'DONE.json').read_text())
        if sha256(directory/'manifest.json')!=done['manifest_sha256']:
            raise ValueError('Published checkpoint manifest hash differs')
        m=json.loads((directory/'manifest.json').read_text())
        if m['binding']!=self.binding:raise ValueError('Checkpoint physics/runtime identity differs')
        if self.require_remote and not done.get('server_verified'):
            raise ValueError('Generation has no independently observed server durability')
        for name,identity in m['files'].items():
            p=directory/name
            if p.stat().st_size!=identity['size'] or sha256(p)!=identity['sha256']:
                raise ValueError(f'Published checkpoint file differs: {p}')
        for item in m['history']:
            p=self.root/item['object']
            if p.stat().st_size!=item['size'] or sha256(p)!=item['sha256']:
                raise ValueError(f'Committed output cursor/object differs: {p}')
        return m

    def latest(self):
        candidates=sorted(p for p in self.root.glob('generation-*') if (p/'DONE.json').is_file())
        if not candidates:return None,None
        p=candidates[-1]
        return p,self.validate(p)

    def object(self,path,kind,cursor):
        path=Path(path);digest=sha256(path);relative=f'objects/{digest}'
        target=self.root/relative
        if not target.exists():copy_closed(path,target,self.deadline);sync_dir(target.parent)
        return {'object':relative,'sha256':digest,'size':path.stat().st_size,
                'kind':kind,'cursor':cursor,'original_name':path.name}

    def commit(self,state,files,history,previous=None,*,fault_before_done=False):
        number=0 if previous is None else json.loads((Path(previous)/'manifest.json').read_text())['generation']+1
        stage=self.root/f'generation-{number:06d}-{uuid.uuid4().hex[:12]}'
        stage.mkdir()
        identities={name:copy_closed(path,stage/name,self.deadline) for name,path in files.items()}
        m={'format':'g17-column-state-v1','generation':number,'binding':self.binding,
           'previous':None if previous is None else Path(previous).name,
           'state':state,'files':identities,'history':history}
        write_json(stage/'manifest.json',m);sync_dir(stage)
        manifest_sha=sha256(stage/'manifest.json')
        server_verified=False
        if self.verifier:
            answer=subprocess.run([str(self.verifier),str(stage/'manifest.json')],check=True,
                                  capture_output=True,text=True,timeout=None if self.deadline is None else max(.01,self.deadline-time.monotonic()))
            proof=json.loads(answer.stdout)
            if proof.get('manifest_sha256')!=manifest_sha or proof.get('server_verified') is not True:
                raise ValueError('External server verifier did not acknowledge this exact generation')
            write_json(stage/'server-proof.json',proof);server_verified=True
        if self.require_remote and not server_verified:raise ValueError('No server acknowledgement; predecessor retained')
        if fault_before_done:raise InterruptedError('Injected failure after staging, before DONE; predecessor unchanged')
        write_json(stage/'DONE.json',{'manifest_sha256':manifest_sha,'server_verified':server_verified,
                                     'durability':'observed remote server' if server_verified else 'filesystem fsync and closed SHA readback only'})
        sync_dir(stage);sync_dir(self.root)
        # Only published known-owned strict predecessors are retired. On a
        # require-remote path, no new marker exists until the server verifier passes.
        published=sorted(p for p in self.root.glob('generation-*') if (p/'DONE.json').exists())
        for old in published[:-2]:
            om=json.loads((old/'manifest.json').read_text())
            if om['binding']==self.binding and om['state']['phase']!='prepared':shutil.rmtree(old)
        return stage,m


class Accumulator:
    """Raw float32 powers + float64 direct norm + all coherent complex samples."""
    def __init__(self,work,sites,metadata,n=512,taper=4,restore=None):
        self.work=Path(work);self.work.mkdir(parents=True,exist_ok=True)
        self.sites_path=Path(sites);self.sites=np.load(sites,allow_pickle=False)
        self.meta=dict(metadata);self.n=n;self.taper=taper
        self.shape,self.lattice,self.slots=spectra.registration(self.sites,self.meta,taper)
        self.extended,self.folded,self.basis=spectra.reciprocal(self.shape,self.lattice)
        self.window=np.square(np.sin(np.pi*np.arange(n)/n)).astype(np.float32)
        self.expected=np.zeros(2);self.steps=[];self.chunks=[]
        target=self.work/'powers.npy'
        if restore:
            shutil.copyfile(Path(restore)/'powers.npy',target)
            record=json.loads((Path(restore)/'reduction.json').read_text())
            if record['n']!=n or record['metadata']!=self.meta or record['taper']!=taper:
                raise ValueError('Saved spectral clock/registration differs')
            self.expected=np.asarray(record['direct_norm_sum'],dtype=float);self.steps=record['first_steps']
            axial=np.load(Path(restore)/'axial.npy',allow_pickle=False)
            self.chunks=[axial[:,i*n:(i+1)*n].copy() for i in range(len(self.steps))]
            self.powers=np.load(target,mmap_mode='r+',allow_pickle=False)
        else:
            self.powers=np.lib.format.open_memmap(target,mode='w+',dtype=np.float32,
                                                  shape=(2,n//2+1,len(self.folded),3))

    def add(self,path,first_step):
        stride=int(self.meta['frame_stride']);expected=8+len(self.steps)*self.n*stride
        if first_step!=expected:raise ValueError('Global velocity window repeated, missing or reordered')
        v=np.load(path,mmap_mode='r',allow_pickle=False)
        if v.dtype!=np.float32 or v.shape!=(self.n,len(self.sites['id']),3):
            raise ValueError('Wrong actual native velocity cohort/shape')
        axial=np.zeros((2,self.n,min(3,self.shape[2]),3),dtype=np.complex128)
        self.expected+=spectra.spectrum(v,self.slots,self.shape,self.extended,self.basis,
                                       self.window,float(self.meta['frame_dt_ps']),[0],self.powers,
                                       scratch=self.work,accumulated=len(self.steps),axial=axial)
        self.steps.append(first_step);self.chunks.append(axial);self.powers.flush()

    def files(self):
        self.powers.flush()
        np.save(self.work/'axial.npy',np.concatenate(self.chunks,axis=1),allow_pickle=False)
        write_json(self.work/'reduction.json',{'n':self.n,'taper':self.taper,'metadata':self.meta,
                   'first_steps':self.steps,'direct_norm_sum':self.expected.tolist(),
                   'normalization':'raw periodogram sum; divide by window count once, only in finalizer'})
        return {name:self.work/name for name in ('powers.npy','axial.npy','reduction.json')}

    def finalize(self,prefix,references):
        spectra.reduce_sed(None,self.sites,self.meta,Path(prefix),self.n,self.n,self.taper,references,
                           scratch=self.work,manifest=[],required_segments=len(self.steps),accumulator=self)
