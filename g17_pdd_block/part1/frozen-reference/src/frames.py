"""Read Marvin’s authenticated Pd/D coupons without changing atom order or geometry."""
from hashlib import sha256
import json
from io import BytesIO

from ase import Atoms
import numpy as np

MANIFEST_SHA = 'b6bd984dca1abaf25b071314c65e0b5e1e0eb31f4d99aad3e0fea754db647e8a'
QUARTET = ('thermal-bulk','thermal-vacancy','matched-Pd-host','matched-Pd-vacancy-host')
CASES = (*QUARTET,'thermal-surface')
MODELS = {'eam':'eam','ace-d3':'ace_d3'}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def manifest(folder):
    raw = (folder/'frames.json').read_bytes()
    require(sha256(raw).hexdigest()==MANIFEST_SHA,'Not the admitted G17 frame manifest')
    return json.loads(raw)


def read_frame(folder, name, doc):
    raw = (folder/f'{name}.npz').read_bytes()
    h = sha256(raw).hexdigest()
    cohort = doc['cohorts'][name]
    require(h==cohort['npz_sha256'], f'Wrong frame bytes: {name}')
    with np.load(BytesIO(raw),allow_pickle=False) as data:
        frame = {k:data[k] for k in data.files}
    s = frame['species']
    count = cohort['atoms']
    ids = frame['source_native_id']
    x = frame['xyz_A']
    require(s.shape==ids.shape==(count,) and len(np.unique(ids))==count
            and np.sum(s==1)==cohort['Pd'] and np.sum(s==2)==cohort['D']
            and np.array_equal(frame['masses_u'],np.where(s==1,106.42,2.01410177812))
            and x.shape==(count,3) and np.isfinite(x).all()
            and np.array_equal(frame['cell_A'],cohort['cell_A']) and np.array_equal(frame['pbc'],cohort['pbc'])
            and str(frame['source_sha256'])==doc['provenance']['source_sha256'], f'Mismatched frame order or geometry: {name}')
    for label, key in MODELS.items():
        f = frame[f'{key}_force_eV_A']
        require(f.shape==(count,3) and np.isfinite(f).all() and np.isfinite(frame[f'{key}_energy_eV'])
                and str(frame[f'{key}_model_sha256'])==doc['models'][label]['sha256']
                and float(frame[f'{key}_energy_eV'])==cohort['raw_energy_eV'][label], f'Mismatched candidate output: {name}/{label}')
    atoms = Atoms(numbers=np.where(s==1,46,1),positions=x,cell=frame['cell_A'],pbc=frame['pbc'],masses=frame['masses_u'])
    return atoms, frame, dict(file=f'{name}.npz',sha256=h,bytes=len(raw))


def shared_indices(full, variant):
    lookup = {int(tag):i for i,tag in enumerate(full['source_native_id'])}
    common = np.array([lookup[int(tag)] for tag in variant['source_native_id']])
    require(np.array_equal(full['xyz_A'][common],variant['xyz_A'])
            and np.array_equal(full['species'][common],variant['species'])
            and np.array_equal(full['source_site_id'][common],variant['source_site_id'])
            and np.array_equal(full['cell_A'],variant['cell_A']) and np.array_equal(full['pbc'],variant['pbc']),
            'Missing exact matched coordinates on the common stable IDs')
    return common


def write_json(path, value):
    temp = path.with_suffix('.tmp')
    with temp.open('x') as out:
        json.dump(value,out,indent=2,allow_nan=False)
        out.write('\n')
    temp.rename(path)
