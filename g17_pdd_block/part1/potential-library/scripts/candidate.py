"""Native G17 potentials; chemical H type carries the deuterium mass."""
from hashlib import file_digest
import os
from pathlib import Path

from ase.calculators.lammpsrun import LAMMPS

MODELS = {
    'ace-d3': ('pdH_D3.yaml', 'ab6a56f93d2e89570825930299f20174b2251bd177e7d76840066bc396037705', 'pace product'),
    'zhou': ('PdH_Zhou_June29_2007_2.set', 'bd816b2f8510b1642671afd0dd15bc4590df2fb6ed3cce585b3f9ca7ae06e7b5', 'eam/alloy'),
}
D_MASS_U = 2.01410177812


def sha(path):
    with Path(path).open('rb') as f:
        return file_digest(f, 'sha256').hexdigest()


class Candidate(LAMMPS):
    def __init__(self, model, path):
        basename, identity, style = MODELS[model]
        path = Path(path).resolve()
        if path.is_dir():
            path /= basename
        if sha(path) != identity:
            raise ValueError(f'Wrong potential bytes for {model}: {path.name}')
        self.model_sha256 = identity
        super().__init__(command=os.environ['LAMMPS_COMMAND'], pair_style=style, pair_coeff=[f'* * "{path}" Pd H'],
                         specorder=['Pd', 'H'], masses=['1 106.42', f'2 {D_MASS_U}'])
