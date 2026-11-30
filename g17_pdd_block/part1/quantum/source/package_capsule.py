#!/usr/bin/env python3
"""Package only this paper, with relative paths and payload SHA/byte identities.

Run after all paper edits: python3 source/package_capsule.py
No native engines, network operations or repository writes are performed.
"""
import gzip
import hashlib
import io
import json
from pathlib import Path
import tarfile


def main():
    root = Path(__file__).resolve().parents[1]
    paths = sorted(p for p in root.rglob('*') if p.is_file() and p.name != 'manifest.json')
    rows = []
    for path in paths:
        relative = path.relative_to(root).as_posix()
        raw = path.read_bytes()
        if path.suffix.lower() in {'.png','.pdf','.svg','.jpg','.jpeg','.gif','.webp'} or '__pycache__' in path.parts:
            raise ValueError('Images and interpreter caches do not belong in the capsule: '+relative)
        if (b'/' + b'home/') in raw or (b'/' + b'Users/') in raw:
            raise ValueError('Host-specific absolute path in payload: '+relative)
        rows.append(dict(path=relative,bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest()))
    manifest = dict(format='science-paper-capsule-v1',paper='Quantum spatial spreading in PdD0.63 at 300 K',
                    payload_files=rows,payload_bytes=sum(r['bytes'] for r in rows),
                    governing_plan=dict(id='coherencev1-g17-atomistic-pdd-block-20261128',
                                        revision='b95f1bd000ad9d1049f6b31f7b43e73f94eefe8f3960a7f89de7d490f66fb653',
                                        template_revision='14c5716f18cd5b1b8ee77624079ed31a0879c64388a625f4db88162dda02faf4',work_item='g17-part1'),
                    source_bindings=['figures/sources.json','figures/measured_displacement_reference.json'],
                    native_source_epoch=dict(path='evidence/native-resume-delta.tar.gz',
                                             sha256='42d7c91e681f44ec339c0de1aa0a6e24c8029293f947029bad99953d5ecab0a5',
                                             included_members=['part1/model.py','part1/trajectory.py','part1/observables.py','part1/potentials/pdH_D3.yaml']),
                    classical_initial_source=dict(path='evidence/bulk/x063/n10-seed261128/block.data',
                                                   included_as='native/classical-source/block.data',
                                                   identity='SHA256 and bytes in payload_files'),
                    manifest_semantics='Every payload except manifest.json is listed. A file cannot contain its own SHA256; the containing archive identity is reported separately.')
    manifest_path = root/'manifest.json'
    manifest_path.write_text(json.dumps(manifest,indent=2)+'\n')
    archive = root.parent/'quantum-capsule.tar.gz'
    with archive.open('wb') as destination:
        with gzip.GzipFile(filename='',mode='wb',fileobj=destination,mtime=0) as compressed:
            with tarfile.open(mode='w',fileobj=compressed,format=tarfile.PAX_FORMAT) as tar:
                for path in sorted([*paths,manifest_path]):
                    raw=path.read_bytes()
                    info=tarfile.TarInfo('quantum/'+path.relative_to(root).as_posix())
                    info.size=len(raw)
                    info.mtime=0
                    info.mode=0o644
                    tar.addfile(info,io.BytesIO(raw))
    raw=archive.read_bytes()
    print(json.dumps(dict(archive=archive.name,bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),
                          payload_files=len(rows),payload_bytes=manifest['payload_bytes'],
                          manifest_sha256=hashlib.sha256(manifest_path.read_bytes()).hexdigest()),indent=2))


if __name__=='__main__':
    main()
