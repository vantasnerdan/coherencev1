#!/usr/bin/env python3
"""Copy exact native source bytes, describe external assets, hash payload, pack once.

No native code is executed. Run after figure_data.py and diffusion_readout.py:
python scripts/assemble_capsule.py --source-root PART1 --paper PAPER_DIRECTORY
"""
import argparse
import gzip
import hashlib
import io
import json
import re
import tarfile
from pathlib import Path


def digest(data):
    return {'sha256': hashlib.sha256(data).hexdigest(), 'bytes': len(data)}


def main(root, paper):
    records = []
    def save_bytes(data, relative, origin):
        # Original path-bearing material is referenced by identity, not repackaged.
        path_bearing = bool(re.search(rb'(?:/home/|/Users/|/mnt/|[A-Za-z]:\\\\)', data))
        item = {'source': origin, **digest(data)}
        if path_bearing:
            item['payload'] = None
            item['meaning'] = 'Original path-bearing bytes retained at source; not repackaged'
        else:
            target = paper / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(data)
            item['payload'] = relative
        records.append(item)
        return item

    assets = {
      'x063-ace-d3': {'asset_id': 804519436, 'filename': 'g17-periodic-x063-ace-d3-gpuA-return.tar.gz',
          'bytes': 2888002, 'sha256': '8c5009abe730cca2ce5f1f28866d50c73dffeea11faa9a14a3f857b33fc358fb'},
      'ace-controls-and-Pd': {'asset_id': 804635836, 'filename': 'g17-periodic-x0-near-vac001-ace-x0-eam-gpuB-return.tar.gz',
          'bytes': 8434839, 'sha256': '576ea84cb92f41cf21ffcd35ab615090c57da95ec892ed85cd401f569f7cba99'},
      'deep-ACE': {'asset_id': 804684085, 'filename': 'g17-periodic-deep-ace-d3-gpuB-return.tar.gz',
          'bytes': 7142395, 'sha256': '0f43905e7cf6cc02df40a833fe82d774bc9aee07bae4d96db89f59313a68bd54'},
      'zhou-D-corrected': {'asset_id': 804637057, 'filename': 'g17-periodic-x063-x1-eam-D-gpuA-return.tar.gz',
          'bytes': 6101435, 'sha256': 'd3e792dcd8ae12e1060bf28b96413e22434bd11b019e550bd82836c8d963a7be'},
      'zhou-D-B': {'asset_id': 804684083, 'filename': 'g17-periodic-near-deep-vac001-eam-D-gpuB-return.tar.gz',
          'bytes': 12134251, 'sha256': '2e6aebeb8509dc84db8ae60d1f9042ff0ad2ba416b8524ce9874705e173e07d8'}
    }
    run_dirs = [root / 'evidence/gpu-returns/x063-ace-d3', root / 'evidence/bulk/x1/n10-seed261128/ace-d3']
    for folder in ['ace-controls-and-Pd', 'deep-ACE', 'zhou-D-corrected', 'zhou-D-B']:
        run_dirs.extend(p.parent for p in (root / 'evidence/gpu-returns' / folder).rglob('material-result.json'))
    cases = []
    for run in sorted(run_dirs):
        meta = json.loads((run / 'metadata.json').read_text())
        key = meta['case'].removeprefix('bulk-')
        asset = next((value for folder, value in assets.items() if folder in run.parts), None)
        manifest = json.loads((run / 'return-manifest.json').read_text())
        for name in ['in.bulk', 'return-manifest.json', 'lammps.log', 'metadata.json',
                     'native-run.json', 'thermal-means.dat', 'production-means.dat']:
            save_bytes((run / name).read_bytes(), f'native/returns/{key}/{name}',
                       (run / name).relative_to(root).as_posix())
        if meta['case'] == 'bulk-x1-ace-d3-n10':
            for name in ['in.recovery', 'native-recovery.json', 'native-run.json', 'recovery.log']:
                save_bytes((run / name).read_bytes(), f'native/returns/{key}/{name}',
                           (run / name).relative_to(root).as_posix())
        retained = [f for f in manifest['files'] if f.get('role') == 'retain_locally']
        cases.append({'case': key, 'source_directory': run.relative_to(root).as_posix(),
                      'compact_return_asset': asset,
                      'local_record_note': None if asset else 'Original local CPU x1 continuation; no remote asset ID assigned',
                      'initial_site_registry': {'path': (run / 'sites.npz').relative_to(root).as_posix(),
                                                **digest((run / 'sites.npz').read_bytes())},
                      'bulky_original_objects': retained})
    for block in sorted((root / 'evidence/bulk').glob('*/n*-seed261128/block.data')):
        # Only the six periodic cohorts, never the shot-column input.
        if block.parent.parent.name not in ['x0', 'deep', 'near', 'x063', 'x063_vac001', 'x1']:
            continue
        save_bytes(block.read_bytes(), 'native/' + block.relative_to(root).as_posix(),
                   block.relative_to(root).as_posix())
    for name in ['pdH_D3.yaml', 'PdH_Zhou_June29_2007_2.set']:
        p = root / 'potentials' / name
        save_bytes(p.read_bytes(), 'native/potentials/' + name, p.relative_to(root).as_posix())
    epochs = ['g17-periodic-x063-gpu-A.tar.gz', 'g17-periodic-x0-near-deep-x063_vac001-gpu-B.tar.gz',
              'g17-periodic-x063-x1-gpu-A.tar.gz', 'g17-native-D-isotope-correction.tar.gz',
              'g17-bulk-readout-unit-fix.tar.gz', 'g17-deep-readout-runtime-fix.tar.gz']
    for archive_name in epochs:
        archive = root / 'evidence' / archive_name
        records.append({'source': archive.relative_to(root).as_posix(), **digest(archive.read_bytes()),
                        'meaning': 'Immutable original input or source overlay; selected source members unpacked below'})
        with tarfile.open(archive) as t:
            for member in t.getmembers():
                if member.isfile() and member.name.endswith(('.py', '.sh')):
                    if Path(member.name).is_absolute() or '..' in Path(member.name).parts:
                        raise ValueError('Unsafe source member path')
                    save_bytes(t.extractfile(member).read(), 'native/epochs/' + archive_name.removesuffix('.tar.gz') + '/' + member.name,
                               archive.relative_to(root).as_posix() + ':' + member.name)
    frozen = root / 'evidence/gpu-returns/g17-frozen-pdd-gpaw-reference-original.tar.gz'
    frozen_identity = {'asset_id': 806087459, 'filename': frozen.name, **digest(frozen.read_bytes())}
    with tarfile.open(frozen) as t:
        base = 'g17-frozen-pdd-reference/'
        for member in t.getmembers():
            if not member.isfile() or not member.name.startswith(base):
                continue
            name = member.name[len(base):]
            if name.startswith(('native/', 'src/', 'frames/')) or name in ['comparison.json', 'PAW_SHA256SUMS', 'requirements.txt']:
                save_bytes(t.extractfile(member).read(), 'native/frozen/' + name,
                           frozen.relative_to(root).as_posix() + ':' + member.name)
    for name in ['trajectory.py', 'model.py']:
        save_bytes((root / name).read_bytes(), 'native/reader/' + name, name)
    # The two original coordinate/registry sources remain the inputs of the reader.
    ref = json.loads((root / 'reference/sources.json').read_text())
    selected_ref = {'Rowe1974': ref['Rowe1974'], 'potentials': ref['potentials']}
    (paper / 'references.json').write_text(json.dumps(selected_ref, indent=2) + '\n')
    save_bytes((root / 'reference/materials.json').read_bytes(), 'native/reference/materials.json', 'reference/materials.json')
    save_bytes((root / 'reference/neutron_pdd063.csv').read_bytes(), 'native/reference/neutron_pdd063.csv', 'reference/neutron_pdd063.csv')
    sources = {'format': 'g17-loading-source-catalog-v1',
               'asset_release': 'g17-gpu-returns-20261128',
               'asset_release_note': 'Asset IDs identify frozen draft-release objects; this capsule performs no upload.',
               'cases': cases, 'frozen_reference': frozen_identity,
               'x063_classical_positions': {'asset_id': 812399715,
                   'filename': 'g17-x063-ace-d3-classical-position-force.bin',
                   'source_path': 'evidence/gpu-returns/x063-ace-d3/classical-position-force.bin',
                   'sha256': '3bdf567c11c6ca12553066e9a8f1b818217edad6bb50a64ac32c04359f1c5378', 'bytes': 34230162},
               'exact_copied_sources': records}
    (paper / 'sources.json').write_text(json.dumps(sources, indent=2) + '\n')
    payload = []
    for path in sorted(paper.rglob('*')):
        if path.is_file() and path.name != 'manifest.json':
            payload.append({'path': path.relative_to(paper).as_posix(), **digest(path.read_bytes())})
    manifest = {'format': 'g17-loading-capsule-manifest-v1',
                'scope': 'g17-part1; loading/vacancy paper and separate optional diffusion decision',
                'governing_plan': 'coherencev1-g17-atomistic-pdd-block-20261128',
                'governing_plan_revision': 'b95f1bd000ad9d1049f6b31f7b43e73f94eefe8f3960a7f89de7d490f66fb653',
                'template_revision': '14c5716f18cd5b1b8ee77624079ed31a0879c64388a625f4db88162dda02faf4',
                'authority': 'Fleet Coherencev1 entry_4641',
                'hash_scope': 'Every payload file except this manifest itself; archive SHA/bytes delivered separately',
                'files': payload}
    (paper / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    archive_path = paper.with_name(paper.name + '-capsule.tar.gz')
    with archive_path.open('wb') as f:
        with gzip.GzipFile(fileobj=f, mode='wb', filename='', mtime=0) as gz:
            with tarfile.open(fileobj=gz, mode='w') as t:
                for path in sorted(paper.rglob('*')):
                    if path.is_file():
                        data = path.read_bytes()
                        info = tarfile.TarInfo('loading/' + path.relative_to(paper).as_posix())
                        info.size = len(data); info.mode = 0o755 if path.suffix == '.py' else 0o644
                        t.addfile(info, io.BytesIO(data))
    print(json.dumps({'archive': archive_path.name, **digest(archive_path.read_bytes()),
                      'payload_files': len(payload), 'cases': len(cases)}, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-root', type=Path, required=True)
    parser.add_argument('--paper', type=Path, required=True)
    args = parser.parse_args()
    main(args.source_root.resolve(), args.paper.resolve())
