"""Recover bulk readout from already successful native MD, without any force run.

The original native result, metadata, failed logs and derivative path state remain
byte-identical in readout-failure-original/. Completion is recorded only after the
strict closed trajectory reader and real spatial consumer both finish normally.
"""
from __future__ import annotations
import argparse
import json
import time
from pathlib import Path
from model import HERE,forcefield,sha256,require_native_isotopes
from run_block import emit_segments
from observables import native


def recover(directory,expected_velocity_sha256=None,retry=False):
    out=Path(directory).resolve();out.relative_to(HERE)
    record_path=out/'native-run.json';metadata_path=out/'metadata.json'
    record_bytes=record_path.read_bytes();record=json.loads(record_bytes)
    metadata_bytes=metadata_path.read_bytes();metadata=json.loads(metadata_bytes)
    if record.get('native_exit')!=0:
        raise ValueError('Closed readout requires the pre-existing actual native exit0 record')
    if record.get('completed'):
        raise ValueError('Readout is already complete; use bulk_report.py and gpu_jobs.py --collect')
    isotope_evidence={name:require_native_isotopes(out/name,D_present=metadata['D_atoms']>0)
                       for name in ('thermal.data','final.data')}
    velocity=out/'velocity.bin';velocity_sha=sha256(velocity)
    if expected_velocity_sha256 is not None and velocity_sha!=expected_velocity_sha256:
        raise ValueError('Original native velocity hash does not match the supplied receipt')
    if metadata['model_sha256']!=sha256(forcefield(metadata['force_law'])[1]):
        raise ValueError('Published force bytes differ from the completed native record')
    deck=out/'in.bulk'
    unit_commands=[line.split('#',1)[0].split() for line in deck.read_text().splitlines()
                   if line.split('#',1)[0].split()[:1]==['units']]
    if unit_commands!=[['units','metal']]:
        raise ValueError('Velocity units require the original exact native metal-unit deck')
    if metadata.get('velocity_unit') not in (None,'A/ps'):
        raise ValueError('Refuse an inconsistent velocity-unit label; do not convert raw values')
    archive=out/'readout-failure-original'
    previous=None
    if archive.exists():
        if not retry:raise FileExistsError('Use --retry only for the preserved incomplete closed readout')
        previous=json.loads((out/'readout-recovery.json').read_text())
        if previous.get('completed'):raise ValueError('The preserved readout is already complete')
        if sha256(archive/'native-run.json')!=previous['original_native_result']['sha256'] or sha256(record_path)!=previous['original_native_result']['sha256']:
            raise ValueError('Original actual native result changed; refuse a different recovery lineage')
        if previous['velocity_sha256']!=velocity_sha:raise ValueError('Original closed native velocity bytes changed')
        number=1
        while (archive/f'failed-replay-{number}').exists():number+=1
        destination=archive/f'failed-replay-{number}';destination.mkdir()
        (destination/'readout-recovery.json').write_bytes((out/'readout-recovery.json').read_bytes())
        (destination/'metadata.json').write_bytes(metadata_bytes)
    else:
        if retry:raise ValueError('--retry requires an actual preserved failed closed readout')
        archive.mkdir();destination=archive
        (archive/'native-run.json').write_bytes(record_bytes)
        (archive/'metadata.json').write_bytes(metadata_bytes)
    preserved=[]
    derivatives={out/name for name in ('spectral-consumer.log','segments.tsv','stream-metadata.json',
                                      'stream-result.json','spectral-sites.npz','segments','spectral-scratch')}
    derivatives.update(out.glob('spectrum*'))
    for path in sorted(derivatives):
        if not path.exists():continue
        target=destination/path.name
        entries=sorted(p for p in path.rglob('*') if p.is_file()) if path.is_dir() else [path]
        for item in entries:
            preserved.append(dict(original_path=str(item.relative_to(out)),sha256=sha256(item),size=item.stat().st_size,
                                  preserved_path=str((target/item.relative_to(path) if path.is_dir() else target).relative_to(out))))
        path.rename(target)
    proof=dict(source='closed native file audit, not another live native run',new_native_force_evaluations=0,
               original_native_result=dict(path=str((archive/'native-run.json').relative_to(out)),sha256=sha256(archive/'native-run.json'),native_exit=record['native_exit']),
               original_metadata_sha256=sha256(archive/'metadata.json'),velocity_sha256=velocity_sha,
               coordinate_force_sha256=sha256(out/'classical-position-force.bin'),
               unit_authority=dict(path='in.bulk',sha256=sha256(deck),command='units metal',velocity_unit='A/ps',
                                   note='Original binary header may have an empty units string; values are not converted'),
               preserved_failed_path_state=preserved,completed=False)
    if previous is not None:
        proof['earlier_failed_readout']=dict(path=str((destination/'readout-recovery.json').relative_to(out)),
                                           sha256=sha256(destination/'readout-recovery.json'))
        proof['original_preserved_failed_path_state']=previous['preserved_failed_path_state']
    (out/'readout-recovery.json').write_text(json.dumps(proof,indent=2)+'\n')
    metadata['velocity_unit']='A/ps'
    metadata_path.write_text(json.dumps(metadata,indent=2)+'\n')
    started=time.monotonic()
    stream=emit_segments(velocity,out/'sites.npz',metadata,out,count=metadata['expected_segments'],
                         n=metadata['segment_frames'],first_step=metadata['native_first_step'],native_process=None)
    if stream['source']!='closed native file audit' or stream['native_normal_exit']:
        raise RuntimeError('Closed-file provenance must not masquerade as a live native exit')
    spatial=native(out/'classical-position-force.bin',out/'spectral-sites.npz',out/'spatial')
    proof['native_isotopes']=isotope_evidence
    proof.update(completed=True,stream=stream,corrected_metadata_sha256=sha256(metadata_path),
                 readout_wall_s=time.monotonic()-started)
    (out/'readout-recovery.json').write_text(json.dumps(proof,indent=2)+'\n')
    # This is the observed completion of the previously failed readout, not a
    # synthetic native success. The byte-identical original exit record is linked.
    record.update(completed=True,stream=stream,spatial=spatial,
                  readout_recovery=dict(path='readout-recovery.json',sha256=sha256(out/'readout-recovery.json'),
                                        original_native_result=proof['original_native_result']))
    record_path.write_text(json.dumps(record,indent=2)+'\n')
    from bulk_report import report
    from gpu_jobs import collect
    report(out);collect(out)
    print(json.dumps(proof,indent=2));return proof


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run',type=Path,required=True)
    parser.add_argument('--expected-velocity-sha256')
    parser.add_argument('--retry',action='store_true',help='Retry an incomplete closed readout, preserving each failed replay independently')
    args=parser.parse_args()
    recover(args.run,args.expected_velocity_sha256,args.retry)
