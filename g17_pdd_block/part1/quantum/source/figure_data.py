#!/usr/bin/env python3
"""Reduce frozen native coordinates only; this script never launches dynamics.

Usage: python source/figure_data.py --part1 ROOT --classical RAW --out figures
Requires Python 3.10+, NumPy, SciPy. Native source asset IDs are in sources.json.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import struct
import tarfile
import numpy as np
from scipy.spatial import cKDTree

ARCHIVE_SHA = 'e2d3f9ca61fdfea80ef3f4b5b991d0d367675a7c6500bdf43b009f01fbcfb0cb'
PREFIX = 'g17-J1-pimd-P8-x063-ace-return/pimd-x063-ace-d3-P8/'
CLASSICAL_SHA = '3bdf567c11c6ca12553066e9a8f1b818217edad6bb50a64ac32c04359f1c5378'


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def save_csv(path, rows):
    rows = list(rows)
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def minimum_image(delta, lengths):
    return delta - lengths * np.rint(delta / lengths)


def xyz_frames(stream):
    while line := stream.readline():
        n = int(line)
        comment = stream.readline().decode()
        step = int(re.search(r'Step:\s*(\d+)', comment).group(1))
        xyz = np.empty((n, 3))
        for i in range(n):
            row = stream.readline().split()
            xyz[i] = [float(v) for v in row[1:4]]
        yield step, xyz


def native_frames(path):
    """Exact little-endian LAMMPS DUMPCUSTOM v2 orthogonal reader."""
    def unpack(f, fmt):
        size = struct.calcsize('<' + fmt)
        raw = f.read(size)
        if len(raw) != size:
            raise EOFError('Incomplete native dump')
        return struct.unpack('<' + fmt, raw)
    def text(f):
        n, = unpack(f, 'i')
        return f.read(n).decode('ascii')
    with Path(path).open('rb') as f:
        while marker := f.read(8):
            value, = struct.unpack('<q', marker)
            if value >= 0 or f.read(-value) != b'DUMPCUSTOM':
                raise ValueError('Expected versioned DUMPCUSTOM')
            endian, version = unpack(f, 'ii')
            if version != 2:
                raise ValueError('Expected version 2')
            step, n = unpack(f, 'qq')
            triclinic, = unpack(f, 'i')
            boundary = unpack(f, '6i')
            bounds = np.array(unpack(f, '6d')).reshape(3, 2)
            if triclinic != 0 or any(boundary):
                raise ValueError('Expected fully periodic orthogonal cell')
            ncol, = unpack(f, 'i')
            units = text(f)
            flag, = unpack(f, 'c')
            if flag != b'\0':
                unpack(f, 'd')
            columns = text(f).split()
            chunks, = unpack(f, 'i')
            arrays = []
            for _ in range(chunks):
                count, = unpack(f, 'i')
                raw = f.read(count * 8)
                if len(raw) != count * 8:
                    raise EOFError('Partial atom chunk')
                arrays.append(np.frombuffer(raw, dtype='<f8').reshape(-1, ncol))
            data = np.concatenate(arrays)
            if len(data) != n:
                raise ValueError('Missing native atoms')
            yield step, columns, data, bounds


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--part1', type=Path, required=True)
    ap.add_argument('--classical', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    args = ap.parse_args()
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    archived = args.part1 / 'evidence/gpu-returns/ipi-P8-x063-ace-d3-original.tar.gz'
    classical_dir = args.part1 / 'evidence/gpu-returns/x063-ace-d3'
    if digest(archived) != ARCHIVE_SHA:
        raise ValueError('Wrong quantum source archive')
    if digest(args.classical) != CLASSICAL_SHA:
        raise ValueError('Wrong classical source coordinate dump')
    sites = np.load(classical_dir / 'spectral-sites.npz')
    ids = sites['id']
    choose = sites['species'] == 2
    n = int(choose.sum())
    ref = sites['site_xyz'][choose]
    lengths = np.diag(sites['cell_A'])
    steps = np.arange(10000, 20001, 500)
    with tarfile.open(archived) as archive:
        raw_metadata = archive.extractfile(PREFIX + 'quantum-input.json').read()
        meta = json.loads(raw_metadata)
        mapping = np.load(io.BytesIO(archive.extractfile(PREFIX + 'native-id-map.npz').read()))
        if not np.array_equal(mapping['native_id'], ids):
            raise ValueError('Native atom registry mismatch')
        bead_frames = []
        for bead in range(8):
            chosen = [(s, q[choose]) for s, q in xyz_frames(archive.extractfile(PREFIX + f'pimd.beads_{bead}.xyz')) if 10000 <= s <= 20000]
            if [s for s, q in chosen] != steps.tolist():
                raise ValueError('Wrong retained bead clock')
            bead_frames.append(np.array([q for s, q in chosen]))
        # Frame, bead, permanent D ID, Cartesian axis.
        beads = np.stack(bead_frames, axis=1) + np.array(meta['ipi_to_original_translation_A'])
        beads = beads[:, :1] + minimum_image(beads - beads[:, :1], lengths)
        centroid = beads.mean(axis=1)
        internal = beads - centroid[:, None]
        bd = minimum_image(beads - ref, lengths)
        cd = minimum_image(centroid - ref, lengths)
        properties = np.loadtxt(archive.extractfile(PREFIX + 'pimd.out'))
        qred = np.load(io.BytesIO(archive.extractfile(PREFIX + 'spatial/spatial-reduced.npz').read()))
        qnear = qred['nearest_counts'].copy()
        qpair = qred['pair_counts'].copy()
        nearest_edges = qred['nearest_edges_A'].copy()
        pair_edges = qred['pair_edges_A'].copy()
        if not np.array_equal(qred['reference_D_xyz_A'], ref):
            raise ValueError('Quantum and classical registered sites differ')
    # Registered-site distributions are NOT reconstructed from second moments.
    classical = []
    classical_steps = []
    classical_nearest = []
    classical_pair_le2 = []
    for step, columns, data, bounds in native_frames(args.classical):
        order = np.argsort(data[:, columns.index('id')])
        data = data[order]
        if not np.array_equal(data[:, columns.index('id')], ids):
            raise ValueError('Classical ID set mismatch')
        if not np.allclose(bounds[:, 1] - bounds[:, 0], lengths, rtol=0, atol=1e-9):
            raise ValueError('Classical registered cell mismatch')
        q = data[choose][:, [columns.index(c) for c in ('x', 'y', 'z')]]
        classical.append(minimum_image(q - ref, lengths))
        classical_steps.append(step)
        tree = cKDTree(q % lengths, boxsize=lengths)
        classical_nearest.append(tree.query(q % lengths, k=2, workers=1)[0][:, 1])
        classical_pair_le2.append(int((tree.count_neighbors(tree, 2.) - n) // 2))
    classical = np.asarray(classical)
    classical_nearest = np.asarray(classical_nearest)
    cred = np.load(classical_dir / 'spatial/spatial-reduced.npz')
    if len(classical) != int(cred['frames']):
        raise ValueError('Classical coordinate exposure mismatch')
    radial_edges = np.arange(0, 4.0001, .02)
    radial_rows = []
    for label, d in [('quantum_bead', bd), ('quantum_centroid', cd), ('classical', classical)]:
        radius = np.linalg.norm(d, axis=-1).ravel()
        counts = np.histogram(radius, radial_edges)[0]
        exposure = radius.size
        if counts.sum() != exposure:
            raise ValueError('Radial domain excludes an observed sample')
        for lo, hi, count in zip(radial_edges[:-1], radial_edges[1:], counts):
            radial_rows.append(dict(population=label, r_lo_A=lo, r_hi_A=hi, count=int(count), exposures=exposure,
                                    probability_per_bin=float(count / exposure), radial_density_per_A=float(count / exposure / (hi-lo)),
                                    shell_volume_density_per_A3=float(count / exposure / ((4*np.pi/3)*(hi**3-lo**3)))))
    save_csv(out / 'registered_site_radial_density.csv', radial_rows)
    near_rows = []
    pair_rows = []
    for label, near, pair, frames in [('quantum_bead', qnear, qpair, 168), ('classical', cred['nearest_counts'], cred['pair_counts'], 82)]:
        exposure = n * frames
        cumulative = 0
        for lo, hi, count in zip(nearest_edges[:-1], nearest_edges[1:], near):
            cumulative += int(count)
            if not np.isfinite(hi) or lo >= 6:
                continue
            near_rows.append(dict(population=label,r_lo_A=float(lo),r_hi_A=float(hi),count=int(count),
                                  directed_atom_frame_exposures=exposure,probability_per_bin=float(count/exposure),
                                  cumulative_probability_below_hi=float(cumulative/exposure)))
        pair_exposure = frames * n * (n-1) // 2
        cumulative = 0
        for lo, hi, count in zip(pair_edges[:-1], pair_edges[1:], pair):
            cumulative += int(count)
            pair_rows.append(dict(population=label,r_lo_A=float(lo),r_hi_A=float(hi),count=int(count),
                                  all_unordered_pair_frame_exposures=pair_exposure,probability_per_bin=float(count/pair_exposure),
                                  cumulative_probability_le_hi=float(cumulative/pair_exposure)))
    save_csv(out / 'nearest_DD_probability.csv', near_rows)
    save_csv(out / 'all_pair_DD_probability.csv', pair_rows)
    quantum_time = []
    shortest = None
    quantum_le2 = []
    quantum_pair_le2 = []
    bead_cluster_rows = []
    for i, step in enumerate(steps):
        nn_counts = []
        nearest_min = np.inf
        frame_le2 = 0
        frame_pair_le2 = 0
        for bead in range(8):
            xyz = beads[i, bead] % lengths
            tree = cKDTree(xyz, boxsize=lengths)
            near, index = tree.query(xyz, k=2, workers=1)
            near = near[:, 1]
            j = int(near.argmin())
            if near[j] < nearest_min:
                nearest_min = float(near[j])
            if shortest is None or near[j] < shortest['distance_A']:
                did = ids[choose]
                shortest = dict(step=int(step),time_ps=float(step*.0005),saved_frame_index=int(step//500),bead=bead,
                                native_atom_ids=[int(did[j]),int(did[index[j,1]])],distance_A=float(near[j]))
            nn_counts.append(int((near < 2).sum()))
            count_le2 = int((near <= 2).sum())
            pair_le2 = int((tree.count_neighbors(tree, 2.) - n) // 2)
            frame_le2 += count_le2
            frame_pair_le2 += pair_le2
            bead_cluster_rows.append(dict(step=int(step),bead=bead,directed_nearest_lt_2A=nn_counts[-1],
                                          directed_nearest_le_2A=count_le2,unordered_pairs_le_2A=pair_le2,
                                          D_atoms=n,minimum_nearest_A=float(near.min())))
        quantum_time.append(dict(step=int(step),time_ps=float(step*.0005),
                                 bead_rg_rms_A=float(np.sqrt(np.mean(internal[i]**2)*3)),
                                 bead_site_rms_A=float(np.sqrt(np.mean(bd[i]**2)*3)),
                                 centroid_site_rms_A=float(np.sqrt(np.mean(cd[i]**2)*3)),
                                 directed_nearest_lt_2A=sum(nn_counts),bead_exposures=8*n,minimum_nearest_A=nearest_min))
        quantum_le2.append(frame_le2)
        quantum_pair_le2.append(frame_pair_le2)
    save_csv(out / 'quantum_time.csv', quantum_time)
    save_csv(out / 'quantum_bead_clusters.csv', bead_cluster_rows)
    save_csv(out / 'quantum_thermodynamics.csv', [dict(step=int(row[0]),time_ps=float(row[1]),temperature_K=float(row[2]),
             centroid_virial_pressure_GPa=float(row[5]*.0001),mean_individual_rg_A=float(row[12])) for row in properties if row[0]>=10000])
    save_csv(out / 'classical_time.csv', [dict(step=int(step),time_ps=float(step*.0005),site_rms_A=float(np.sqrt(np.mean(d*d)*3)),
             directed_nearest_lt_2A=int((near<2).sum()),directed_nearest_le_2A=int((near<=2).sum()),
             unordered_pairs_le_2A=int(pair),D_atoms=n,minimum_nearest_A=float(near.min()))
             for step,d,near,pair in zip(classical_steps,classical,classical_nearest,classical_pair_le2)])
    def moments(d):
        second = np.mean(d*d,axis=tuple(range(d.ndim-2)))
        mean = np.mean(d,axis=tuple(range(d.ndim-2)))
        return dict(site_msd_A2=float(second.sum(axis=-1).mean()),site_rms_A=float(np.sqrt(second.sum(axis=-1).mean())),
                    temporal_centered_msd_A2=float((second-mean*mean).sum(axis=-1).mean()),
                    temporal_centered_rms_A=float(np.sqrt((second-mean*mean).sum(axis=-1).mean())),
                    fraction_site_radius_gt_048=float(np.mean(np.linalg.norm(d,axis=-1)>.48)),
                    fraction_site_radius_gt_080=float(np.mean(np.linalg.norm(d,axis=-1)>.80)),
                    xyz_second_moments_A2=second.mean(axis=0).tolist())
    summary = dict(composition_D_per_Pd=n/4000,D_atoms=n,Pd_atoms=4000,cell_edge_A=float(lengths[0]),
                   quantum_steps=steps.tolist(),quantum_time_ps=[5.,10.],quantum_time_frames=21,beads=8,
                   classical_steps=classical_steps,classical_time_ps=[float(classical_steps[0]*.0005),float(classical_steps[-1]*.0005)],
                   bead_radius_rms_A=float(np.sqrt(np.mean(internal*internal)*3)),
                   bead_radius_first_10_frames_A=float(np.sqrt(np.mean(internal[:10]**2)*3)),
                   bead_radius_last_11_frames_A=float(np.sqrt(np.mean(internal[10:]**2)*3)),
                   quantum_bead=moments(bd),quantum_centroid=moments(cd),classical=moments(classical),
                   bead_site_rms_first_10_frames_A=float(np.sqrt(np.mean(bd[:10]**2)*3)),
                   bead_site_rms_last_11_frames_A=float(np.sqrt(np.mean(bd[10:]**2)*3)),
                   pressure_cv_GPa=float(properties[properties[:,0]>=10000,5].mean()*.0001),
                   shortest_quantum=shortest,
                   nearest_tail_lt_2A={'quantum_count':int(sum(r['directed_nearest_lt_2A'] for r in quantum_time)),
                                      'quantum_exposures':21*8*n,'classical_count':int((classical_nearest<2).sum()),'classical_exposures':82*n},
                   nearest_tail_le_2A={'quantum_count':sum(quantum_le2),'quantum_exposures':21*8*n,
                                      'classical_count':int((classical_nearest<=2).sum()),'classical_exposures':len(classical)*n},
                   all_pair_tail_le_2A={'quantum_count':sum(quantum_pair_le2),'quantum_exposures':21*8*n*(n-1)//2,
                                       'classical_count':sum(classical_pair_le2),'classical_exposures':len(classical)*n*(n-1)//2},
                   classical_minimum_nearest_A=float(classical_nearest.min()),
                   classical_raw_sha256=digest(args.classical),classical_raw_bytes=args.classical.stat().st_size,
                   radial_density_definition='Histogram count/(all retained D position exposures * bin width), not Gaussian or g(r).',
                   correlation='Atoms, successive frames, both ends of a close pair, and imaginary-time beads are correlated; exposures are not independent events.',
                   uncertainty='Descriptive finite-trajectory distributions; no independent-sample confidence intervals or collision rates.')
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    source_rows = []
    with tarfile.open(archived) as archive:
        for member in archive.getmembers():
            if member.isfile():
                raw = archive.extractfile(member).read()
                source_rows.append(dict(asset_id=805639153,archive_member=member.name,bytes=len(raw),
                                        sha256=hashlib.sha256(raw).hexdigest()))
    for name in ('spectral-sites.npz','sites.npz','spatial/spatial-reduced.npz','spatial/nearest-tail.csv','thermal.data','in.bulk','native-run.json','metadata.json'):
        path = classical_dir / name
        source_rows.append(dict(asset_id=804519436,path='evidence/gpu-returns/x063-ace-d3/'+name,
                                bytes=path.stat().st_size,sha256=digest(path)))
    source_rows.append(dict(asset_id=812399715,path='evidence/gpu-returns/x063-ace-d3/classical-position-force.bin',
                            bytes=args.classical.stat().st_size,sha256=digest(args.classical)))
    sources = dict(quantum_archive=dict(asset_id=805639153,path='evidence/gpu-returns/ipi-P8-x063-ace-d3-original.tar.gz',
                                      sha256=ARCHIVE_SHA,bytes=archived.stat().st_size),
                   original_sources=source_rows)
    (out/'sources.json').write_text(json.dumps(sources,indent=2)+'\n')
    measured = dict(
        citation='H. Akiba, M. Kofu and O. Yamamuro, Hamon 27,95–99(2017), section4',
        doi='10.5611/hamon.27.3_95',
        source_url='https://www.jstage.jst.go.jp/article/hamon/27/3/27_95/_pdf/-char/en',
        source_pdf_sha256='81aed134fe8bf999d9a08a0ecc55fe215c23f1b062980001e4aeef3cd3a9516b',
        source_pdf_bytes=1071331,
        original_experiment_doi='10.1021/jacs.6b04970',
        observed_state=dict(temperature_K=300,composition_D_per_Pd=.363,nanoparticle_diameter_nm=8.,
                            diameter_reported_uncertainty_nm=.9,geometry='PVP-protected PdD nanoparticles, neutron powder diffraction',
                            axis='Powder-averaged isotropic crystallographic displacement, not a selected Cartesian direction'),
        octahedral_D=dict(B_iso_A2=1.99,B_reported_uncertainty_A2=.06,
                          U_single_axis_A2=float(1.99/(8*np.pi**2)),U_reported_uncertainty_A2=float(.06/(8*np.pi**2)),
                          radial_trace_A2=float(3*1.99/(8*np.pi**2)),
                          radial_trace_reported_uncertainty_A2=float(3*.06/(8*np.pi**2)),
                          radial_rms_A=float(np.sqrt(3*1.99/(8*np.pi**2)))),
        tetrahedral_D=dict(B_iso_A2=14.1,B_reported_uncertainty_A2=.5,
                           meaning='The authors associate the large parameter with disorder among off-tetrahedral sites.'),
        conversion='B_iso=8*pi^2*U_iso; the isotropic three-axis trace is 3*U_iso. Source parentheses are preserved as reported, not assigned a new confidence level.',
        comparison='Unmatched composition, finite-particle surface population, site-resolved refinement and centering definition. No bulk x=.63 300K matched MSD data were recovered; no experimental correlation coefficient or agreement is inferred.')
    (out/'measured_displacement_reference.json').write_text(json.dumps(measured,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__ == '__main__':
    main()
