"""Lagged D self-displacement readout for the J2r a1 graded column (readout only, no MD).

Inputs: the 49 committed D-coordinate objects (native LAMMPS binary dumps, `id x y z`,
wrapped, every 1000 steps of 0.5 fs = 0.5 ps), joined in checkpoint-history order;
the window-000 bath ID list; the production-reference and final-frame full dumps
(Pd + D, steps 0 and 200704) for host drift.

Method:
- Fixed atom IDs (checked identical in every frame).
- x and y unwrapped by cumulative minimum-image displacement between successive
  0.5 ps samples; z is nonperiodic and used as stored.
- For each lag, every (time origin, atom) pair contributes one displacement per axis.
  Reported per axis: <dr>, <dr^2>, and centered <dr^2> - <dr>^2, with pair counts.
- Grouped by subset (all, interior = not in the Langevin bath group, bath), by depth
  below the Pd surface at the time origin, and by time-origin block (4 blocks of 50
  origins, 25 ps each) as well as all origins.
- Slopes: linear least squares of the centered MSD against lag over 5, 10, 20, 30 ps,
  per axis and per block; D_axis = slope / 2, D_3d = (sum of axis slopes) / 6.
  Dispersion is given as the spread across the four origin blocks, not as an IID error.
"""
import csv, hashlib, json, sys
from pathlib import Path
import numpy as np

PART1 = Path(sys.argv[1])          # job bundle part1 (for trajectory.frames)
OBJ = Path(sys.argv[2])            # downloaded checkpoint objects
SEL = Path(sys.argv[3])            # selected-objects.json (history order)
DAMPED = Path(sys.argv[4])         # window-000/damped-ids.txt
BOUNDS = Path(sys.argv[5])         # window-000/production-bounds.txt
OUT = Path(sys.argv[6]); OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(PART1))
from trajectory import frames  # noqa: E402

DT_PS = 0.0005
STRIDE = 1000
FRAME_PS = DT_PS * STRIDE
LAGS_PS = [0.5, 1, 2, 5, 10, 20, 30]
FIT_LAGS_PS = [5, 10, 20, 30]
NBLOCK = 4

sel = json.loads(SEL.read_text())
dco = [it for it in sel if it['kind'] == 'D-coordinate']
steps, X, ids0, box = [], [], None, None
for it in dco:
    p = OBJ / it['object'].split('/', 1)[1]
    assert hashlib.sha256(p.read_bytes()).hexdigest() == it['sha256']
    for h in frames(p):
        assert h['columns'] == ['id', 'x', 'y', 'z']
        ids = h['data'][:, 0].astype(np.int64)
        if ids0 is None:
            ids0 = ids
        assert np.array_equal(ids, ids0), 'D IDs differ between frames'
        L = np.diff(h['bounds_A'], axis=1).ravel()
        if box is None:
            box = L
        assert np.allclose(L[:2], box[:2], rtol=0, atol=1e-9)
        steps.append(int(h['step'])); X.append(h['data'][:, 1:4].copy())
steps = np.array(steps)
assert np.array_equal(steps, np.arange(0, 200001, STRIDE)), 'clock gap or overlap'
X = np.stack(X)                                   # (T, N, 3), wrapped
T, N, _ = X.shape
# unwrap x, y
d = np.diff(X[:, :, :2], axis=0)
d -= box[:2] * np.rint(d / box[:2])
U = X.copy()
U[1:, :, :2] = X[0, :, :2] + np.cumsum(d, axis=0)
max_step_xy = float(np.abs(d).max())

surface, back, guard = map(float, BOUNDS.read_text().split())
bath_ids = np.loadtxt(DAMPED, skiprows=9, dtype=np.int64)
in_bath = np.isin(ids0, bath_ids)
SUBSETS = {'all': np.ones(N, bool), 'interior': ~in_bath, 'bath': in_bath}

# depth below the Pd surface (z increases into the metal)
DEPTH_EDGES = np.array([-np.inf, 0, 25, 50, 100, 200, 300, 400, 500, 600, 700, 800, 900,
                        guard - surface, np.inf])
DEPTH_LABELS = ['above surface'] + [f'{DEPTH_EDGES[i]:g}-{DEPTH_EDGES[i+1]:g}' for i in range(1, len(DEPTH_EDGES) - 3)] \
    + [f'{DEPTH_EDGES[-3]:g}-{guard - surface:.1f}', f'>{guard - surface:.1f} (back bath slab)']
NB = len(DEPTH_LABELS)
BINS = ['all depths'] + DEPTH_LABELS

rows, acc = [], {}
for lag_ps in LAGS_PS:
    k = int(round(lag_ps / FRAME_PS))
    D = U[k:] - U[:-k]                            # (T-k, N, 3)
    z0 = U[:-k, :, 2] - surface
    dbin = np.digitize(z0, DEPTH_EDGES[1:-1])     # 0..NB-1
    origin = np.arange(T - k)
    block = np.minimum(origin * NBLOCK // (T - 1), NBLOCK - 1)   # block by origin index over 0..199
    blk = np.broadcast_to(block[:, None], dbin.shape)
    for sname, smask in SUBSETS.items():
        m = np.broadcast_to(smask[None, :], dbin.shape)
        key_b = blk[m]; key_d = dbin[m]; Dm = D[m]
        for bl in ['all'] + list(range(NBLOCK)):
            bm = np.ones(len(key_b), bool) if bl == 'all' else key_b == bl
            for bi, bname in enumerate(BINS):
                mm = bm if bi == 0 else bm & (key_d == bi - 1)
                n = int(mm.sum())
                if n == 0:
                    continue
                Dv = Dm[mm]
                mean = Dv.mean(0); sq = (Dv ** 2).mean(0); cen = sq - mean ** 2
                atoms = int(np.unique(np.nonzero(m)[1][mm]).size) if bl == 'all' else None
                for a, ax in enumerate('xyz'):
                    rows.append(dict(subset=sname, depth_bin_A=bname, origin_block=bl, lag_ps=lag_ps,
                                     axis=ax, pairs=n, atoms=atoms, mean_dr_A=mean[a],
                                     mean_dr2_A2=sq[a], centered_dr2_A2=cen[a]))
                acc[(sname, bname, bl, lag_ps)] = (n, cen)

with (OUT / 'lagged-displacement.csv').open('w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    for r in rows:
        w.writerow({k: (f'{v:.9g}' if isinstance(v, float) else ('' if v is None else v)) for k, v in r.items()})

# slopes of centered MSD over the fit lags
fits = []
lagv = np.array(FIT_LAGS_PS, float)
for (sname, bname) in {(s, b) for (s, b, _, _) in acc}:
    per_block = {}
    for bl in ['all'] + list(range(NBLOCK)):
        if not all((sname, bname, bl, l) in acc for l in FIT_LAGS_PS):
            continue
        cen = np.array([acc[(sname, bname, bl, l)][1] for l in FIT_LAGS_PS])     # (lags, 3)
        minpairs = min(acc[(sname, bname, bl, l)][0] for l in FIT_LAGS_PS)
        slope = np.array([np.polyfit(lagv, cen[:, a], 1)[0] for a in range(3)])  # A^2/ps
        per_block[bl] = dict(slope_A2_per_ps=slope.tolist(), D_axis_cm2_s=(slope / 2 * 1e-4).tolist(),
                             D_3d_cm2_s=float(slope.sum() / 6 * 1e-4), min_pairs=minpairs)
    if 'all' not in per_block:
        continue
    b3 = [per_block[b]['D_3d_cm2_s'] for b in range(NBLOCK) if b in per_block]
    fits.append(dict(subset=sname, depth_bin_A=bname, all_origins=per_block['all'],
                     blocks={str(b): per_block[b] for b in range(NBLOCK) if b in per_block},
                     D_3d_block_min_cm2_s=min(b3) if b3 else None, D_3d_block_max_cm2_s=max(b3) if b3 else None,
                     D_3d_block_std_cm2_s=float(np.std(b3, ddof=1)) if len(b3) > 1 else None))
order = {b: i for i, b in enumerate(BINS)}
fits.sort(key=lambda r: (['all', 'interior', 'bath'].index(r['subset']), order[r['depth_bin_A']]))

# host drift from the two full Pd snapshots
def full(p):
    h = next(frames(p)); assert h['columns'][:5] == ['id', 'type', 'x', 'y', 'z']
    return int(h['step']), h['data'][:, 0].astype(np.int64), h['data'][:, 1].astype(int), h['data'][:, 2:5], \
        np.diff(h['bounds_A'], axis=1).ravel()
ref = next(it for it in sel if it['kind'] == 'production-reference.bin')
fin = next(it for it in sel if it['kind'] == 'final-frame.bin')
s0, i0, t0, x0, L0 = full(OBJ / ref['object'].split('/', 1)[1])
s1, i1, t1, x1, L1 = full(OBJ / fin['object'].split('/', 1)[1])
assert np.array_equal(i0, i1) and np.array_equal(t0, t1)
dd = x1 - x0; dd[:, :2] -= L0[:2] * np.rint(dd[:, :2] / L0[:2])
pd = t0 == 1
dmask = t0 == 2
# D frame 0 must equal the reference dump's D at step 0
pos = np.searchsorted(i0, ids0)
assert np.array_equal(i0[pos], ids0)
frame0_vs_reference = float(np.abs(X[0] - x0[pos]).max())
pdz = x0[pd, 2] - surface
pbin = np.digitize(pdz, DEPTH_EDGES[1:-1])
in_bath_full = np.isin(i0, bath_ids)
drift = []
for sname, smask in {'all': np.ones(len(i0), bool), 'interior': ~in_bath_full, 'bath': in_bath_full}.items():
    for bi, bname in enumerate(BINS):
        m = smask[pd] if bi == 0 else smask[pd] & (pbin == bi - 1)
        if m.sum() == 0:
            continue
        v = dd[pd][m]
        drift.append(dict(subset=sname, depth_bin_A=bname, Pd_atoms=int(m.sum()),
                          mean_dr_A=v.mean(0).tolist(), centered_dr2_A2=(v.var(0)).tolist()))
whole_D = U[-1] - U[0]
summary = dict(
    schema='g17-J2r-a1-D-lagged-displacement-v1',
    readout_only=True,
    clock=dict(dt_ps=DT_PS, sample_stride_steps=STRIDE, sample_interval_ps=FRAME_PS, first_step=int(steps[0]),
               last_step=int(steps[-1]), frames=int(T), production_ps_sampled=float((steps[-1] - steps[0]) * DT_PS)),
    units=dict(length='Angstrom', time='ps', D='cm^2/s (1 A^2/ps = 1e-4 cm^2/s)'),
    geometry=dict(box_xy_A=box[:2].tolist(), pbc=[True, True, False], Pd_surface_z_A=surface, Pd_back_z_A=back,
                  back_guard_z_A=guard, depth='z - Pd_surface_z at the time origin; positive into the metal',
                  bath='Langevin group from window-000 damped-ids (x or y within 30 A of a cell edge, or z above the back guard); fixed by ID for the whole run (group carried in the restart)'),
    D_atoms=int(N), interior_D_atoms=int((~in_bath).sum()), bath_D_atoms=int(in_bath.sum()),
    unwrap=dict(method='cumulative minimum image between successive 0.5 ps samples, x and y only',
                max_single_interval_xy_step_A=max_step_xy, half_box_A=float(box[:2].min() / 2)),
    lags_ps=LAGS_PS, fit_lags_ps=FIT_LAGS_PS, origin_blocks=NBLOCK,
    block_definition='origins split by index into 4 equal ranges of the 200 sample intervals (25 ps each); a lag window may extend past its block end',
    slopes=fits,
    host_drift=dict(note='Pd displacement between the production-reference dump (step %d) and final-frame dump (step %d), %.3f ps; one lag only' % (s0, s1, (s1 - s0) * DT_PS),
                    D_frame0_vs_reference_max_abs_A=frame0_vs_reference, rows=drift,
                    D_whole_run_mean_dr_A=whole_D.mean(0).tolist(),
                    D_whole_run_interior_mean_dr_A=whole_D[~in_bath].mean(0).tolist()),
    inputs=dict(D_coordinate_objects=[it['sha256'] for it in dco], production_reference=ref['sha256'],
                final_frame=fin['sha256'], damped_ids_sha256=hashlib.sha256(DAMPED.read_bytes()).hexdigest(),
                bounds_sha256=hashlib.sha256(BOUNDS.read_bytes()).hexdigest()),
)
(OUT / 'lagged-displacement-summary.json').write_text(json.dumps(summary, indent=1) + '\n')
for r in fits[:3]:
    print(r['subset'], r['depth_bin_A'], r['all_origins']['D_3d_cm2_s'], r['D_3d_block_min_cm2_s'], r['D_3d_block_max_cm2_s'])
