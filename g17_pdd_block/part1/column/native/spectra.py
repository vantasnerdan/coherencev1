#!/usr/bin/env python3
"""Fixed-site velocity SED for the all-mobile fcc(001) Pd–D slab or bulk comparison.

Input: float32 NPY [frame, atom, xyz], Å/ps, in the same sorted ID order
as the site NPZ (id, species, site_xyz). JSON carries case, observed
loading, temperature_K, cell_origin_A, cell_A (orthogonal), repeats,
pbc=[true,true,false], guard_start_z_A (absolute reference z),
frame_dt_ps and velocity_unit='A/ps'. A bool `damped` per ID in the site
NPZ excludes exactly the production bath group (required for side guards).
Optional masses_amu=[Pd,D].
For a periodic comparison deck use pbc=[true,true,true] and --z-taper-cells 0.

The projection uses initial Bravais sites, not instantaneous scattering
phases. Empty octahedra and Pd vacancies are zeros, not interpolated.
Velocities of hopping atoms keep their initial labels; the result then
resolves correlations of labelled velocities, not a true crystal dispersion.
Four basis phases unfold each conventional-cell FFT onto four distinct
fcc reciprocal cosets, rather than treating the four sites as interchangeable
or accepting simple-cubic aliasing. SED is resolved into L/T1/T2 (Cartesian
x/y/z at Γ). Projectors are not fitted slab eigenvectors. The lateral mesh
is compatible with simulation PBC, not exact Bloch eigenmodes of a disordered
or laterally damped block. Normal k is a directional Fourier analysis of a
finite, optionally tapered aperture before the Langevin guard. The FFT in z
does not impose periodic dynamics. No in-plane rotational averaging.

For each frame segment the quantity transformed is sqrt(m) w_z v. Spatial
transforms are unitary; temporal Hann one-sided spectral densities integrate
with a bin *sum* to the Hann-weighted sum of m w_z²|v|², independently checked
by Parseval. Positive f uses exp(+i 2π f t - i q·R). No drift removal, folding
of opposite travelling q modes, neutron intensity model or branch fitting.
DOS is the q/polarization integral (classical velocity DOS proxy), with
separately marked unit-area curves. SED intensities have units u(Å/ps)²/meV.

The .sed.npy evidence is float32 [Pd/D, nonnegative temporal frequency,
q, velocity axis]. The q index is C-order (ix,iy,iz,alias) into fftfreq
frequencies plus the four alias vectors below. reciprocal() reconstructs
the folded coordinates and axes from the compact NPZ grid metadata.
The compact NPZ, CSV and PNG are readouts of that evidence, never substitutes
for LAMMPS velocities. Compare only energies to neutron markers, not power.

A streamed segment manifest is TSV without a header: first native timestep
then relative NPY path. Each segment has the same frame count and physical
cadence; successive first steps must differ by frames * frame_stride. A FIFO
or standard input is supported. The flushed per-segment acknowledgement
means the input file is closed, not that the reduction is crash-resumable.
The scratch FFT stage is disk-backed for large segments, one species at a
time. Full-trajectory coherent axial traces are accumulated from those same
inputs before temporal tapering; they do not replace the all-q SED.
"""

import argparse
import csv
import json
import sys
import tempfile
from contextlib import nullcontext
from pathlib import Path

import numpy as np

H_MEV_PS = 4.135667696
AMU_AV2_OVER_KB_K = 1.66053906660e-23 / 1.380649e-23
SPECIES = ("Pd", "D")
CHANNELS = ("L", "T1", "T2")
ALIASES = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
ALIAS_OF_PARITY = np.array([0, 3, 2, 1, 1, 2, 3, 0])
BASIS_PD = np.array([[0, 0, 0], [0, 1, 1], [1, 0, 1], [1, 1, 0]])
BASES = np.array([BASIS_PD, (BASIS_PD + [1, 0, 0]) % 2])
PATHS = (
    ("Γ–X [100]", (0, 0, 0), (1, 0, 0)),
    ("X–K (X→U image)", (1, 0, 0), (1, .25, .25)),
    ("Γ–K [110]", (0, 0, 0), (.75, .75, 0)),
    ("Γ–L [111]", (0, 0, 0), (.5, .5, .5)),
    ("Γ–X [001] normal", (0, 0, 0), (0, 0, 1)),
)
BANDS = (("acoustic", 0., 32.), ("optic", 25., 110.))


def suffixed(prefix, suffix):
    return prefix.with_name(prefix.name + suffix)


def fold_bz(q, lattice_A):
    """Nearest FCC all-even/all-odd reciprocal lattice point in the physical metric."""
    even = 2 * np.rint(q / 2)
    odd = 1 + 2 * np.rint((q - 1) / 2)
    a, b = q - even, q - odd
    take_odd = np.sum((b / lattice_A)**2, axis=-1) + 1e-13 < np.sum((a / lattice_A)**2, axis=-1)
    return np.where(take_odd[..., None], b, a)


def reciprocal(shape, lattice_A):
    """Return conventional aliases, their first-zone representatives, L/T basis."""
    base = np.stack(np.meshgrid(*(np.fft.fftfreq(n) for n in shape), indexing="ij"), -1)
    extended = base[..., None, :] + ALIASES
    folded = fold_bz(extended, lattice_A).reshape(-1, 3)
    qphys = folded / lattice_A
    mag = np.linalg.norm(qphys, axis=1)
    longitudinal = np.zeros_like(qphys)
    np.divide(qphys, mag[:, None], out=longitudinal, where=mag[:, None] > 0)
    transverse = np.cross([0, 0, 1], longitudinal)
    norm = np.linalg.norm(transverse, axis=1)
    np.divide(transverse, norm[:, None], out=transverse, where=norm[:, None] > 0)
    transverse[norm == 0] = [1, 0, 0]
    basis = np.stack([longitudinal, transverse, np.cross(longitudinal, transverse)], axis=1)
    basis[mag == 0] = np.eye(3)
    return extended, folded, basis.astype(np.float32)


def nearest_index(q, shape):
    """Nearest extended-zone mesh vectors and rows (analytic FCC alias lookup)."""
    n = np.asarray(shape)
    h = np.rint(np.asarray(q) * n).astype(np.int64)
    bare = h % n
    signed = (bare + n // 2) % n - n // 2
    parity = ((h - signed) // n) & 1
    alias = ALIAS_OF_PARITY[parity @ [4, 2, 1]]
    return np.ravel_multi_index((*np.moveaxis(bare, -1, 0), alias), (*shape, 4)), h / n


def registration(sites, meta, taper_cells):
    shape = np.asarray(meta["repeats"], dtype=np.int64)
    cell = np.asarray(meta["cell_A"], dtype=float)
    origin = np.asarray(meta["cell_origin_A"], dtype=float)
    case = meta["case"]
    periodic = meta["pbc"] == [True, True, True]
    if (shape.shape != (3,) or np.any(shape <= 0) or cell.shape != (3, 3)
            or origin.shape != (3,) or not np.allclose(cell, np.diag(cell.diagonal()))
            or (not periodic and meta["pbc"] != [True, True, False]) or meta["velocity_unit"] != "A/ps"):
        raise ValueError(f"{case}: expected xyz-aligned FCC-derived periods, xy or xyz PBC, and Å/ps velocities")
    if periodic and (taper_cells or meta.get("lateral_guard_A", 0) or "damped" in sites):
        raise ValueError(f"{case}: a periodic comparison requires zero z taper and no bath mask")
    lattice_A = cell.diagonal() / shape
    if not np.all(np.isfinite(origin)) or np.any(lattice_A <= 0):
        raise ValueError(f"{case}: expected finite origin and positive registered lattice periods")
    az = lattice_A[2]
    ids, xyz, sp = sites["id"], sites["site_xyz"], sites["species"]
    if (ids.ndim != 1 or xyz.shape != (len(ids), 3) or sp.shape != ids.shape
            or len(ids) == 0 or np.any(np.diff(ids) <= 0) or not np.all(np.isfinite(xyz))):
        raise ValueError(f"{case}: site registry must have unique increasing IDs and xyz for each atom")
    if np.issubdtype(sp.dtype, np.integer):
        pd, d = sp == 1, sp == 2
    else:
        pd, d = np.isin(sp, ["Pd", "1"]), np.isin(sp, ["D", "2"])
    if np.any(~(pd | d)) or not np.any(pd):
        raise ValueError(f"{case}: site registry must identify Pd and D")
    m = np.asarray(meta.get("masses_amu", [106.42, 2.01410177812]), dtype=float)
    if m.shape != (2,) or not np.all(np.isfinite(m)) or np.any(m <= 0):
        raise ValueError(f"{case}: invalid atomic masses")
    half_index = np.rint((xyz - origin) * (2 / lattice_A)).astype(np.int64)
    if not np.allclose(xyz, origin + (lattice_A / 2) * half_index, rtol=0, atol=.001):
        raise ValueError(f"{case}: site_xyz must be ideal registration coordinates, not relaxed positions")
    half_index[:, :2] %= 2 * shape[:2]
    if periodic:
        half_index[:, 2] %= 2 * shape[2]
    if (np.any(half_index[:, 2] < 0) or np.any(half_index[:, 2] >= 2 * shape[2])
            or np.any((half_index.sum(axis=1) % 2) != d)):
        raise ValueError(f"{case}: site outside registered FCC Pd/octahedral D sublattices")
    guard = origin[2] + az * shape[2] if periodic else float(meta["guard_start_z_A"])
    if not np.isfinite(guard) or not origin[2] < guard <= origin[2] + az * shape[2] + .001:
        raise ValueError(f"{case}: guard start must be in (z_origin, z_origin + nz*a_z]")
    z = origin[2] + (az / 2) * half_index[:, 2]
    take = z < guard - 1e-8
    if "damped" in sites:
        damped = sites["damped"]
        if damped.shape != ids.shape or damped.dtype != np.bool_:
            raise ValueError(f"{case}: damped must be a bool per registered atom ID")
        take &= ~damped
    elif meta.get("lateral_guard_A", 0):
        raise ValueError(f"{case}: need exact bath-member IDs for laterally damped production")
    shape[2] = int(np.ceil((guard - origin[2]) / az - 1e-8))
    shape = tuple(int(n) for n in shape)
    w = np.ones(len(ids))
    if taper_cells:
        # At the free surface w>0; a half-layer offset keeps surface sites sampled.
        # At the guard the window goes to zero before noise/dragged atoms enter.
        distance = np.minimum(z - origin[2] + az / 4, guard - z)
        w = np.sin(.5 * np.pi * np.clip(distance / (taper_cells * az), 0, 1))**2
    slots = []
    for j, selected in enumerate((pd, d)):
        col = np.flatnonzero(selected & take)
        if j == 0 and not np.any(w[col] > 0):
            raise ValueError(f"{case}: no Pd in the undamped analysis aperture")
        ind = half_index[col]
        basis_lookup = np.full(8, -1, dtype=int)
        basis_lookup[BASES[j] @ [4, 2, 1]] = np.arange(4)
        b = basis_lookup[(ind % 2) @ [4, 2, 1]]
        idx = np.ravel_multi_index((*np.moveaxis(ind // 2, -1, 0), b), (*shape, 4))
        if len(np.unique(idx)) != len(idx):
            raise ValueError(f"{case}: multiple atoms registered to one {SPECIES[j]} site")
        slots.append((col, idx, (np.sqrt(m[j]) * w[col]).astype(np.float32), float(w[col] @ w[col]),
                      float(w[col].sum())))
    return shape, lattice_A, slots


def spectrum(v, slots, shape, extended, basis, window, step, starts, sed, *,
             scratch=None, accumulated=0, axial=None):
    """Add Hann periodograms; return direct-energy sum for the same windows."""
    n = len(window)
    nf = n // 2 + 1
    nq = len(basis)
    dE = H_MEV_PS / (n * step)
    norm = float(window.astype(float) @ window.astype(float))
    expected = np.zeros(2)
    onesided = np.full(nf, 2 / (n * norm * dE))
    onesided[0] *= .5
    if n % 2 == 0:
        onesided[-1] *= .5
    buffer = np.zeros((nq, 3), dtype=np.complex64)
    for j, (col, idx, amplitude, _, _) in enumerate(slots):
        if not len(col):
            continue  # New SED file and force-control arrays are zero-filled.
        phase = (np.exp(-1j * np.pi * (extended @ BASES[j].T)) / 2).astype(np.complex64)
        freq_shape = (nf, len(col), 3)
        freq_bytes = nf * len(col) * 3 * np.dtype(np.complex64).itemsize
        # Store per-frequency spatial input; only bounded time tiles are gathered.
        stage = tempfile.TemporaryFile(dir=scratch) if freq_bytes > 256 << 20 else nullcontext()
        with stage as backing:
            freq = (np.memmap(backing, dtype=np.complex64, mode="w+", shape=freq_shape) if backing
                    else np.empty(freq_shape, dtype=np.complex64))
            tile = max(1, min(4096, 8 * 1024**2 // (3 * n * 4)))
            for segment, start in enumerate(starts):
                frames = v[start:start+n]
                for i in range(0, len(col), tile):
                    k = slice(i, i + tile)
                    x = np.ascontiguousarray(frames[:, col[k], :].transpose(1, 2, 0))
                    if not np.all(np.isfinite(x)):
                        raise ValueError(f"non-finite velocity in {SPECIES[j]} starting frame {start}")
                    x *= amplitude[k, None, None]
                    if axial is not None:
                        # idx is C-order (ix,iy,iz,basis). These are the exact same
                        # spatial phases as the all-q transform, with no time taper.
                        z = (idx[k] // 4) % shape[2] + .5 * BASES[j, idx[k] % 4, 2]
                        cp = np.exp((-2j*np.pi / shape[2]) * np.arange(axial.shape[2])[:, None] * z) / np.sqrt(nq)
                        a = axial[j, start:start+n]
                        a.real += np.einsum("qi,ict->tqc", cp.real, x, dtype=np.float64)
                        a.imag += np.einsum("qi,ict->tqc", cp.imag, x, dtype=np.float64)
                    x *= window
                    expected[j] += np.einsum("ijk,ijk->", x, x, dtype=np.float64) / norm
                    freq[:, k] = np.fft.rfft(x, axis=-1).conj().transpose(2, 0, 1)
                for e in range(nf):
                    buffer[idx] = freq[e]
                    f = np.fft.fftn(buffer.reshape(*shape, 4, 3), axes=(0, 1, 2), norm="ortho")
                    unfolded = (phase @ f).reshape(nq, 3)
                    modes = np.einsum("qij,qj->qi", basis, unfolded)
                    power = onesided[e] * (modes.real**2 + modes.imag**2)
                    if accumulated or segment:
                        sed[j, e] += power
                    else:
                        sed[j, e] = power
                del frames
            del freq
        buffer[idx] = 0
        del phase
    return expected


def paths_data(sed, shape, folded):
    data = {key: [] for key in ("path_id", "path_t", "path_q_index", "path_q_rlu", "path_q_folded_rlu", "path_q_miss_rlu", "path_power")}
    for line, (_, a, b) in enumerate(PATHS):
        a, b = np.asarray(a), np.asarray(b)
        delta = b - a
        # Sample the fastest in-plane change, or the full normal grid for [001].
        lateral = np.abs(delta[:2]) * np.asarray(shape[:2])
        steps = max(1, int(np.ceil(np.max(lateral) if np.any(lateral) else abs(delta[2]) * shape[2])))
        targets = a + np.linspace(0, 1, steps + 1)[:, None] * delta
        rows, actual = nearest_index(targets, shape)
        for i in np.sort(np.unique(rows, return_index=True)[1]):
            r, q = rows[i], actual[i]
            data["path_id"].append(line)
            data["path_t"].append(np.dot(q - a, delta) / np.dot(delta, delta))
            data["path_q_index"].append(r)
            data["path_q_rlu"].append(q)
            data["path_q_folded_rlu"].append(folded[r])
            data["path_q_miss_rlu"].append(np.linalg.norm(targets[i] - q))
            data["path_power"].append(sed[:, :, r, :].copy())
    return {key: np.asarray(value) for key, value in data.items()}


def reference_data(sed, shape, folded, basis, files, meta):
    rows, powers = [], []
    for path in files:
        with path.open(newline="", encoding="utf-8") as file:
            for record in csv.DictReader(file):
                q = np.array([float(record[f"q_{axis}"]) for axis in ("h", "k", "l")])
                row, actual = nearest_index(q, shape)
                # If the first-zone tie alters the longitudinal axis, only the trace
                # is available in the requested direction. Γ also has no L/T axis.
                comparable = np.linalg.norm(np.cross(actual, folded[row])) < 1e-9 and np.any(actual != 0)
                pol = record["polarization"].lower()
                reference_branch = record.get("branch", "").lower()
                held_pd = "held-pd" in reference_branch
                if held_pd or reference_branch.startswith(("o", "d")) or pol.startswith(("lo", "to")):
                    band = 1
                elif reference_branch.startswith("a") or pol.startswith(("la", "ta")):
                    band = 0
                else:
                    raise ValueError(f"{path.name}: unrecognized reference branch {reference_branch!r}")
                channels = [0, 1, 2]
                axes = ("x", "y", "z") if not np.any(actual) else CHANNELS
                cart = {"[100]": 0, "[010]": 1, "[001]": 2}.get(pol)
                if cart is not None:
                    aligned = np.flatnonzero(np.abs(basis[row, :, cart]) >= 1 - 1e-7)
                    if aligned.size:
                        channels = [int(aligned[0])]
                elif comparable and pol.startswith("l"):
                    channels = [0]
                elif comparable and pol.startswith("t"):
                    channels = [1, 2]
                channel = "+".join(axes[k] for k in channels) if len(channels) < 3 else "trace"
                projection = np.sum(sed[band, :, row, :][:, channels], axis=-1)
                rows.append({**record, "model_case": meta["case"], "model_loading": meta["loading"],
                             "model_temperature_K": meta["temperature_K"], "model_species": SPECIES[band],
                             "model_channel": channel, "model_band": BANDS[band][0], "model_q_index": int(row),
                             "comparison_kind": "held-Pd curvature vs mobile D spectrum, not matched eigenvalues" if held_pd
                             else "neutron energy vs species-projected velocity continuum, no intensity equivalence",
                             "model_q_rlu": actual.tolist(), "model_q_folded_rlu": folded[row].tolist(),
                             "model_q_miss_rlu": float(np.linalg.norm(actual - q))})
                powers.append(projection.copy())
    return {"reference_rows": np.asarray(json.dumps(rows, ensure_ascii=False)),
            "reference_power": np.asarray(powers, dtype=np.float32).reshape(len(rows), sed.shape[1])}


def manifest_segments(source, base, n, stride, first_step):
    expected = first_step
    for line_no, line in enumerate(source, 1):
        step_string, sep, path = line.rstrip("\r\n").partition("\t")
        if not sep or not path:
            raise ValueError(f"manifest line {line_no}: expected first_step<TAB>velocity.npy")
        step = int(step_string)
        if step != expected:
            raise ValueError(f"manifest line {line_no}: expected timestep {expected}, received {step}")
        expected += n * stride
        yield step, base / path


def coherent_axial(chunks, dt):
    """Long-record axial direction spectra for ±k and Γ, consistently normalized."""
    velocity = np.concatenate(chunks, axis=1)
    n = velocity.shape[1]
    window = np.sin(np.pi * np.arange(n) / n)**2
    z = np.fft.ifft(velocity * window[None, :, None, None], axis=1)
    nf = n // 2 + 1
    # Spatial conjugacy of the raw real velocities: V(-q,t)=V(q,t)*.
    opposite = (-np.arange(nf)) % n
    raw = np.concatenate([z[:, opposite, :0:-1].conj(), z[:, :nf]], axis=2)
    factor = 2*n / ((window @ window) * (H_MEV_PS / (n * dt)))
    power = (factor * np.abs(raw)**2).astype(np.float32)
    power[:, 0] *= .5
    if n % 2 == 0:
        power[:, -1] *= .5
    return velocity, H_MEV_PS * np.fft.rfftfreq(n, dt), power


def reduce_sed(v, sites, meta, out, n, advance, taper, reference, *,
               scratch=None, manifest=None, required_segments=None, accumulator=None):
    shape, lattice_A, slots = registration(sites, meta, taper)
    nat = len(sites["id"])
    dt = float(meta["frame_dt_ps"])
    streaming = manifest is not None
    compact = suffixed(out, ".npz")
    if streaming and compact.exists():
        raise FileExistsError(f"choose a new stream output prefix; complete result already exists: {compact}")
    n = len(v) if n is None else n
    advance = n if advance is None else advance
    if n < 8 or not 0 < advance <= n or not np.isfinite(dt) or dt <= 0:
        raise ValueError("need >=8 frames, valid sample dt and 1 <= advance <= segment_frames")
    if streaming and (advance != n or not required_segments or required_segments < 1):
        raise ValueError("stream needs a declared positive segment count and cannot overlap")

    def validate_vel(vel, fixed_frames=False):
        if (vel.dtype != np.float32 or vel.ndim != 3 or vel.shape[1:] != (nat, 3)
                or len(vel) < n or (fixed_frames and len(vel) != n)):
            raise ValueError("need float32 NPY [frame, sorted-ID atom, 3] and the declared segment length")

    if not streaming:
        validate_vel(v)
    extended, folded, basis = reciprocal(shape, lattice_A)
    window = np.square(np.sin(np.pi * np.arange(n) / n)).astype(np.float32)
    energy = H_MEV_PS * np.fft.rfftfreq(n, dt)
    dE = energy[1]
    evidence = suffixed(out, ".sed.npy")
    partial = suffixed(out, ".sed.pending.npy")
    sed = np.lib.format.open_memmap(partial, mode="w+", dtype=np.float32,
                                   shape=(2, len(energy), len(folded), 3))
    expected = np.zeros(2)
    run_info, axial_data, segment_steps, chunks = {}, {}, [], []
    if accumulator is not None:
        if not streaming or accumulator.n != n or accumulator.powers.shape != sed.shape:
            raise ValueError("incompatible raw spectral accumulator")
        # Copy, never normalize the committed raw sum in place.
        for species in range(2):
            for e in range(len(energy)):
                sed[species, e] = accumulator.powers[species, e]
        expected = accumulator.expected.copy()
        segment_steps = list(accumulator.steps)
        chunks = list(accumulator.chunks)
    nq_long = min(3, shape[2])
    if streaming:
        for step, path in manifest:
            if len(segment_steps) >= required_segments:
                raise ValueError("received more velocity segments than declared")
            frame_data = np.load(path, mmap_mode="r", allow_pickle=False)
            validate_vel(frame_data, fixed_frames=True)
            axial = np.zeros((2, n, nq_long, 3), dtype=np.complex128)
            expected += spectrum(frame_data, slots, shape, extended, basis, window, dt, [0], sed,
                                 scratch=scratch, accumulated=len(segment_steps), axial=axial)
            del frame_data
            chunks.append(axial)
            segment_steps.append(step)
            print(json.dumps({"segment_consumed": str(path), "first_step": step}), flush=True)
        count = len(segment_steps)
        if count != required_segments:
            raise ValueError(f"manifest ended at {count} segments; expected {required_segments}")
        observed_frames = used_frames = count * n
        velocity, long_energy, long_power = coherent_axial(chunks, dt)
        axial_file = suffixed(out, ".axial.npy")
        axial_partial = suffixed(out, ".axial.pending.npy")
        np.save(axial_partial, velocity, allow_pickle=False)
        axial_data = {"axial_energy_meV": long_energy, "axial_power": long_power,
                      "axial_kz_rlu": np.arange(1-nq_long, nq_long) / shape[2]}
        run_info = {"native_first_steps": segment_steps,
                    "native_first_step": segment_steps[0],
                    "native_last_step": segment_steps[-1] + (n - 1) * meta["frame_stride"],
                    "coherent_axial_file": axial_file.name,
                    "coherent_axial_shape_order": "species,time,nonnegative kz order,x/y/z",
                    "coherent_axial_ps": used_frames * dt, "coherent_axial_bin_meV": long_energy[1],
                    "coherent_axial_positive_kz_rlu": (np.arange(nq_long) / shape[2]).tolist()}
    else:
        observed_frames = len(v)
        starts = list(range(0, observed_frames - n + 1, advance))
        count, used_frames = len(starts), starts[-1] + n
        expected = spectrum(v, slots, shape, extended, basis, window, dt, starts, sed, scratch=scratch)
    expected /= count
    dos = np.empty((2, len(energy)), dtype=np.float64)
    for species in range(2):
        for e in range(len(energy)):
            if count > 1:
                sed[species, e] /= count
            dos[species, e] = np.sum(sed[species, e], dtype=np.float64)
    sed.flush()
    measured = np.sum(dos, axis=1) * dE
    if not np.allclose(measured, expected, rtol=8e-6, atol=1e-12):
        raise ArithmeticError(f"velocity SED failed Parseval: q sum {measured}, direct input {expected}")
    weights = np.array([x[3] for x in slots])
    temperatures = [float(x / (3*w) * AMU_AV2_OVER_KB_K) if w else None for x, w in zip(measured, weights)]
    summary = {
        "format": "g17-fcc001-sed-v1", "case": meta["case"], "loading": meta["loading"],
        "temperature_K": meta["temperature_K"], "registered_depth_A": meta["repeats"][2] * lattice_A[2],
        "pbc": meta["pbc"],
        "registered_lattice_A_xyz": lattice_A.tolist(), "repeats": meta["repeats"], "grid_shape": shape,
        "q_count": len(folded), "q_axes": "2π/a_j of registered [100],[010],[001]; " +
        ("xyz PBC mesh" if meta["pbc"][2] else "xy PBC mesh, kz directional"),
        "q_spacing_rlu": [1 / x for x in shape], "q_spacing_Ainv": (2*np.pi / (lattice_A * shape)).tolist(),
        "sed_shape_order": "species,positive_frequency,q,polarization",
        "sed_file": evidence.name, "species_order": SPECIES, "channels_at_q_zero": ("x", "y", "z"),
        "q_index_order": "C-order (ix, iy, iz, alias); fftfreq axis order, four aliases per cell",
        "q_aliases_rlu": ALIASES.tolist(),
        "channels_elsewhere": CHANNELS, "guard_start_z_A": meta.get("guard_start_z_A"),
        "window_taper_cells": taper, "aperture_depth_A": (meta["guard_start_z_A"] - meta["cell_origin_A"][2]
                                                         if not meta["pbc"][2] else meta["repeats"][2] * lattice_A[2]),
        "lateral_guard_A": meta.get("lateral_guard_A", 0), "exact_bath_membership_used": "damped" in sites,
        "used_atoms_by_species": [len(x[0]) for x in slots], "effective_atoms_by_species": weights.tolist(),
        "site_occupancy_of_aperture_grid": [len(slot[0]) / len(folded) for slot in slots],
        "ideal_plane_wave_off_q_fraction": [float(1 - slot[4]**2 / (len(folded)*w)) if w else None
                                            for w, slot in zip(weights, slots)],
        "off_q_fraction_definition": "static ideal plane wave, leakage from occupation and taper alone, not a measured linewidth",
        "observed_frames": observed_frames, "used_frames": used_frames, "frame_dt_ps": dt,
        "segment_frames": n, "segment_ps": dt * n, "segment_advance_frames": advance,
        "segments": count, "energy_bin_meV": dE, "nyquist_meV": .5 * H_MEV_PS / dt,
        "last_energy_bin_meV": energy[-1],
        "window": "periodic Hann; ENBW=1.5 bins, isolated-tone power FWHM≈1.44 bins",
        "window_enbw_meV": 1.5 * dE, "tone_power_fwhm_meV": 1.44 * dE,
        "readout_bands_meV": BANDS,
        "apparent_width": "half-height width of the connected highest lobe, no resolution subtraction or lifetime fit",
        "damping_scope": ("no bath during periodic trajectory" if meta["pbc"][2]
                          else "bath IDs omitted, their coupling to retained atoms remains in the dynamics"),
        "spectral_power_mass_v2": measured.tolist(), "direct_windowed_mass_v2": expected.tolist(),
        "velocity_temperature_proxy_K": temperatures,
        "upper_20pct_nyquist_power_fraction": [float(np.sum(x[energy >= .4 * H_MEV_PS / dt]) / np.sum(x))
                                               if power else None for x, power in zip(dos, measured)],
        **{key: meta[key] for key in ("model", "model_sha256", "trajectory_kind", "dt_ps", "frame_stride",
                                       "velocity_cell_A", "native_velocity_sha256", "native_first_step", "native_last_step")
           if key in meta},
        **run_info,
    }
    compact_partial = suffixed(out, ".pending.npz")
    np.savez_compressed(compact_partial, energy_meV=energy, dos=dos,
                        summary=np.asarray(json.dumps(summary, ensure_ascii=False)),
                        **paths_data(sed, shape, folded), **reference_data(sed, shape, folded, basis, reference, meta),
                        **axial_data)
    del sed
    partial.replace(evidence)
    if streaming:
        axial_partial.replace(axial_file)
    compact_partial.replace(compact)


def apparent_fwhm(energy, power, index):
    """Half-height width of the connected peak lobe, without baseline subtraction."""
    half = power[index] / 2
    left = np.flatnonzero(power[:index] < half)
    right = np.flatnonzero(power[index+1:] < half)
    if not left.size or not right.size:
        return None
    j, k = left[-1], index + 1 + right[0]
    lo = np.interp(half, power[j:j+2], energy[j:j+2])
    hi = np.interp(half, power[k-1:k+1][::-1], energy[k-1:k+1][::-1])
    return float(hi - lo)


def band_stats(E, values, lo, hi):
    mask = (E >= lo) & (E <= hi)
    e, p = E[mask], values[mask]
    total, sub = np.sum(values), np.sum(p)
    if not total or not sub:
        return (None,) * 5
    index = int(np.argmax(p))
    centroid = np.dot(e, p) / sub
    return e[index], centroid, np.sqrt(np.dot((e - centroid)**2, p) / sub), sub / total, apparent_fwhm(e, p, index)


def reference_rows(compact):
    energy = compact["energy_meV"]
    for row, power in zip(json.loads(str(compact["reference_rows"])), compact["reference_power"]):
        _, lo, hi = next(x for x in BANDS if x[0] == row["model_band"])
        peak, centroid, spread, weight, width = band_stats(energy, power, lo, hi)
        ref_energy = float(row["energy_meV"])
        ref_power = float(np.interp(ref_energy, energy, power)) if energy[0] <= ref_energy <= energy[-1] else None
        # No branch assignment: compare the marker to the velocity power there
        # as well as showing the strongest broad-band bin elsewhere at that q.
        max_power = np.max(power)
        row.update(band_max_bin_meV=peak, band_centroid_meV=centroid, band_rms_spread_meV=spread,
                   band_fraction=weight, apparent_lobe_fwhm_meV=width, hann_tone_fwhm_meV=1.44 * energy[1],
                   model_power_at_ref_energy=ref_power,
                   model_power_at_ref_over_q_max=ref_power / float(max_power) if ref_power is not None and max_power else None,
                   band_max_minus_ref_meV=peak - ref_energy if peak is not None else None)
        yield row


def consume(compact, out):
    info = json.loads(str(compact["summary"]))
    energy = compact["energy_meV"]
    dos = compact["dos"]
    fractions = np.divide(dos, np.sum(dos, axis=1, keepdims=True) * energy[1], out=np.zeros_like(dos),
                          where=np.sum(dos, axis=1, keepdims=True) > 0)
    total = np.sum(dos, axis=0)
    with suffixed(out, ".dos.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(("energy_meV", "Pd_mass_v2_per_meV", "D_mass_v2_per_meV", "Pd_unit_area_per_meV",
                    "D_unit_area_per_meV", "total_unit_area_per_meV"))
        w.writerows(zip(energy, *dos, *fractions, total / (np.sum(total) * energy[1])))
    with suffixed(out, ".paths.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(("path", "path_fraction", "q_index", "q_h", "q_k", "q_l", "folded_h", "folded_k", "folded_l",
                    "miss_rlu", "species", "velocity_axis", "band", "band_max_bin_meV", "band_centroid_meV",
                    "band_rms_spread_meV", "band_fraction", "apparent_lobe_fwhm_meV"))
        for i, t, index, q, fold, miss, block in zip(*(compact[k] for k in
                ("path_id", "path_t", "path_q_index", "path_q_rlu", "path_q_folded_rlu", "path_q_miss_rlu", "path_power"))):
            for sp, s in enumerate(SPECIES):
                for j, axis in enumerate(info["channels_at_q_zero"] if not np.any(fold) else CHANNELS):
                    for band, lo, hi in BANDS:
                        result = band_stats(energy, block[sp, :, j], lo, hi)
                        if result[0] is not None:
                            w.writerow((PATHS[i][0], t, index, *q, *fold, miss, s, axis, band, *result))
    refs = list(reference_rows(compact))
    ref_path = suffixed(out, ".reference.csv")
    with ref_path.open("w", newline="", encoding="utf-8") as f:
        fields = list(dict.fromkeys(k for row in refs for k in row))
        if fields:
            w = csv.DictWriter(f, fields)
            w.writeheader()
            w.writerows(refs)
        else:
            f.write("dataset,energy_meV,model_q_index,band_max_bin_meV\n")
    if "axial_power" in compact:
        long_e, kz, power = (compact[key] for key in ("axial_energy_meV", "axial_kz_rlu", "axial_power"))
        with suffixed(out, ".axial.csv").open("w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(("kz_rlu", "kz_Ainv", "species", "axis", "energy_bin_meV", "acoustic_max_bin_meV",
                        "acoustic_centroid_meV", "acoustic_rms_spread_meV", "acoustic_fraction", "apparent_lobe_fwhm_meV"))
            for i, k in enumerate(kz):
                for s, species in enumerate(SPECIES):
                    for axis, name in enumerate(("x", "y", "z")):
                        result = band_stats(long_e, power[s, :, i, axis], *BANDS[0][1:])
                        if result[0] is not None:
                            w.writerow((k, k*2*np.pi/info["registered_lattice_A_xyz"][2], species, name, long_e[1], *result))
    suffixed(out, ".summary.json").write_text(json.dumps(info, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def plot(compact, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    info = json.loads(str(compact["summary"]))
    energy = compact["energy_meV"]
    e = energy <= 105
    path_id, t, path_power = (compact[k] for k in ("path_id", "path_t", "path_power"))
    refs = [r for r in json.loads(str(compact["reference_rows"]))
            if r.get("source_kind", "measured").lower() in {"measured", "neutron"}]
    conditions = sorted({(float(r["loading"]), float(r["temperature_K"])) for r in refs})
    colors = dict(zip(conditions, ("#73fbd3", "#45c4ff", "#f5ed7b", "#beedb0"), strict=False))
    fig, axes = plt.subplots(2, len(PATHS) + 1, figsize=(16, 6.2), sharey=True, layout="constrained")
    for j, species in enumerate(SPECIES):
        for k, (name, start, end) in enumerate(PATHS):
            ax = axes[j, k]
            mask = path_id == k
            # Plot normalized trace, not a fitted dispersion or neutron intensity.
            p = path_power[mask, j][:, e].sum(axis=-1)
            if np.any(p > 0):
                hi = np.quantile(p[p > 0], .99)
                ax.pcolormesh(t[mask], energy[e], np.log1p(80 * p.T / hi), shading="nearest", cmap="magma", vmin=0)
            else:
                ax.text(.5, .5, f"No {species} signal", transform=ax.transAxes, ha="center")
            delta = np.asarray(end) - start
            for row in refs:
                if row["model_species"] != species:
                    continue
                q = np.array([float(row[f"q_{s}"]) for s in ("h", "k", "l")])
                fraction = np.dot(q - start, delta) / np.dot(delta, delta)
                if -1e-6 <= fraction <= 1 + 1e-6 and np.linalg.norm(q - start - fraction * delta) < 1e-5:
                    en = float(row["energy_meV"])
                    error = float(row.get("denergy_meV") or 0.)
                    color = colors.get((float(row["loading"]), float(row["temperature_K"])), "#45c4ff")
                    ax.errorbar(fraction, en, yerr=error, fmt="o", markersize=3, linewidth=.6,
                                mfc="none", mec=color, ecolor=color)
            ax.set(xlim=(-.025, 1.025), ylim=(0, min(105, energy[-1])), xlabel="path fraction")
            if j == 0:
                ax.set_title(name.removesuffix(" normal") if info.get("pbc", [True, True, False])[2] else name)
            if k == 0:
                ax.set_ylabel(f"{species} energy (meV)")
        dos = compact["dos"][j]
        if np.any(dos > 0):
            axes[j, -1].plot(dos[e] / (np.sum(dos) * energy[1]), energy[e])
        axes[j, -1].set_xlabel("Velocity DOS (meV⁻¹)")
    axes[0, -1].set_title("All-q unit-area DOS")
    for condition, color in colors.items():
        axes[0, -1].add_line(Line2D([], [], marker="o", linestyle="none", markerfacecolor="none",
                                       markeredgecolor=color, label=f"neutron x={condition[0]:g}, {condition[1]:g} K"))
    if colors:
        axes[0, -1].legend(loc="upper right", fontsize=7, frameon=False)
    direction = "fully periodic comparison" if info.get("pbc", [True, True, False])[2] else "z is directional"
    fig.suptitle(f"{info['case']}: x={info['loading']:.4g}, T={info['temperature_K']:g} K  |  "
                 f"nearest sampled q; {direction}; color is log velocity power, not neutron intensity")
    fig.savefig(suffixed(out, ".png"), dpi=130)
    plt.close(fig)
    if "axial_power" in compact:
        long_e, kz, power = (compact[key] for key in ("axial_energy_meV", "axial_kz_rlu", "axial_power"))
        low = long_e <= min(10., BANDS[0][2])
        figure, grid = plt.subplots(2, len(kz), figsize=(2.4*len(kz), 4.5), squeeze=False, layout="constrained")
        for j, species in enumerate(SPECIES):
            for k, qz in enumerate(kz):
                ax = grid[j, k]
                for axis, name in enumerate(("x", "y", "z")):
                    ax.plot(long_e[low], power[j, low, k, axis], label=name, linewidth=.7)
                if j == 0:
                    ax.set_title(f"kz={qz:.4g} rlu")
                if k == 0:
                    ax.set_ylabel(f"{species} SED")
                if j == 1:
                    ax.set_xlabel("Energy (meV)")
        grid[0, -1].legend(fontsize=7, frameon=False)
        figure.suptitle(f"{info['case']}: coherent axial spectra over {info['coherent_axial_ps']:.4g} ps")
        figure.savefig(suffixed(out, ".axial.png"), dpi=130)
        plt.close(figure)


def force_controls(paths, out):
    """Independent driven-phase check using the saved native force eigenmodes."""
    dt, n = .004, 2048
    t = dt * np.arange(n)
    energy = H_MEV_PS * np.fft.rfftfreq(n, dt)
    window = np.square(np.sin(np.pi * np.arange(n) / n)).astype(np.float32)
    rows = []
    for label, source, mode, sp in zip(("Γ optical", "[001] finite-q acoustic L"), paths, (5, 2), (1, 0)):
        with np.load(source, allow_pickle=False) as ref:
            xyz, species, cell = (ref[key] for key in ("xyz_A", "species", "cell_A"))
            repeats = np.full(3, round((len(xyz) / 8)**(1/3)), dtype=int)
            a = cell[0, 0] / repeats[0]
            origin = xyz.min(axis=0)
            q = ref["q_fraction"]
            pred = float(ref["energy_meV"][mode])
            omega = float(ref["omega_fs"][mode]) * 1000
            polarization = ref["eigenvectors"][:, mode].reshape(2, 3)
            masses = np.array([106.42, 2.01410177812])
            ids = np.arange(1, len(xyz) + 1)
            sites = {"id": ids, "species": species, "site_xyz": xyz}
            meta = {"repeats": repeats, "cell_A": cell, "cell_origin_A": origin, "pbc": [True, True, False],
                    "velocity_unit": "A/ps", "case": label, "masses_amu": masses,
                    "guard_start_z_A": origin[2] + cell[2, 2]}
            shape, lattice_A, slots = registration(sites, meta, 0)
            row_index, actual_q = nearest_index(q, shape)
            if np.linalg.norm(actual_q - q) > 1e-10 or pred <= 0:
                raise ValueError(f"{source}: expected positive force eigenmode on the registered q mesh")
            extended, _, basis = reciprocal(shape, lattice_A)
            phase = (2*np.pi / a) * ((xyz - origin) @ q)
            motion = np.empty((n, len(ids), 3), dtype=np.float32)
            amplitude = polarization[species-1] / np.sqrt(masses[species-1, None])
            envelope = np.exp(1j*phase)[:, None] * amplitude
            for k, time in enumerate(t):
                motion[k] = np.real(np.exp(-1j * omega*time) * envelope)
            sed = np.empty((2, len(energy), len(basis), 3), dtype=np.float32)
            spectrum(motion, slots, shape, extended, basis, window, dt, [0], sed)
            power = np.sum(sed[sp], axis=-1)
            e_index, observed_q = np.unravel_index(np.argmax(power), power.shape)
            q_share = np.sum(power[:, row_index], dtype=float) / np.sum(power, dtype=float)
            if observed_q != row_index or abs(energy[e_index] - pred) > .51*energy[1] or q_share < .99999:
                raise ArithmeticError(f"{label}: incorrect SED concentration in q or energy for known input")
            rows.append({"mode": label, "native_mode_file": source.name, "model_sha256": str(ref["model_sha256"]),
                         "input": "phase-controlled velocity from a finite-difference EAM mode, not an MD trajectory",
                         "species_channel": SPECIES[sp], "q_rlu": q.tolist(), "q_index": int(row_index),
                         "force_energy_meV": pred, "observed_energy_bin_meV": energy[e_index],
                         "q_power_fraction": q_share, "samples": n, "frame_dt_ps": dt, "bin_meV": energy[1],
                         "apparent_halfmax_meV": apparent_fwhm(energy, power[:, row_index], e_index),
                         "hann_tone_fwhm_meV": 1.44*energy[1]})
    suffixed(out, ".force-control.json").write_text(json.dumps(rows, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--reduce", action="store_true")
    mode.add_argument("--tables", type=Path, metavar="COMPACT_NPZ")
    mode.add_argument("--plot", type=Path, metavar="COMPACT_NPZ")
    mode.add_argument("--force-controls", type=Path, nargs=2, metavar=("GAMMA_NPZ", "Q001_NPZ"))
    parser.add_argument("--out", type=Path, required=True, help="output prefix without suffix")
    parser.add_argument("--velocity", type=Path)
    parser.add_argument("--segment-manifest", help="TSV path/FIFO or '-' for stdin")
    parser.add_argument("--expected-segments", type=int, help="required total count for stream completeness")
    parser.add_argument("--first-step", type=int, help="expected first native timestep (or metadata native_first_step)")
    parser.add_argument("--scratch", type=Path, help="FFT scratch directory (default: output directory)")
    parser.add_argument("--sites", type=Path)
    parser.add_argument("--metadata", type=Path)
    parser.add_argument("--segment-frames", type=int, help="default: use full trajectory as one Hann segment")
    parser.add_argument("--advance-frames", type=int, help="default: non-overlapping segments")
    parser.add_argument("--z-taper-cells", type=float, default=4.)
    parser.add_argument("--reference", type=Path, action="append", default=[], help="optional measured or GPAW CSV; repeatable")
    arg = parser.parse_args()
    if arg.reduce:
        if (bool(arg.velocity) == bool(arg.segment_manifest) or not (arg.sites and arg.metadata)
                or not np.isfinite(arg.z_taper_cells) or arg.z_taper_cells < 0):
            parser.error("--reduce requires exactly one input (--velocity or --segment-manifest), --sites, --metadata, and nonnegative z taper")
        meta = json.loads(arg.metadata.read_text(encoding="utf-8"))
        kwargs = {"scratch": arg.scratch or arg.out.parent}
        with np.load(arg.sites, allow_pickle=False) as sites:
            if arg.segment_manifest:
                stride = meta.get("frame_stride")
                first_step = meta.get("native_first_step") if arg.first_step is None else arg.first_step
                if (not isinstance(stride, int) or isinstance(stride, bool) or stride <= 0 or not arg.segment_frames
                        or arg.expected_segments is None or arg.expected_segments < 1
                        or not isinstance(first_step, int) or isinstance(first_step, bool) or first_step < 0):
                    parser.error("stream requires native first step, frame_stride, --segment-frames and --expected-segments")
                dt_ps = meta.get("dt_ps")
                if dt_ps is not None and not np.isclose(dt_ps * stride, meta["frame_dt_ps"], rtol=2e-12, atol=0):
                    parser.error("metadata frame_dt_ps differs from dt_ps times frame_stride")
                manifest = Path(arg.segment_manifest)
                stdin = arg.segment_manifest == "-"
                with (nullcontext(sys.stdin) if stdin else manifest.open(encoding="utf-8")) as source:
                    reduce_sed(None, sites, meta, arg.out, arg.segment_frames, arg.advance_frames,
                               arg.z_taper_cells, arg.reference, required_segments=arg.expected_segments,
                               manifest=manifest_segments(source, manifest.parent, arg.segment_frames, stride, first_step),
                               **kwargs)
            else:
                v = np.load(arg.velocity, mmap_mode="r", allow_pickle=False)
                reduce_sed(v, sites, meta, arg.out, arg.segment_frames, arg.advance_frames,
                           arg.z_taper_cells, arg.reference, **kwargs)
    elif arg.force_controls:
        force_controls(arg.force_controls, arg.out)
    else:
        with np.load(arg.tables or arg.plot, allow_pickle=False) as compact:
            (consume if arg.tables else plot)(compact, arg.out)


if __name__ == "__main__":
    main()
