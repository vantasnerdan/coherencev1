> Lead note, 2026-11-29: the archive `g16-pdd-size-128-comparison-20261129.tar.gz` (SHA-256 `22a6e01bae9d247e8a0e83c76c9c5756b6ef6c121814c386e3d32969881dc406`) was verified against its own list (`ARCHIVE-SHA256SUMS`). The replay commands below were run on the full archive with Phonopy 4.11.0 and the pinned runtime in `requirements.txt`. All 24 dispersion outputs and the three records (`size_sensitivity.json`, `exact_q_and_gamma.json`, `q_sensitivity.npz`) came out byte-identical to the saved ones. The 128-atom forces were computed by the lead on a second host (GPAW 26.7.0, Open MPI 5.0.11); their native return is in `archives/`. This directory leaves out the four `mesh.npz` spectra (27 MB), which the replay regenerates from the kept forces, and the native `scf.log` files, which carry machine paths. Both stay in the release asset. `SHA256SUMS` lists the files kept here.

# G16: 64→128 atom thermal size check

**Do not use the full-zone thermal correction in MD.** At fixed parent 16³ electronic mesh, the 300→3,000 K coupled stiffness changes by up to 0.285897 eV/Å² between 64 and 128 atoms. The 128-atom thermal signal itself peaks at 0.391456 eV/Å². The size tolerance is `max(0.002 eV/Å², 10% of the larger-cell thermal operator norm)` at each q. The largest difference in sorted heating-induced frequency shifts is 1.06097 THz; sorting is not branch tracking.

| q class in the 24³ grid | Count | Outside tolerance | Max stiffness movement (eV/Å²) |
|---|---:|---:|---:|
| Exact in both cells | 32 | 0 | 0.001610 |
| Exact only in 128 atoms | 32 | 32 | 0.285897 |
| Interpolated in both cells | 13,760 | 13,660 | 0.284316 |

Here an exact q satisfies `q @ S.T` integral for the supercell matrix with primitive translations as rows. Near agreement on the common exact set, alongside the large differences elsewhere, indicates unresolved real-space force-constant range. The second host used a different MPI and library build; the archive preserves that distinction. Agreement on shared points does not establish electronic-mesh convergence.

The independent raw clamped-Pd Γ sum gives **+43.31249% (64 atoms)** and **+43.20849% (128 atoms)**, consistent with +43.32208% for 16 atoms. This is the collective D-sublattice stiffness, not the on-site term or a low-excitation extrapolation. The full-zone ladder stops at 128 atoms; there are no further size or electronic-mesh jobs under this decision. How to represent electronic-temperature forces is deferred to the potential work.

## Inputs and saved files

- `archives/`: exact 128-atom deck and native-return archives. The native-return manifest distinguishes original point/specification bytes from path-redacted logs. `native-phonons/primitive4/` is the corresponding extracted input to the force reader. The exact 64-atom native forces are also present.
- `sources/`: exact per-cell producer snapshots; `src/` holds the Phonopy readers. Runtime requirement versions are in `requirements.txt`. Both temperatures and both cells use Phonopy 4.11.0 for replay. GPAW is not rerun here.
- `dispersion/`: raw and projected force constants, Phonopy structures, signed band paths and 24³ mesh arrays for both cells and temperatures.
- `records/`: `size_sensitivity.json` (`791d7a6f51ccbf6384103ca827963686d5fe5547edae41a68491154664ece819`), its q arrays, and `exact_q_and_gamma.json` (`45be5dd6fbe432a7a652916cd432c7acb43a424cdf7b91c128580de34058d691`). The original independently folded reference is included for the Γ/X clamped-D checks.

## Replay from the extracted packet

```bash
set -e
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
sha256sum -c SHA256SUMS
for cell in conventional2 primitive4; do
    for te in 300 3000; do
        python src/phonon_dispersion.py --root "native-phonons/$cell/k16/$te" \
            --cell "$cell" --mesh 16 --temperature-K "$te" \
            --folded records/folded-response.json --producer-sources "sources/$cell" \
            --output "replay/dispersion/$cell/k16/$te"
    done
done
python src/phonon_size_change.py --root replay/dispersion --mesh 16 --temperature-K 3000 \
    --smaller conventional2 --larger primitive4 --output replay/size
python src/size_q_diagnostic.py --root replay/dispersion --size replay/size \
    --output replay/exact_q_and_gamma.json
```

With the pinned numerical runtime the two JSONs can be compared against their saved counterparts. For a different library build use the physical arrays and recorded tolerances to compare results rather than replacing original hashes. This calculation is harmonic, fixed-volume, ordered stoichiometric bulk PdD. It does not cover defects, partial loading, or nonadiabatic/inhomogeneous electronic excitations.
