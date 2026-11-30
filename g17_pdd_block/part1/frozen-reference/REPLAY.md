# Replay the frozen PdD reference

This capsule evaluates four configurations from one 301.214 K parent frame: bulk Pd₃₂D₂₀, its frozen deletion of Pd ID 128, and the exact corresponding D-free pair. It does not re-equilibrate the atoms or contain an impact trajectory. `sources/entry_4400.tar.gz` and `sources/entry_4401.tar.gz` are the original frame and LAMMPS-parent archives; `frames/` contains the byte-identical GPAW inputs extracted from the first archive. The candidate vectors and energies in these inputs are Marvin’s native EAM and ACE-D3 outputs, not regenerated labels. `frames/frames.json` pins both model files. The extra surface input from the original archive is not a member of the quartet.

## Replay saved outputs

Use Python 3.12 and the runtime versions in `requirements.txt`. The original native run used GPAW 26.7.0, ASE 3.29.0, Open MPI 4.1.6, and cGPAW MPI. Replay the reference from the archive root:

```bash
sha256sum -c SHA256SUMS
python src/read_reference.py --frames frames --root native --meshes 3 4 --output replay.json
cmp replay.json comparison.json
```

The reader checks the pinned coordinates, stable IDs, isotope masses, species, PBC, source and PAW identities, accepted settings, finite vectors and occupations. The balance subtraction removes Pd and D energy-zero offsets within each method. A nonzero force response is not atom motion; the energy is a conditional frozen contrast, not a relaxed vacancy formation free energy.

## Recompute the eight native GPAW points

Use an MPI-enabled Linux build with the same versions, and the exact PAW files from the team setup store or [GPAW's setup distribution](https://gpaw.readthedocs.io/setups/setups.html). The two setup hashes are listed in `PAW_SHA256SUMS`; the producer rejects different bytes. Choose six allowed physical CPU IDs; run one native point at a time unless the host has independent admitted cores and memory.

```bash
export PYTHON=/path/to/venv/bin/python PAW=/path/to/gpaw-setups
export CORES=0,1,2,3,4,5
export PYTHONPATH="$PWD/src" PYTHONDONTWRITEBYTECODE=1 GPAW_MPI_BACKEND=cgpaw
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for mesh in 3 4; do
    for frame in thermal-bulk thermal-vacancy matched-Pd-host matched-Pd-vacancy-host; do
        mpiexec --bind-to none -n 6 "$PYTHON" -u -m gpaw python -- "$PWD/src/reference_native.py" \
            "$frame" --mesh "$mesh" --frames "$PWD/frames" --paw "$PAW" --cores "$CORES" \
            --output "$PWD/recomputed/k$mesh/$frame" || exit
    done
done
"$PYTHON" src/read_reference.py --frames frames --root recomputed --meshes 3 4 --output recomputed-comparison.json
```

A fresh native run will have different output hashes and can differ numerically with MPI or BLAS. Compare energies and forces, not byte equality, against the saved reference and its observed mesh movement. These checks do not qualify the potential for another temperature, loading, a relaxed defect, surface, or fast collision. No thermal G16 correction is used here.
