# G17 thermal GPAW reference — input only

Use only these corrected 300 K-target Nosé–Hoover samples. The initial Langevin pilot is not an input. Each v2 snapshot holds fixed cell, order, native atom IDs and exact coordinates; no relaxation, coordinate wrapping, frequency calculation, electronic temperature sweep or other changes. `D` identifies the physical isotope; the electronic calculation uses the corresponding H PAW. The exact position and atom IDs are read from a sealed frame on every evaluation.

From the extracted root, `sha256sum -c SHA256SUMS`. Let `PY` be the venv Python and `PAW` the resident setup directory. Set `CORES` to the six comma-separated physical core IDs reserved for this thermal lane, disjoint from the NEB lane. Use the existing reproducible transient systemd launcher with exact argv, affinity, stdout/stderr and rc; keep rank and math libraries at one thread. The runner fixes `cgpaw`, constrains the process to the lane and pins each rank after MPI initialization. No automatic restart. Allow up to 7 h whole lane and 65 min per point; as before, report measured progress when a point falls outside runtime expectation.

```sh
mkdir -p receipts
bash run_thermal_lane.sh "$PY" "$PAW" thermal-input thermal-dft "$CORES" receipts \
  4:x1-s2 3:x1-s2 4:x063-s2 3:x063-s2 4:x0-s2 3:x0-s2
```

GPAW 26.7.0 and ASE 3.29.0 required. The producer checks both pinned PAWs, exact frame hash, geometry and electronic checks. If a case fails, send the failed logs and terminal exit; do not overwrite its directory. Return `thermal-dft/` and `receipts/`, including the SHA-256 of every case and any SCF logs, under the existing unpublished draft channel. No credentials, environment dumps, public upload or deployment.
