# G17 dilute GPAW reference — input only

Purpose: same periodic Pd27D O→T→O route as the two native candidate potentials. The G14 constrained trajectory supplies the initial path and signed host-relaxed T curvature, not the requested CI-NEB result. This does not restart G14 production.

From the extracted packet root, run `sha256sum -c SHA256SUMS`. Use the resident GPAW 26.7.0, ASE 3.29.0, Pd10/H PAWs and existing bounded systemd launcher with one thread per rank and the same `cgpaw` MPI backend. Archive the physical core placement, exact argv, stdout/stderr, rc and all native JSON/SCF logs in a fresh output directory. Do not include environment dumps or credentials. `PY` is the venv Python; `PAW` is the directory of the two exact PAW files; directories below must not preexist. Verify source-only replay first:

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export GPAW_MPI_BACKEND=cgpaw PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$PWD"
seed_sha=f54fa1fff029562646e8636ed63a8271e8c3331107c30a31e883bb2aeb30d49c
"$PY" hop_input.py --source g14 --output replay-hop-input.json
printf '%s  %s\n' "$seed_sha" replay-hop-input.json | sha256sum -c
```

Initial native run: 4 ranks on different physical cores, ≤8 h wall, no automatic restart, memory cap as agreed. Observe the first completed well and the first band evaluations for elapsed native cost and force movement. If extrapolated cost no longer fits the shared allocation, stop at a recorded iteration, do not add ranks or steps by default. The archived O/T references already start near stationarity. The early stop for exceeding the step limit is intentionally a nonzero terminal status, not a completed barrier.

```sh
mpiexec -n 4 "$PY" -u -m gpaw python -- hop_neb.py run \
  --input hop-input.json --input-sha256 "$seed_sha" --source g14 \
  --model pbe --paw "$PAW" --steps 16 --fmax 0.015 --output pbe-k2
```

Only after `pbe-k2/terminal.json` is `converged`, score both relaxed wells, both leg maxima and the tetrahedral position at the frozen k2 coordinates. Use 3 pinned ranks (27 full k points, no symmetry), ≤3 h, and report this as a **landmark mesh sensitivity**, not a separately refined NEB.

```sh
ref_sha=$(sha256sum pbe-k2/terminal.json | cut -d ' ' -f1)
mpiexec -n 3 "$PY" -u -m gpaw python -- hop_neb.py refine \
  --input hop-input.json --input-sha256 "$seed_sha" --source g14 \
  --paw "$PAW" --reference pbe-k2/terminal.json --reference-sha256 "$ref_sha" \
  --mesh 3 --all-peaks --output pbe-k3
```

Return case and per-file hashes plus the complete saved native JSON records and logs, including any failure. Partial NEB steps may be used only as explicit geometry restarts, not as reported peak energies. Send the first actionable status if the terminal or observer fails. Do not upload to a public release or deploy anything.
