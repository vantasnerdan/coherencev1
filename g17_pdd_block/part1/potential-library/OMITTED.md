# Files outside the repository

This directory is giuliano's integrated potential comparison, `g17-potential-library-comparison-20261130.tar.gz` (SHA-256 `10dfb482f8ac8024f6de62ec05b1dc8f7b3284c5a5082609b049353a307ff244`). `SHA256SUMS` lists all 649 members of that archive. The files below are the ones it lists that are not in this directory. They are available on request through vantasner.io.

- `hop/native/` (438 files): the native ACE-D3, Zhou and PBE NEB records, including the lead's redacted PBE return. They record machine paths.
- The 46 files listed below, which also record machine paths. Among them is `scripts/hop_input.py`, which `hop_compare.py` imports, so the hop reader runs from the archive and not from this directory.

The lead reran `scripts/thermal_compare.py` and `scripts/hop_compare.py` on the archive. `hop/hop.csv`, `thermal/comparison/forces.csv` and `thermal/comparison/energies.csv` came out byte for byte. `thermal/comparison/summary.json` differs only in its recorded file paths.

- `evidence/hop-fixed-g14.json`
- `evidence/nve-coarse.log`
- `evidence/nve-fine.log`
- `evidence/nvt-control.log`
- `evidence/partial-pbe-refusal.log`
- `evidence/thermal-k4-x063-s1-readout.json`
- `evidence/thermal-v2-g17-library-thermal-k5-mid/first-terminal-observer.json`
- `evidence/thermal-v2-g17-library-thermal-k5-mid/k5-x063-s1.log`
- `evidence/thermal-v2-g17-library-thermal-k5-mid/k5-x063-s2.log`
- `evidence/thermal-v2-g17-library-thermal-k5-mid/lane-terminal-observer.json`
- `evidence/thermal-v2-g17-library-thermal-k5-mid/service.argv`
- `evidence/thermal-v2-g17-library-thermal-k5-mid/start-observer.json`
- `evidence/thermal-v2-g17-library-thermal-v2-a/first-terminal-observer.json`
- `evidence/thermal-v2-g17-library-thermal-v2-a/k3-x0-s1.log`
- `evidence/thermal-v2-g17-library-thermal-v2-a/k3-x063-s1.log`
- `evidence/thermal-v2-g17-library-thermal-v2-a/k3-x1-s1.log`
- `evidence/thermal-v2-g17-library-thermal-v2-a/lane-terminal-observer.json`
- `evidence/thermal-v2-g17-library-thermal-v2-a/service.argv`
- `evidence/thermal-v2-g17-library-thermal-v2-a/start-observer.json`
- `evidence/thermal-v2-g17-library-thermal-v2-b/first-terminal-observer.json`
- `evidence/thermal-v2-g17-library-thermal-v2-b/k4-x0-s1.log`
- `evidence/thermal-v2-g17-library-thermal-v2-b/k4-x063-s1.log`
- `evidence/thermal-v2-g17-library-thermal-v2-b/k4-x1-s1.log`
- `evidence/thermal-v2-g17-library-thermal-v2-b/lane-terminal-observer-final-case.json`
- `evidence/thermal-v2-g17-library-thermal-v2-b/service.argv`
- `evidence/thermal-v2-g17-library-thermal-v2-b/start-observer.json`
- `hop/common-pbe-k2.json`
- `scripts/hop_input.py`
- `thermal/comparison/summary.json`
- `thermal/gpaw/k3/x0-s1/scf.log`
- `thermal/gpaw/k3/x063-s1/scf.log`
- `thermal/gpaw/k3/x1-s1/scf.log`
- `thermal/gpaw/k4/x0-s1/scf.log`
- `thermal/gpaw/k4/x063-s1/scf.log`
- `thermal/gpaw/k4/x1-s1/scf.log`
- `thermal/gpaw/k5/x063-s1/scf.log`
- `thermal/gpaw/k5/x063-s2/scf.log`
- `thermal/input/x0/console.log`
- `thermal/input/x0/log.lammps`
- `thermal/input/x0/md.in`
- `thermal/input/x063/console.log`
- `thermal/input/x063/log.lammps`
- `thermal/input/x063/md.in`
- `thermal/input/x1/console.log`
- `thermal/input/x1/log.lammps`
- `thermal/input/x1/md.in`
