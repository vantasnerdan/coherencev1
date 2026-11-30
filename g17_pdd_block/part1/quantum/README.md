# PdD0.63 P8 quantum science source capsule

Read `findings.md` for the paper, `figure_map.json` for the three decisive figures and their normalization/domains, and `movie.md` for an exact native-frame recommendation. Figure payloads are small CSV/JSON only. No native trajectories, images or PDFs are duplicated here.

Each figure has one render-ready JSON in `plot-data/`. Its underlying CSVs and analysis summaries are in `figures/`; `python3 source/plot_payloads.py` projects those existing tables into the three single-file payloads.

## Reproduce figure data from the original returned bytes

Restore the original quantum archive at `PART1/evidence/gpu-returns/ipi-P8-x063-ace-d3-original.tar.gz` and the original classical return tree at `PART1/evidence/gpu-returns/x063-ace-d3`. The additional exact classical raw coordinate file is asset812399715, `g17-x063-ace-d3-classical-position-force.bin`; its local restored name is `classical-position-force.bin` in that classical return directory. `figures/sources.json` binds every original member/file to SHA256 and byte count. The source script checks the quantum archive and classical raw hashes and uses the same registered site array for all three radial distributions.

```sh
python3 source/figure_data.py --part1 PART1 \
  --classical PART1/evidence/gpu-returns/x063-ace-d3/classical-position-force.bin \
  --out REGENERATED_FIGURE_DATA
python3 source/render_figures.py --data REGENERATED_FIGURE_DATA --out EXTERNAL_RENDER_DIRECTORY
```

`PART1` and the output names are command arguments to select one's own restored directories, not embedded host paths. Data reduction needs Python3.10+, NumPy and SciPy; optional rendering adds Matplotlib. `figures/measured_displacement_reference.json` is an independently cited, explicitly unmatched-state reference; it is generated from the source numbers/formula embedded in the reducer, not from the atomistic data. Rendering writes SVG files only to the requested external directory. Both scripts consume existing bytes and do not call i-PI or LAMMPS. Native generation is separate.

## Native generating inputs

`native/quantum.py` is the exact generating source returned with quantum asset805639153 (SHA256611167893167ebb84b382d6ebc208f79396817db77db45288afceb67290f74e0). `native/model.py`, `trajectory.py` and `observables.py` are exact dependencies from the frozen `evidence/native-resume-delta.tar.gz` source epoch (SHA25642d7c91e681f44ec339c0de1aa0a6e24c8029293f947029bad99953d5ecab0a5). The exact native source thermal state, registry, PBE+D3 potential and archived `input.xml`/`in.client`/`initial.extxyz` are included. The original quantum deck's relative paths are preserved, not silently edited. `native/reproduce.sh` uses that original generator to emit correct new relative paths and a unique socket in a fresh output directory. It requires i-PI3.3.1, ASE, NumPy and the LAMMPS/ML-PACE/Kokkos build described in `findings.md`; it performs a new native GPU run and was **not executed** for this capsule.

`native/classical-source/block.data` and `native/original-decks/classical.in.bulk` preserve the classical initial cohort and generating deck. For an independently authorized classical replay, use an empty workspace, place that block at `evidence/bulk/x063/n10-seed261128/block.data` and the potential at `potentials/pdH_D3.yaml`, create `evidence/bulk/x063/n10-seed261128/ace-d3`, and invoke the deck there with the original LAMMPS build/GPU flags. The deck generates its own output; the capsule does not imply that a replay reproduces bitwise trajectories on a different native build.

## Provenance and packaging

- Quantum trajectories: draft asset805639153; original archive SHA256e2d3f9ca61fdfea80ef3f4b5b991d0d367675a7c6500bdf43b009f01fbcfb0cb.
- Classical return/site registry: draft asset804519436, relative return tree `evidence/gpu-returns/x063-ace-d3`; original member identities in `figures/sources.json`.
- Classical raw coordinates: draft461549361 asset812399715, 34,230,162 bytes, SHA2563bdf567c11c6ca12553066e9a8f1b818217edad6bb50a64ac32c04359f1c5378.
- Measured reference: public source URL, exact PDF hash, experimental state, axes and conversion in `figures/measured_displacement_reference.json`; no experimental matched-state correlation is inferred.

`manifest.json` lists SHA256 and bytes of every other payload file. Its own hash is deliberately not self-referential; the containing archive's SHA256 is supplied separately to the delivery owner. `source/package_capsule.py` creates this manifest and the adjacent `quantum-capsule.tar.gz` with relative member paths, no launches/uploads or repository changes. Original path-bearing run scripts/logs are referenced by archive member and SHA in the source list instead of repackaged. Native evidence was not overwritten, no new native simulation was run, and nothing here was uploaded, committed or published.
