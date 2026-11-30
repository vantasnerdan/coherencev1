# Loading/vacancy paper capsule

Read `findings.md` as the paper. `figure_map.json` maps every figure to one self-contained JSON under `figures/`, with domains, facets and captions. The original source tables are under `data/`. The separate diffusion question in `diffusion/decision.md` does not alter the paper's clock or figures.

## Contents

- `data/case_summary.csv`: all twelve records, actual populations, preparation lattice/temperature/pressure, fixed production cells, measured species/total production temperatures, optical and DOS maxima, finite nearest counts and exposures.
- `data/sed/`: twelve small species/channel-resolved path-power tables, one per case and law. Plot the five named paths within each table; use all six composition facets. The display domain is 0–110 meV.
- `data/dos/`: twelve full-band species DOS tables through 516.958462 meV, with raw mass-weighted power and bin-sum unit-area densities.
- `data/nearest/`: ten nearest-distance histogram tables. D is absent at x0, so there are no synthetic x0 histogram rows. The deep two-D cell retains its actual long-distance distribution.
- `data/measured_neutron_x063.csv`: measured points only, with actual composition and temperature. There is no measured DOS overlay.
- `data/measured_lattice_context.csv`: diffraction comparisons with the actual stated or unstated temperature/composition and separate author extrapolation.
- `data/vacancy_*.csv`: balanced deletion contrasts, signed radial force responses and separately labelled absolute energy zeros.
- `data/provenance.json`: SHA-256/bytes for every data source and the table-to-source mapping. Exact source archive members have their own hashes, not only an outer tar hash.
- `native/`: exact initial native data/decks/potential files, immutable source-code epochs, source overlays, returned metadata/logs, and original frozen GPAW inputs, native results and sources. These are reproduction material, not instructions to start a calculation.
- `sources.json`: compact-return asset IDs, original relative source paths, raw-object hashes/bytes and copied-source mapping. GPU raw cubes, velocities and restarts are referenced rather than duplicated. The original locally continued CPU x1 evidence has no separate remote asset ID; its relative evidence paths and byte identities are retained explicitly.
- `diffusion/data/`: existing x063 ACE host-COM-corrected lag MSD, every valid lag origin, and descriptive fits. No continued trajectory is included or implied.
- `manifest.json`: SHA-256/bytes of every payload file other than the manifest itself. The archive hash is delivered outside the archive to avoid self-reference.

No PNG, PDF or rendered image is packed. All tar member paths are relative. Original files with embedded machine paths are identified by source SHA/bytes but are not repackaged.

## Reproduce the table extraction

Use Python with NumPy. Obtain the frozen compact-return assets identified in `sources.json`, and arrange them under their recorded relative source directories in a chosen `PART1` source root. Use the original locally continued x1 directory, not a second run. The source root also supplies the two cited `reference/` data files and the frozen GPAW reference archive (asset 806087459). Do not replace original inputs by newly simulated records.

```text
python scripts/figure_data.py --source-root PART1 --output rebuilt-data
python scripts/diffusion_readout.py --source-root PART1 --output rebuilt-diffusion
```

The first command reads the existing compact spectral/spatial arrays and extracts the CSV facets; it does not call a force engine. The second reads only the original x063 classical positions, asset 812399715, and uses the native binary reader in the source root. `native/reader/` preserves the reader/model source used here. Neither command launches or continues MD/DFT. The output header and `figure_map.json` define all plotting units and absent-data semantics.

Run `python scripts/plot_payloads.py` from this capsule to make the six single-file plotting payloads from `data/`. The dispersion payload stores each reciprocal-grid row once and associates it with the four power channels at every recorded energy bin. No energies or q values are interpolated by this reader.

The immutable input epochs in `native/epochs/` distinguish original A/B decks, the D-mass correction and closed-file readout changes. They are source evidence, not alternative force laws. In particular, earlier Zhou trajectories with protium mass are not included among these twelve deuterated/dry-host records. The local x1 recovery deck and metadata preserve the continued CPU lineage.

To rebuild the same capsule structure after an intentional manuscript/table update, use `scripts/assemble_capsule.py --source-root PART1 --paper PAPER_DIRECTORY`. It copies exact native source bytes, writes the internal manifest and creates the adjacent `loading-capsule.tar.gz`. It performs no upload, commit, push or publication.
