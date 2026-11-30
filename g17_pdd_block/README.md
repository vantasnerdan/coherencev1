# g17_pdd_block: palladium deuteride simulated whole

This is the base model of the project since 28 November 2026 (see `AGENTS.md`). It is a large 3D block of palladium and deuterium atoms. Loading is a parameter, every atom moves, and the forces come from interatomic potentials checked against first-principles calculations. Part 1 runs the block on its own. Part 2 will send deuterons into it.

## Part 1: the block

Part 1 is written up as three papers. Each has its own directory under `part1/`. Each directory holds `paper.md` (the published text), `findings.md` (the physics specialist's manuscript), the data behind every figure, the scripts, and the native decks and inputs.

| Paper | Directory | What it shows |
|---|---|---|
| A five-million-atom column of palladium deuteride | `part1/column/` | A 5,059,130-atom column, 178 nm deep, with deuterium graded the way a low-energy beam leaves a palladium foil, run for 100 ps at 300 K with the Zhou embedded-atom potential. Palladium carries the lattice waves: its velocity spectrum peaks at 12.1 and 20.2 meV and the deuterium spectrum at 34.3 meV. The whole column oscillates along its axis at 0.371 meV (an 11.2 ps period). In this potential the deuterium diffuses at 4.79 × 10⁻⁶ cm²/s, about 8.4 times the measured rate for dilute deuterium in palladium at the same temperature. |
| Quantum deuterium in palladium | `part1/quantum/` | Path-integral molecular dynamics of PdD₀.₆₃ (6,520 atoms, eight beads, ACE-D3, 300 K). Each deuteron's ring of beads has a radius of 0.135 Å. The quantum site spread is 0.587 Å against 0.533 Å classically. The ring term accounts for 0.018 Å² of the 0.060 Å² difference in site mean square displacement, and the rest comes from the ring centres sitting in a different spread of positions. The closest sampled pair is 1.627 Å apart. |
| Palladium deuteride across loading | `part1/loading/` | Twelve periodic blocks: six compositions from x = 0 to 1, including a 1 percent palladium-vacancy case, each with ACE-D3 and with Zhou EAM. At x = 0.63 the lattice parameter is 4.050 Å with ACE-D3 and 4.192 Å with Zhou, and the deuterium optical peak at Γ is 39.4 meV against 27.3 meV. The neutron value at 295 K is 38.0 meV. In a frozen cell with one palladium atom removed, deuterium lowers the removal cost by 0.822 eV in PBE (finer mesh), 0.762 eV in ACE-D3 and 2.108 eV in Zhou. |

`part1/frozen-reference/` is the first-principles capsule behind that last comparison: GPAW energies and forces for the same frozen four-cell set, at two electronic meshes.

**Potentials.** ACE-D3 (Ngoipala et al., Advanced Materials, doi 10.1002/adma.202410951) is the main potential. Zhou et al. 2008 (doi 10.1557/JMR.2008.0090) is the fast comparator used for the five-million-atom column. Both run with the deuterium mass.

**Deuterium diffusion with ACE-D3** (`part1/loading/x063-transport/`). A 36 ps continuation of the x = 0.63 block, 40.1 ps in all, gives a classical tracer diffusivity of 5.24 × 10⁻⁷ cm²/s near 302 K (4.94 and 5.51 × 10⁻⁷ in the two 20 ps halves). That is about a ninth of the Zhou column's 4.79 × 10⁻⁶ and close to the Gorsky value of 5.73 × 10⁻⁷ for dilute deuterium in palladium at 299 K. Neither comparison is matched: loading, geometry and observable differ. The lead reran the readout from the original positions and the continuation return. The lag curve reproduces byte for byte and the fit files to within 1e-12. The continuation return (`g17-x063-ace-diffusion-continuation-return.tar.gz`, SHA-256 fcb9f426…2f83) stays outside the repository.

**Still running for Part 1.** Two pieces feed the papers' sections on the potential:
- forces from ACE-D3, Zhou and GPAW on matched 300 K snapshots at three loadings;
- the deuterium hop barrier from octahedral to tetrahedral site in all three.

Each lands here as its own commit.

## How the lead checked Part 1

- Every capsule's archive hash matches the hash its author reported, and each capsule's internal manifest passes.
- **Column:** `make_figures.py`, rerun from the two original return archives, reproduces all seven figure-data files byte for byte.
- **Quantum:** `source/figure_data.py`, rerun from the original bead archive and the classical return, reproduces every figure-data file. Two files differ only in the sixteenth significant digit.
- **Loading:** `scripts/figure_data.py` and `scripts/diffusion_readout.py`, rerun from the native returns, reproduce all 41 data tables byte for byte. That includes the x = 1 ACE-D3 record the physics specialist continued locally, now archived as `g17-x1-ace-d3-continued-native-20261130.tar.gz`. The diffusion fit values differ only in the last digit, at most 1.4e-15 relative. `scripts/plot_payloads.py` then rebuilds all six figure files byte for byte. The extraction also reads `reference/sources.json` from the native source tree, which matched its recorded hash and is not copied into the capsule.
- The large trajectories (the 28 GB spectral cube, the final 5,059,130-atom state, the bead trajectories) stay outside the repository and are named by SHA-256 in each capsule.

Archive hashes are in `part1/ARCHIVE-SHA256SUMS`. The eight native GPAW `scf.log` files of `part1/frozen-reference/` are left out because they record machine paths. Their hashes stay in that capsule's `SHA256SUMS`, and the logs are in the original archive.
