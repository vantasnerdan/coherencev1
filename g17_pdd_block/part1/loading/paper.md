# Palladium deuteride across loading

## Standfirst

We filled palladium with deuterium from empty metal to one deuteron per palladium atom and ran each crystal under two different force laws. The lattice swells and the deuterium vibrations shift as loading climbs, while the two force laws part ways sharply.

## Abstract

Higher deuterium loading expands the periodic palladium host and shifts its vibrational spectrum. The size of both changes depends strongly on the interatomic force law. Twelve matched classical simulations compare the machine-learned ACE-D3 potential against the Zhou embedded-atom (EAM) potential with deuterium masses across six compositions, including a dilute two-deuteron cell and a 1% uniform palladium-vacancy cell. At D/Pd = 0.63, ACE-D3 gives a 4.05046 Å lattice parameter and a 39.38 meV summed deuterium optical peak at Γ. Zhou gives 4.19214 Å and 27.26 meV. Frozen first-principles calculations also show that nearby deuterium lowers the energy needed to remove a palladium atom by −0.884 eV and −0.822 eV at two PBE electronic meshes, compared with −0.762 eV in ACE-D3 and −2.108 eV in Zhou.

## 01 The blocks | Six loadings and two force laws

All twelve classical runs used LAMMPS with either the published Ngoipala ACE-D3 (`pace product`) potential or the Zhou Pd–H embedded-atom (`eam/alloy`) potential. Palladium carried mass 106.42 u and deuterium carried mass 2.01410177812 u (assigned to the potential's electronic H species). Both force laws started from the exact same initial atomic coordinates for each composition. Every atom moved inside a three-dimensionally periodic cubic supercell with fixed atom counts. Five compositions used 10×10×10 conventional face-centred cubic cells, while the dilute deep cell used an 18×18×18 supercell holding 23,328 palladium atoms and exactly two deuterons. Section 02 lists all six compositions and realised temperatures.

Each trajectory began with energy minimisation, followed by 4 ps of isotropic zero-pressure NPT preparation (constant atom count, pressure and temperature) near 300 K and 4.096 ps of fixed-cell NVE production (constant atom count, volume and energy) at a 0.5 fs time step. Velocities were saved every 4 fs and positions every 0.05 ps. Spectral energy density (SED, the distribution of vibrational power across both wave vector and energy) came from unitary spatial transforms of mass-weighted velocities using initial site labels, four fcc reciprocal aliases and a single periodic Hann window. Velocity density of states (DOS) integrates SED over all wave vectors and velocity channels. Nearest-neighbour distances use the actual periodic cell.

The separate frozen-vacancy quartet ran in GPAW 26.7.0 and ASE 3.29.0 using spin-paired PBE density functional theory, a 500 eV plane-wave cutoff, `Pd.10` and `H` PAW setups, 0.10 eV Gaussian smearing and 3×3×3 and 4×4×4 Γ-centred k-point meshes inside an 8.119375839 Å cubic cell. Atomic positions stayed frozen, and the energy balance uses the force-consistent electronic energy.

## 02 Expansion | Loading expands the host differently in the two force laws

Both force laws give nearly identical lattice parameters in pure and dilute palladium, then diverge strongly as loading rises. At x = 0.63, the Zhou preparation lattice parameter sits 0.14169 Å above ACE-D3. At x = 1, the gap reaches 0.19967 Å. Every value reports the free zero-pressure state produced by each force law rather than a cell constrained to a measured spacing.

| Initial population | Pd / D atoms | Actual D/Pd | ACE-D3 a (Å) | Zhou-D a (Å) | ACE / Zhou NPT T (K) | ACE / Zhou NVE T (K) |
|---|---:|---:|---:|---:|---:|---:|
| x = 0 | 4,000 / 0 | 0 | 3.898950 | 3.899438 | 299.93 / 299.79 | 302.56 / 303.37 |
| deep | 23,328 / 2 | 0.0000857339 | 3.898958 | 3.899520 | 300.12 / 299.98 | 297.82 / 299.64 |
| near | 4,000 / 53 | 0.01325 | 3.902559 | 3.905560 | 300.04 / 299.90 | 304.65 / 298.02 |
| x = 0.63 | 4,000 / 2,520 | 0.63 | 4.050456 | 4.192142 | 300.04 / 300.05 | 300.51 / 304.96 |
| uniform vacancy | 3,960 / 2,495 | 0.6300505 | 4.044686 | 4.182705 | 299.89 / 299.95 | 299.70 / 302.70 |
| x = 1 | 4,000 / 4,000 | 1 | 4.123131 | 4.322798 | 299.99 / 300.12 | 296.93 / 297.02 |

The reported lattice parameter a is the mean over the second half of the zero-pressure NPT preparation rather than the fixed NVE cell divided by its repeat count. NVE temperature is the measured kinetic temperature with three centre-of-mass degrees of freedom removed. Neither temperatures nor vibrational frequencies are rescaled to 300 K.

Diffraction measurements offer nearby experimental reference points. The Risø foil study gives a = 3.895 Å for virgin palladium and a = 4.053 Å for β-PdD at an inferred composition of x = 0.67 to 0.70, measured in a cell held at or below 303.15 K without an exact reported specimen temperature. Schirber and Morosin measured β-PdD across 0.8 < x < 0.98 at 77 K and extrapolated a = 4.084 Å to x = 1. That figure is a 77 K extrapolation rather than a 300 K measurement at x = 1.

[FIG lattice] Lattice parameter against deuterium loading. Mean lattice parameter over the second half of zero-pressure preparation for both force laws alongside measured reference values with their stated conditions.

## 03 Vibrations | The full dispersion maps show the loading-dependent vibrational changes

The dispersion atlas (Fig. 2) maps separate palladium and deuterium spectral energy densities across every composition and both force laws along five crystal paths: Γ–X [100], the short X–U edge (equivalent to X–K), Γ–K [110], Γ–L [111] and [001]. Fig. 3 shows the corresponding wave-vector-integrated velocity density of states including the high-energy tail.

The summed deuterium optical peak at Γ (within 25 to 110 meV) at x = 0.63 sits at 39.3777 meV in ACE-D3 and 27.2615 meV in Zhou-D. The closest 295 K neutron measurement sits at 38.04 meV (at reduced wave-vector offset 0.00810 from Γ in the digitised redraw). The wave-vector-integrated deuterium DOS maximum in ACE-D3 lies higher at 43.4164 meV because it averages over the full Brillouin zone rather than Γ alone. At x = 1, the deuterium Γ optical peaks shift to 40.3874 meV in ACE-D3 and 25.2421 meV in Zhou-D. Fig. 4 places the two x = 0.63 force laws side by side at their own realised volumes and temperatures.

Neutron dispersion points on PdD₀.₆₃ at 150 K and 295 K (digitised from the cited Rowe-data redraw) appear only alongside the x = 0.63 comparison. Their vertical error bars come from the redraw energy uncertainty (with a 0.5 meV digitisation allowance and a 0.01 r.l.u. wave-vector allowance) rather than measured phonon linewidths. The 4.096 ps Hann window gives 1.00968 meV energy bins and a 1.51453 meV equivalent-noise bandwidth, so spectral peak widths reflect finite-record resolution rather than fitted phonon lifetimes. Initial site labels remain fixed as deuterons hop and compositional disorder mixes wave vectors, so the maps record site-labelled velocity correlations rather than exact Bloch modes.

[FIG atlas] Vibration maps across deuterium loading. Velocity power of palladium and deuterium along five crystal directions for each loading and force law. Neutron points for PdD₀.₆₃ appear only at x = 0.63.

[FIG dos] Velocity density of states across loading. Species-resolved velocity density of states normalised to unit area for each composition and force law.

[FIG x063] Deuterium vibration power at x = 0.63. Deuterium velocity power at Γ against energy for ACE-D3 and Zhou EAM on matched scales alongside the 295 K neutron energy at 38.04 meV.

## 04 Deuterium | D nearest distances retain a finite loading-dependent short-distance population

Fig. 5 plots the full per-deuteron nearest-neighbour distance distributions across every loaded composition and both force laws.

| Population | ACE / Zhou sampled minimum (Å) | ACE / Zhou directed counts strictly below 2 Å | D atom-frame exposure per law |
|---|---:|---:|---:|
| deep | 23.2805 / 22.9633 | 0 / 0 | 164 |
| near | 2.21487 / 2.33765 | 0 / 0 | 4,346 |
| x = 0.63 | 1.69415 / 2.15595 | 148 / 0 | 206,640 |
| uniform vacancy | 1.73394 / 2.14338 | 262 / 0 | 204,590 |
| x = 1 | 1.82147 / 2.05817 | 72 / 0 | 328,000 |

Each nearest-neighbour entry is directed by tracked deuteron ID and binned on `[lo, hi)` intervals. A shared close pair can therefore contribute two entries, and successive frames remain correlated in time. The two-deuteron deep cell holds only one unordered pair, so both directed entries in each frame record the same distance. Zero counts below 2 Å reflect the finite sample rather than zero physical probability. These nearest-neighbour histograms are distinct from a density-normalised pair correlation function g(r), an encounter rate or a diffusion coefficient.

The uniform-vacancy cell removes 40 of the 4,000 palladium atoms and has its own initial deuterium layout. It yields more sub-2 Å ACE-D3 samples (262) than the pristine x = 0.63 cell (148). Because the two runs differ in both quenched layout and realised state, that difference alone does not isolate a causal vacancy effect. Section 05 isolates the local energetic effect of deuterium on a palladium vacancy by holding every shared atomic coordinate fixed.

[FIG nearest] Nearest deuterium neighbour distance across loading. Probability density of each deuteron's nearest-neighbour distance at each loading for both force laws. The marked line sits at 2 Å.

## 05 Vacancy | Frozen deletion isolates a local D-induced energetic response

A separate frozen quartet compares Pd₃₂D₂₀, Pd₃₁D₂₀, Pd₃₂ and Pd₃₁ at identical shared coordinates by removing the same palladium atom (ID 128). The balanced deletion contrast is

Δ<sub>D</sub>E<sub>delete</sub> = [E(Pd<sub>31</sub>D<sub>20</sub>) − E(Pd<sub>32</sub>D<sub>20</sub>)] − [E(Pd<sub>31</sub>) − E(Pd<sub>32</sub>)].

A negative value means nearby deuterium lowers the energy cost of deleting that palladium atom in this frozen geometry. The quartet comes from a single 301.214 K ACE-D3 snapshot at parent composition D/Pd = 0.65625, with D/Pd = 20/32 inside the cut coupon.

| Method | Frozen balanced contrast (eV) |
|---|---:|
| GPAW PBE 3×3×3 electronic mesh | −0.883837 |
| GPAW PBE 4×4×4 electronic mesh | −0.822302 |
| ACE-D3 | −0.762188 |
| Zhou EAM | −2.107671 |

Refining the PBE electronic mesh from 3×3×3 to 4×4×4 shifts the contrast by 0.061535 eV. ACE-D3 differs from the finer 4×4×4 PBE value by 0.060114 eV, whereas Zhou EAM differs by 1.285369 eV (more than twenty times as far). The DFT benchmark uses plain PBE while ACE-D3 was trained on PBE+D3. The same frozen quartet also gives the signed radial force changes on neighbouring atoms upon deletion. All 12 first-shell palladium atoms experience an inward radial force change in both PBE meshes, while the five nearby deuterons show mixed signs. Bare-host radial force errors do not necessarily follow the same ranking as the loaded-cage contrast.

Energy zeros differ across codes and species, so only the balanced same-method subtraction cancels them. This frozen quartet measures an unrelaxed local deletion response rather than a relaxed vacancy formation free energy, a segregation free energy or a hopping barrier.

[FIG vacancy] Deuterium lowers the cost of removing a palladium atom. Balanced frozen deletion contrast on identical coordinates from first-principles PBE at two meshes, ACE-D3 and Zhou EAM.

## 06 Transport | Deuterium diffusion with the ACE potential

Deuterium displacement continues to grow well beyond local cage motion. Mean-square displacement relative to the moving palladium host across the 40.096 ps classical ACE-D3 trajectory rises from 0.377 Å² at a 5 ps lag to 0.535 Å² at 10 ps and 0.689 Å² at 15 ps. A free-intercept fit over 5 to 10 ps gives a three-dimensional slope of 0.03142 Å²/ps, corresponding to a tracer diffusivity of 5.24 × 10⁻⁷ cm²/s (5.24 × 10⁻¹¹ m²/s). Fits with both endpoints inside the first 20 ps give 4.94 × 10⁻⁷ cm²/s and fits inside the final 20 ps give 5.51 × 10⁻⁷ cm²/s. Pooled fits over 2 to 5 ps and 10 to 15 ps give 5.41 × 10⁻⁷ cm²/s and 5.09 × 10⁻⁷ cm²/s. That sustained positive slope across lags and time halves supports a finite-window tracer estimate. Because samples share atoms and overlapping time origins, the remaining spread describes run variation rather than an independent confidence interval or long-time convergence.

The run continued the same 4,000 palladium and 2,520 deuterium periodic ACE-D3 trajectory in NVE without reseeding out to step 80,192 at 0.5 fs per step. The fixed cubic cell kept its 40.511 Å edge and the continuation averaged a global kinetic temperature of 301.8 K. Joining the 82 original frames and 720 continuation frames produced a uniform 0.05 ps coordinate record spanning 0 to 40.05 ps. Each deuterium displacement was unwrapped and measured relative to the instantaneous palladium centre of mass. Squared displacements were averaged across deuterium atoms and time origins, fitted with a free intercept to separate the cage-motion offset and summed over all three Cartesian axes before dividing by six. This classical tracer calculation does not measure a quantum or chemical diffusion coefficient.

This ACE-D3 tracer estimate of 5.24 × 10⁻⁷ cm²/s in periodic PdD₀.₆₃ near 302 K sits close to the Gorsky concentration-relaxation value of 5.73 × 10⁻⁷ cm²/s at 299 K in dilute polycrystalline palladium (0.2 to 0.6 at.% D). It sits below the 4.79 × 10⁻⁶ cm²/s Zhou tracer estimate in the depth-graded column (mean D/Pd = 0.00807). Neither comparison is matched. The Gorsky experiment measures a different transport observable in dilute polycrystalline metal, while the Zhou column changes loading, geometry and boundaries alongside the force law.

[FIG transport] Deuterium mean-square displacement against time lag. Displacement relative to the moving palladium frame across the full 40 ps record and its two 20 ps halves. The dashed line shows the 5 to 10 ps fit and the shaded band marks its window. Time origins overlap across the trajectory rather than forming independent samples.

## 07 The potential | Comparing the force laws on the same atoms

ACE-D3 gives smaller thermal force errors than Zhou EAM for every species and loading on both PBE electronic k-point meshes. Pooling equal-weight Cartesian force residuals across two frozen 300 K snapshots at each loading gives the root-mean-square (RMS) errors below against the finer 4×4×4 (k4) mesh. The same-frame shift from the 3×3×3 (k3) mesh to the k4 mesh measures observed mesh sensitivity rather than an error bound.

| D/Pd | Species | ACE-D3 RMS (eV/Å) | Zhou RMS (eV/Å) | PBE k3→k4 RMS change (eV/Å) |
|---:|:---|---:|---:|---:|
| 0 | Pd | 0.0292 | 0.2259 | 0.0142 |
| 0.625 | Pd | 0.0510 | 0.2672 | 0.0146 |
| 0.625 | D | 0.0226 | 0.1068 | 0.0074 |
| 1 | Pd | 0.0431 | 0.2139 | 0.0119 |
| 1 | D | 0.0319 | 0.1652 | 0.0095 |

All frozen configurations come from classical ACE-D3 NVT trajectories, testing both force laws on the same atomic coordinates rather than separate equilibrium ensembles.

The force ranking does not carry over to every energy difference. At x = 0.625 the within-composition energy change from snapshot 1 to snapshot 2 (s2 − s1) is −0.067 eV in ACE-D3 and −0.127 eV in Zhou EAM. The PBE electronic free-energy change moves from −0.094 eV at k3 to −0.129 eV at k4 and −0.118 eV on the finer 5×5×5 (k5) mesh. Its extrapolated-energy change at k5 is −0.120 eV. Under both energy conventions, Zhou EAM lies closer to PBE on this pair at k4 and k5. At k5 the absolute differences from PBE are 8.8 meV (free) and 7.2 meV (extrapolated) in Zhou EAM compared with 51.3 meV and 52.9 meV in ACE-D3. ACE-D3 lies closer at k3 on this pair and at both k3 and k4 on the x = 0 and x = 1 pairs. The k5 check covers only x = 0.625. These values compare snapshot differences within each method rather than ranking absolute energy zeros or energies across all Pd–D configurations.

Measured tracer motion and a static dilute hop probe different observables. The 40.096 ps periodic ACE-D3 PdD₀.₆₃ trajectory near 302 K yields 5.24 × 10⁻⁷ cm²/s over the 5 to 10 ps lag window, with 4.94 × 10⁻⁷ cm²/s in the first 20 ps half and 5.51 × 10⁻⁷ cm²/s in the final 20 ps half. In the separate single-deuteron Pd₂₇D cell, relaxed barriers are 0.206 eV in PBE on a 2×2×2 (k2) mesh, 0.147 eV in ACE-D3 and 0.137 eV in Zhou EAM. Re-evaluating the frozen PBE k2 landmarks on the 3×3×3 (k3) mesh gives 0.198 eV. ACE-D3 places the dilute tetrahedral well about 10 meV below the octahedral site while PBE places it 73 meV above the octahedral site, and scoring identical PBE wells preserves that disagreement. The static dilute path diagnoses a site-energy bias rather than setting its size or kinetic effect in the loaded tracer run, where site occupancy and correlated returns shape net displacement.

[FIG parity] Forces against first principles. Each Cartesian force component from ACE-D3 and Zhou EAM plotted against PBE on the same two 300 K snapshots at each loading using the finer 4×4×4 PBE mesh. Choose a loading.

[FIG hop-neb] Each force law's own relaxed hop. Energy along the separately relaxed climbing-image path that PBE, ACE-D3 and Zhou EAM each find for one deuteron in Pd₂₇D. Unconnected markers show PBE on the finer 3×3×3 mesh at the same PBE geometries.

## 08 Limits | What the runs leave out

1. **Quantum nuclear motion.** All trajectories here are classical. Deuterium zero-point spread and quantum anharmonic sampling can shift both the optical band and the short-distance tail.
2. **Relaxed defects and long-time transport.** The frozen deletion, the 4.096 ps runs at the other loadings and the 40.096 ps ACE-D3 continuation at x = 0.63 omit equilibrium vacancy concentrations, relaxed trapping free energies and multi-nanosecond diffusion. Those processes govern whether local rearrangements persist and redistribute deuterium.
3. **Electronic excitation and nuclear reactions.** Ground-state interatomic potentials omit nonthermal electronic screening, beam energy deposition, stopping and nuclear reaction products. These runs describe the unirradiated equilibrium material rather than an impact or heating mechanism.

## References

- X. W. Zhou et al., *An embedded-atom method interatomic potential for Pd–H alloys*, J. Mater. Res. 23, 704 (2008), [DOI:10.1557/JMR.2008.0090](https://doi.org/10.1557/JMR.2008.0090).
- A. Ngoipala et al., *Advanced Materials*, [DOI:10.1002/adma.202410951](https://doi.org/10.1002/adma.202410951).
- J. M. Rowe et al., *Lattice Dynamics of a Single Crystal of PdD₀.₆₃*, Phys. Rev. Lett. 33, 1297 (1974), [DOI:10.1103/PhysRevLett.33.1297](https://doi.org/10.1103/PhysRevLett.33.1297), digitised from [Mishra et al., Fig. S4(f)](https://arxiv.org/abs/2608.14949).
- [Risø-M-2806](https://backend.orbit.dtu.dk/ws/portalfiles/portal/55831261/ris_m_2806.pdf).
- J. E. Schirber and B. Morosin, *Phys. Rev. B* 12, 117 (1975), [DOI:10.1103/PhysRevB.12.117](https://doi.org/10.1103/PhysRevB.12.117).
