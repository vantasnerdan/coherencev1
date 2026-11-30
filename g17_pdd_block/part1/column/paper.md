# A five-million-atom column of palladium deuteride

## Standfirst

We built a palladium foil the way a deuteron beam leaves it. Its deuterium concentration drops with depth from the exposed surface inward. All 5,059,130 atoms then moved for 100 picoseconds so we could read the lattice vibrations and deuterium motion directly from the atoms themselves.

## Abstract

A five-million-atom palladium column separates three motions that are hard to distinguish in a small periodic cell. Those motions are propagating palladium lattice waves, a coherent slow oscillation along the column axis and the spreading of individual deuterons. The column started 188 nm long with a deuterium loading that varied with depth. The palladium velocity spectrum peaks at 12.1 meV. The deuterium spectrum peaks at 34.3 meV. The column also carries a distinct 0.371 meV palladium oscillation perpendicular to its free surface. Deuterium moves roughly eight times faster over time lags from 5 to 30 ps under the Zhou force law than in the dilute-palladium Gorsky diffusion benchmark at the same temperature. That difference matters when using this force law to predict how an implanted loading profile evolves.

## 01 The block | A foil the way a beam leaves it

The simulation ran classical molecular dynamics in LAMMPS 22 July 2025 Update 6 with the Zhou Pd–H embedded-atom method (EAM/alloy) force law. Deuterium carried a mass of 2.01410 u and palladium carried 106.42 u. The face-centred cubic [001] column began as 52 × 52 × 464 conventional unit cells measuring 21.076 × 21.076 × 188.059 nm. It held 5,018,624 palladium atoms and 40,506 deuterium atoms. Every atom was free to move. Deuterium occupations followed a prescribed depth profile. The column was periodic across its two lateral directions and open along [001].

Preparation ran for 50 ps at 300 K under constant atom count, pressure and temperature (NPT) to relax lateral stress to zero pressure. Lateral size then stayed fixed at 20.442 nm after relaxation. Palladium spanned 177.985 nm along the axis at the start of production. Production ran for 100.352 ps with a 0.5 fs time step. The interior evolved at constant atom count, volume and energy (NVE). A 300 K Langevin thermostat held the temperature in a 3 nm lateral guard and a 15 nm rear guard. The exposed front surface stayed unclamped.

Species-resolved mass-weighted velocity powers came from a 162.856 nm axial aperture with bath atoms excluded. The analysis used a 52 × 52 × 425 wave-vector (reciprocal) grid and sampled velocities every 4 fs across 49 non-overlapping Hann-tapered windows of 2.048 ps each. The five lowest axial wave vectors also used the full 100.352 ps velocity record. Deuterium coordinates were saved every 0.5 ps from 0 to 100 ps, unwrapped laterally by atom ID and differenced over multiple time origins. The three-dimensional tracer diffusion estimate equals one-sixth of the slope of the sum of the three drift-centred displacement variances. The spread across origin blocks is a descriptive range rather than a formal confidence interval.

[FIG profile] Starting deuterium loading against depth. Values give deuterium atoms per palladium atom in the initial column layers with the exposed surface at zero.

[FIG temperature] Whole-column kinetic temperature across production windows. Each point gives the average palladium or deuterium temperature in a 2.048 ps window rather than a depth profile.

## 02 Vibrations | Palladium carries the waves

Palladium carries the propagating lattice bands while deuterium forms a broader band at higher energy. The species-projected velocity density of states (the distribution of atomic vibration power across energy) shows palladium peaks at 12.1 and 20.2 meV. The deuterium spectrum peaks at 34.3 meV. The central 90% of its sampled power lies between about 21 and 61 meV. The strongest positive-energy peak in the summed palladium polarisations rises along [100] from 10.1 meV halfway between the Brillouin-zone centre Γ and the zone edge X to 14.1 meV at X. One transverse polarisation carries that peak and the longitudinal component lies higher in energy. The wave-vector grid is much finer along the column length (0.00385 Å⁻¹) than across its width (0.03074 Å⁻¹). The 2.048 ps windows space sampled energies 2.02 meV apart and broaden even a stationary single-frequency tone to 2.91 meV. Neutron-scattering points measured by Rowe and colleagues on PdD₀.₆₃ at 150 K appear as energy landmarks. That crystal was colder and far richer in deuterium than this dilute graded 300 K column. The simulation also computes velocity power directly rather than neutron scattering intensity.

[FIG dos] Species-resolved velocity density of states normalised to unit area. Energies are spaced 2.02 meV apart.

[FIG gx-pd] Palladium velocity power along [100] from Γ to X. Powers are summed over all three polarisations and scaled at each wave vector to the strongest energy. Circles mark acoustic neutron energies for PdD₀.₆₃ at 150 K (Rowe et al. 1974) as landmarks from a colder and more heavily loaded crystal.

[FIG gx-d] Deuterium velocity power along [100] from Γ to X. Powers use the same convention as the palladium map. Circles mark the measured optic energies of PdD₀.₆₃.

The full 100 ps record separates a slow axial oscillation from the higher-energy lattice bands. A single peak at 0.371 meV (an 11.2 ps period) dominates normal palladium motion across all five sampled axial wave vectors from −0.00770 to +0.00770 Å⁻¹, including zero. One shared frequency across those wave-vector bins points to coherent motion of the whole finite column rather than the dispersing slope of a bulk acoustic branch. The apparent peak widths run from 0.072 to 0.113 meV. A pure tone in this 100 ps Hann window already has a width of 0.059 meV, so those peaks do not resolve a material damping lifetime.

[FIG axial] Palladium motion along the column axis. Spectra come from the full 100 ps record at the five smallest axial wave vectors. A pure tone in this record has a width of 0.059 meV.

## 03 Deuterium | Where the deuterium sits and how close it comes

The graded loading persists as a depth distribution through the run. Motion near the surface is less three-dimensional than motion in the interior. The prescribed loading varies with depth and averages 0.00807 deuterium atoms per palladium atom across the column. Interior deuterium inside the front surface shows similar diffusivities across every populated depth bin at about 4.5 to 5.2 × 10⁻⁶ cm²/s. A smaller deuterium population sits above the initial palladium surface. Its fitted displacement slope normal to the surface is not resolved as positive, while its lateral motion is far less restricted. The shortest D–D nearest-neighbour distance across all 201 saved coordinate frames is 2.195 Å. None of the 8.14 million directed nearest-neighbour observations falls below 2 Å. These time-correlated snapshots describe finite-time separations rather than an encounter rate. Global palladium temperature averaged 299.0 K during production. Global deuterium temperature averaged 297.5 K, warming from a 285.7 K mean in the first window to 299.7 K in the final window.

[FIG nearest] Nearest deuterium neighbour distance across saved frames. Values show the closest pair, the lowest one percent and the median across the 201 saved frames.

[FIG depth-diffusion] Interior deuterium diffusion coefficient against depth. Values show the tracer diffusion coefficient in each depth bin from the 5 to 30 ps time lags. The reference line marks the measured diffusion coefficient for dilute deuterium in palladium at 299 K.

## 04 Transport | Deuterium moves eight times faster than the measured rate

Deuterons travel well beyond their starting sites even in the unthermostatted interior. The pooled three-dimensional mean-square displacement (the average squared distance travelled after subtracting mean drift along each axis at each lag) reaches 9.00 Å² at a 30 ps lag. The slope over 5 to 30 ps gives a tracer diffusion coefficient of 4.79 × 10⁻⁶ cm²/s for all deuterons and 4.73 × 10⁻⁶ cm²/s for the interior population. Three eligible origin blocks give an interior range of 4.36 to 5.02 × 10⁻⁶ cm²/s. The thermostatted guard population gives 4.85 × 10⁻⁶ cm²/s, confirming that the fast transport is not confined to the bath.

The published dilute Gorsky diffusion law (which tracks how a deuterium concentration gradient relaxes across a foil) gives 5.73 × 10⁻⁷ cm²/s at 299 K. That measured rate is about 8.4 times smaller than the pooled simulation value. The experiment probed concentration relaxation in polycrystalline palladium at 0.2 to 0.6 atomic percent deuterium. Its geometry, concentration profile and observable differ from this single-crystal tracer calculation. The gap points to fast deuterium transport in the Zhou force law relative to that experimental scale. It does not isolate whether the error sits in the hopping barrier or the attempt frequency.

[FIG msd] Drift-centred mean-square displacement against time lag. Results show all deuterium, the interior and the thermostatted layer. The dashed line is six times the measured diffusion coefficient times the lag. The shaded band marks the 5 to 30 ps fit window.

## 05 The potential | What the force law gets right and where it misses

A lower isolated hopping barrier speeds local site-to-site jumps, but it does not by itself explain the column's 8.4-fold transport gap. Zhou EAM gives a three-axis deuterium tracer diffusivity of 4.79 × 10⁻⁶ cm²/s across the depth-graded single-crystal column (mean D/Pd = 0.00807, 5 to 30 ps fit). The dilute polycrystalline Gorsky measurement by Völkl and colleagues gives 5.73 × 10⁻⁷ cm²/s at 299 K and probes concentration relaxation rather than tracer displacement. An 8.36-fold rate rise at 299 K in a single-barrier model with a fixed attempt frequency and correlation factor corresponds to a barrier lowered by 55 meV. That figure gives a sensitivity scale rather than an inferred barrier. A static hop in periodic Pd₂₇D leaves out site-population shifts, hop correlations, attempt prefactors, grain boundaries and the graded column's geometry.

Zhou EAM gives a dilute hopping barrier low enough to make faster local hopping plausible. On separately optimised paths in the same Pd₂₇D cell, the barrier above the starting octahedral (O) well is 0.137 eV in Zhou EAM, 0.147 eV in ACE-D3 and 0.206 eV in PBE on a 2×2×2 (k2) electronic mesh. Re-evaluating those unchanged PBE k2 wells and passes on the finer 3×3×3 (k3) mesh gives 0.198 eV without relaxing a second path. That 61 to 69 meV gap between Zhou EAM and PBE matches the scale of the 55 meV estimate above. The low barrier is a credible contributor, but this check does not predict the 8.4-fold ratio. It compares static barriers rather than activation free energies and does not match the transport specimens, attempt prefactors or mechanisms.

The three force laws also disagree on the intermediate tetrahedral (T) well even on identical atomic coordinates. On separately relaxed paths, the tetrahedral minimum sits 0.107 eV above the octahedral minimum in Zhou EAM and 0.073 eV above it in PBE, while sitting 0.010 eV below it in ACE-D3. Scoring the same relaxed PBE k2 geometries gives tetrahedral-minus-octahedral energy differences of +0.141 eV in Zhou EAM, +0.073 eV in PBE and −0.010 eV in ACE-D3. The ACE-D3 site-order reversal is therefore not an artefact of relaxing different structures. The two hop figures below separate shared-coordinate energies from the barriers of independently optimised paths. Earlier constrained G14 samples remain a separate reference rather than additional saddle points.

ACE-D3 gives smaller instantaneous thermal force errors than Zhou EAM at all three loadings on both electronic k-point meshes. Across two frozen 300 K snapshots at each loading, palladium Cartesian force root-mean-square (RMS) errors against the finer 4×4×4 (k4) PBE mesh at x = 0, 0.625 and 1 are 0.029, 0.051 and 0.043 eV/Å in ACE-D3 compared with 0.226, 0.267 and 0.214 eV/Å in Zhou EAM. Those checks compare forces on identical thermal configurations rather than measuring mode damping or deuterium diffusion across the column. Together, the dilute-hop and periodic force checks do not isolate a single cause for the 8.4-fold ratio.

[FIG hop-common] Energy along the hop on shared geometries. Energy of one deuteron at the same five relaxed PBE geometries along the octahedral to tetrahedral to octahedral path (two wells, the tetrahedral site and the two passes) scored with first-principles PBE, ACE-D3 and Zhou EAM. Each is referenced to its own first octahedral site.

[FIG hop-neb] Each force law's own relaxed hop. Energy along the separately relaxed climbing-image path that PBE, ACE-D3 and Zhou EAM each find for one deuteron in Pd₂₇D. Unconnected markers show PBE on the finer 3×3×3 mesh at the same PBE geometries.

[FIG parity] Forces against first principles. Each Cartesian force component from ACE-D3 and Zhou EAM plotted against PBE on the same two 300 K snapshots at each loading using the finer 4×4×4 PBE mesh. Choose a loading.

## 06 Limits | What the run leaves out

1. **No projectile or electronic energy loss.** This run models the prepared column without an incident deuteron, electronic stopping or electronic heat transport. The observed axial oscillation belongs to the prepared finite column rather than an impact-launched wave or beam-driven focusing.
2. **No grain network or implantation damage.** The single crystal and imposed subsurface loading omit polycrystalline grain boundaries, explicit adsorbed surface deuterium and bombardment defects. Those structures can alter both diffusion paths and the scattering or reflection of lattice waves.
3. **Classical nuclei and one force law.** Classical dynamics omit quantum zero-point motion and tunnelling, and no matched long-time ACE-D3 column exists yet. That leaves open how much of the mobility gap stems from classical EAM hopping energetics versus differences between the simulated single crystal and the experimental specimens.

## References

- J. M. Rowe, J. J. Rush, H. G. Smith, M. Mostoller and H. E. Flotow, *Lattice Dynamics of a Single Crystal of PdD₀.₆₃*, Phys. Rev. Lett. 33, 1297–1300 (1974), [DOI:10.1103/PhysRevLett.33.1297](https://doi.org/10.1103/PhysRevLett.33.1297). Marker digitisation is described in this paper's data capsule.
- J. Völkl, G. Wollenweber, K.-H. Klatt and G. Alefeld, *Reversed Isotope Dependence for Hydrogen Diffusion in Palladium*, Z. Naturforsch. A 26, 922–923 (1971), [article](http://znaturforsch.com/aa/v26a/26a0922.pdf). The deuterium fit is D = 1.7 × 10⁻³ exp(−0.206 eV / k<sub>B</sub>T) cm²/s.
- X. W. Zhou et al., *An embedded-atom method interatomic potential for Pd–H alloys*, J. Mater. Res. 23, 704–718 (2008), [DOI:10.1557/JMR.2008.0090](https://doi.org/10.1557/JMR.2008.0090). Simulation used the exact potential file bundled with these data, with the H species assigned the D mass.
