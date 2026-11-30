# Quantum deuterium in palladium

## Standfirst

Deuterium is light enough to behave as a quantum particle even at room temperature. We represented each of 2,520 deuterium nuclei in palladium deuteride as a ring of eight linked copies and measured how far they spread and how close they come.

## Abstract

Eight-bead path-integral molecular dynamics of a fully mobile periodic PdD₀.₆₃ crystal gives a deuterium ring-polymer radius of 0.13529 Å. Over the analysed 5 to 10 ps segment, the nuclear position distribution reaches a registered-site radial root-mean-square (RMS) spread of 0.58708 Å. The archived classical trajectory gives 0.53326 Å. That wider site spread accompanies ongoing centroid drift across the lattice. The quantum ring radius stays nearly flat between time blocks while the site RMS climbs. Direct coordinate histograms separate this slow site redistribution from internal quantum spreading and resolve a small D–D nearest-neighbour tail below 2 Å.

## 01 The block | A periodic crystal with quantum deuterium

The quantum simulation coupled i-PI 3.3.1 over a Unix socket to LAMMPS 22 July 2025 Update 6 using the published ACE/ML-PACE Pd–H PBE+D3 force law `pdH_D3.yaml` (SHA-256 `ab6a56f93d2e89570825930299f20174b2251bd177e7d76840066bc396037705`). All 4,000 palladium atoms and 2,520 deuterium atoms moved inside a fully periodic cubic 10×10×10 conventional supercell of edge 40.5110388083 Å (6,520 atoms at D/Pd = 0.63). Palladium carried mass 106.42 u and deuterium carried mass 2.01410177812 u (assigned to the i-PI `H` species label).

Path-integral molecular dynamics (PIMD) represents each nucleus as a closed ring of eight copies ("beads") joined by quantum springs so nuclear zero-point spread enters the statistics directly. The eight-bead ring polymers evolved at 300 K under a PILE-G thermostat with a 100 fs time constant and a 0.5 fs integration step for 20,000 steps (10 ps) at the fixed classically relaxed cell volume. Analysis covers steps 10,000 to 20,000 inclusive at stride 500, giving 21 saved frames, eight beads and 2,520 deuterons for 423,360 bead-position exposures. Each ring was minimum-image unwrapped around bead zero before computing its centroid (ring centre). Registered classical sites and permanent atom IDs fix site identity across both runs.

The classical ACE-D3 comparator evolved the same atom cohort and cell through 4 ps of zero-pressure NPT preparation at 300 K followed by 4.096 ps of fixed-cell NVE dynamics. Saved classical positions cover steps 0 to 8,100 at stride 100 (82 frames spanning 0 to 4.05 ps and 206,640 D-position exposures). All registered-site radii and D–D distances use the periodic minimum-image metric.

## 02 Deuterium | How far a quantum deuteron spreads

Internal quantum spreading stays steady while the site distribution continues to evolve. The ring-polymer radius √⟨|rᵇᵢ−r̄ᵢ|²⟩ averages 0.135291 Å across the analysed window. It measures 0.135424 Å in the first ten frames (5.00 to 7.25 ps) and 0.135171 Å in the final eleven frames (7.50 to 10.00 ps). By contrast, the bead site RMS climbs from 0.57191 Å to 0.60054 Å between those two blocks. Individual endpoint frames give 0.55932 Å and 0.62456 Å. That upward drift shows continuing redistribution among registered lattice sites rather than a stationary site population. Centroid-virial pressure averages +0.23238 GPa because the cell stayed fixed at its classically relaxed volume without quantum pressure relaxation.

[FIG spread] Ring size and site spread across the sampled run. The ring radius of the eight beads stays flat while the spread around registered lattice sites grows. Times are path-integral sampling times rather than real-time quantum dynamics.

[FIG pressure] Quantum pressure in the fixed cell. Centroid-virial pressure of the quantum crystal at each sampled step averages +0.232 GPa because the cell volume was relaxed classically.

Direct coordinate histograms on common 0.02 Å radial bins (each normalised by full D-position exposure and bin width) separate the nuclear, centroid and classical distributions around the same registered octahedral sites. The three-dimensional moments are listed below.

| Spatial observable | Quantum bead positions | Quantum centroids | Classical positions |
|---|---:|---:|---:|
| Registered-site ⟨r²⟩ (Å²) | 0.344662 | 0.326358 | 0.284371 |
| Registered-site radial RMS (Å) | 0.587079 | 0.571278 | 0.533265 |
| RMS about each tracked D's temporal mean (Å) | 0.348668 | 0.321350 | 0.357342 |
| Fraction with site radius >0.48 Å | 0.156522 | 0.111754 | 0.137616 |
| Fraction with site radius >0.80 Å | 0.035899 | 0.035110 | 0.030226 |

The 0.13529 Å ring radius measures internal quantum delocalisation around each deuteron's centroid rather than site-centred displacement. On the registered minimum-image branch, bead site mean-square displacement equals centroid site mean-square displacement plus the squared ring radius: 0.344662 = 0.326358 + 0.018304 Å². The bead distribution exceeds the classical site mean-square displacement by 0.060290 Å², while the internal ring term supplies only 0.018304 Å² of that gap. Different centroid populations account for the remaining difference. By contrast, the temporally centred bead spread (0.348668 Å) sits slightly below the classical centred spread (0.357342 Å). The two finite trajectories use different ensembles and time windows (canonical PIMD over 5 to 10 ps versus classical NVE over 0 to 4.05 ps), so they do not isolate a converged equilibrium quantum correction to site occupation, hopping or diffusion.

[FIG site] Deuterium distance from registered lattice sites. Radial density of deuterium positions around registered octahedral sites for quantum beads, quantum centroids and the classical run on common 0.02 Å bins.

## 03 Close pairs | How close two deuterons come

A small close-distance tail appears below 2 Å in both runs. Quantum bead configurations contain 384 directed D nearest-neighbour distances ≤2 Å out of 423,360 exposures, a fraction of 0.00090703 (0.090703%). Classical configurations contain 148 out of 206,640 exposures, a fraction of 0.00071622 (0.071622%). No sampled distance equals 2 Å exactly, so the strict <2 Å counts are identical. The shortest sampled distances are 1.626532 Å in the quantum beads and 1.694150 Å in the classical trajectory. Both populations use the same 2 Å cutoff, minimum-image metric and permanent atom IDs. Fig. 4 plots probability **per bin** alongside the ≤2 Å tails so unequal exposure counts stay directly comparable. Counting all unordered distinct D–D pairs across every configuration gives 192 / 533,221,920 = 3.60075×10⁻⁷ for the quantum beads and 74 / 260,263,080 = 2.84328×10⁻⁷ for the classical run. Each all-pair denominator includes every distinct D–D pair in the box rather than a density-normalised pair correlation function g(r).

These spatial exposures are correlated rather than independent trials. The eight beads belong to one ring polymer, successive frames share one trajectory, neighbouring atoms move together and a single close pair can contribute two directed nearest-neighbour entries. The ratio of counts therefore does not yield binomial error bars, physical collision frequencies or fusion rates. The 0.25 ps saving cadence also leaves encounters shorter than one frame unresolved.

[FIG dd] Nearest deuterium neighbour distance distribution. Probability per bin of the nearest-neighbour distance for quantum beads and the classical run. Vertical markers sit at 1.627 Å (closest quantum pair) and 2 Å.

## 04 Measurement | What neutrons measure

Akiba, Kofu and Yamamuro measured neutron powder-diffraction isotropic displacement parameters (Rietveld B factors) on roughly 8 nm PdD₀.₃₆₃ nanoparticles at 300 K. Octahedral deuterium gives B = 1.99(6) Å² and tetrahedral deuterium gives B = 14.1(5) Å², with the tetrahedral value including suspected off-site disorder. Under the crystallographic convention B = 8π²U<sub>iso</sub>, the octahedral value corresponds to single-axis U<sub>iso</sub> = 0.02520(76) Å², three-axis trace 3U<sub>iso</sub> = 0.07561(228) Å² and radial RMS 0.27498 Å.

That measurement provides experimental context rather than a matched bulk benchmark for this run. It reports a powder-averaged isotropic displacement around a refined site in 8 nm nanoparticles at x = 0.363, which differs in composition, surface fraction and site definition from this periodic bulk x = 0.63 crystal. No matched 300 K bulk x = 0.63 neutron displacement measurement appeared in the surveyed sources. Rowe and colleagues measured vibrational dispersion frequencies on PdD₀.₆₃ rather than mean-square displacements.

## 05 The potential | What the force comparison says about quantum deuterium

ACE-D3 tracks first-principles PBE deuterium forces more closely than Zhou EAM on classical thermal configurations, though those configurations do not measure force errors on quantum ring-polymer beads. Across two frozen 300 K classical Pd₃₂D₂₀ snapshots, the deuterium Cartesian force root-mean-square (RMS) error against the finer 4×4×4 (k4) PBE mesh is 0.0226 eV/Å in ACE-D3 compared with 0.1068 eV/Å in Zhou EAM. At x = 1 the same deuterium force error is 0.0319 eV/Å in ACE-D3 compared with 0.1652 eV/Å in Zhou EAM. Refining PBE from the 3×3×3 (k3) mesh to the 4×4×4 (k4) mesh shifts those same-frame deuterium forces by 0.0074 eV/Å in Pd₃₂D₂₀ and 0.0095 eV/Å at x = 1, leaving the model ranking unchanged. Classical snapshots do not sample bead displacements around a ring centroid or establish force accuracy at the close D–D configurations seen in the quantum record.

Close agreement on classical thermal forces does not guarantee accurate site energies or restoring forces for quantum sampling. In the separate single-deuteron Pd₂₇D cell, PBE on a 2×2×2 (k2) mesh places the tetrahedral (T) minimum about 73 meV above the octahedral (O) minima. That ordering holds when the frozen k2 geometries are re-evaluated on the finer 3×3×3 (k3) mesh. ACE-D3 places the tetrahedral minimum about 10 meV below the octahedral minimum both on its own relaxed path and on those same PBE k2 coordinates. That mismatch identifies a site-energy bias between dilute wells rather than an error bar on the eight-bead (P8) ring radius of 0.1353 Å in loaded PdD₀.₆₃. The ring radius probes local restoring forces inside occupied cages while dilute hopping barriers probe passage between sites. A direct test of ACE-D3 for the eight-bead run requires first-principles force checks on sampled centroid and bead configurations separating inner-cage motion from close D–D pairs. Neither benchmark measures a quantum transport or collision rate.

[FIG parity] Forces against first principles. Each Cartesian force component from ACE-D3 and Zhou EAM plotted against PBE on the same two 300 K classical snapshots at each loading using the finer 4×4×4 PBE mesh. Choose a loading.

[FIG hop-common] Energy along the hop on shared geometries. Energy of one deuteron at the same five relaxed PBE geometries along the octahedral to tetrahedral to octahedral path (two wells, the tetrahedral site and the two passes) scored with first-principles PBE, ACE-D3 and Zhou EAM. Each is referenced to its own first octahedral site.

## 06 Limits | What the run leaves out

1. **Quantum volume relaxation and finer bead resolution.** This eight-bead run holds the classically relaxed cell fixed and leaves a +0.23238 GPa quantum pressure. Quantum lattice expansion and higher bead counts can shift both cage widths and the close-distance tail.
2. **Long-time site exchange and real-crystal structure.** The short periodic supercell omits free surfaces, dislocations, extended loading gradients and macroscopic vacancies. Longer sampling is needed to separate transient site redistribution from a stationary bulk population or steady diffusion.
3. **Real-time quantum dynamics and nuclear reactions.** Path-integral molecular dynamics samples equilibrium spatial statistics on a fitted Born–Oppenheimer potential in imaginary time. Electron exchange, electronic excitations and nuclear reactions are absent, so close bead separations describe static spatial overlap rather than scattering histories or reaction rates.

## References

1. H. Akiba, M. Kofu and O. Yamamuro, *Exceptional Hydrogen Absorption of Palladium Nanoparticles*, Hamon 27, 95–99 (2017), [author review with explicit refined B values](https://www.jstage.jst.go.jp/article/hamon/27/3/27_95/_pdf/-char/en), DOI [10.5611/hamon.27.3_95](https://doi.org/10.5611/hamon.27.3_95). Underlying experiment: H. Akiba et al., *Nanometer-Size Effect on Hydrogen Sites in Palladium Lattice*, JACS 138, 10238–10243 (2016), [10.1021/jacs.6b04970](https://doi.org/10.1021/jacs.6b04970). Numerical values above come from the open author review rather than directly from the closed original article.
2. J. M. Rowe et al., *Lattice Dynamics of a Single Crystal of PdD₀.₆₃*, Phys. Rev. Lett. 33, 1297–1300 (1974), [DOI:10.1103/PhysRevLett.33.1297](https://doi.org/10.1103/PhysRevLett.33.1297).
3. Published PBE+D3 ACE potential, [10.1002/adma.202410951](https://doi.org/10.1002/adma.202410951), exact [NIST potential file](https://www.ctcms.nist.gov/potentials/Download/2024--Ngoipala-A-Schott-C-Briega-Martos-V-et-al--Pd-H/1/pdH_D3.yaml). The exact YAML hash identifies the force law used here.
