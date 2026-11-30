# Loading and vacancies reshape the Pd–D vibrational landscape

## Abstract

Increasing deuterium loading expands the periodic Pd host and changes its vibrational spectrum, but the size of both effects depends strongly on the many-body force law. Twelve matched-cohort classical records compare ACE-D3 and Zhou EAM with deuterium masses across six compositions, including a dilute two-D cell and a uniform 1% Pd-vacancy population. At D/Pd = 0.63, ACE-D3 gives a 4.05046 Å preparation lattice parameter and a 39.38 meV summed D Γ optical maximum; Zhou gives 4.19214 Å and 27.26 meV. Frozen first-principles deletion calculations also show that D lowers the local Pd-deletion cost: −0.884/−0.822 eV with PBE at two electronic meshes, compared with −0.762 eV for ACE-D3 and −2.108 eV for Zhou.

## Findings

### Loading expands the host differently in the two force laws

The D-free and very dilute hosts have similar lattice parameters in both laws. The difference grows at high loading: at x = 0.63, Zhou's last-half NPT mean is 0.14169 Å above ACE-D3; at x = 1 the difference is 0.19967 Å. These are the states each law produces at zero applied pressure, not calculations constrained to a measured lattice spacing.

| Initial population | Pd / D atoms | Actual D/Pd | ACE-D3 a (Å) | Zhou-D a (Å) | ACE / Zhou NPT T (K) | ACE / Zhou NVE T (K) |
|---|---:|---:|---:|---:|---:|---:|
| x0 | 4000 / 0 | 0 | 3.898950 | 3.899438 | 299.93 / 299.79 | 302.56 / 303.37 |
| deep | 23328 / 2 | 0.0000857339 | 3.898958 | 3.899520 | 300.12 / 299.98 | 297.82 / 299.64 |
| near | 4000 / 53 | 0.01325 | 3.902559 | 3.905560 | 300.04 / 299.90 | 304.65 / 298.02 |
| x063 | 4000 / 2520 | 0.63 | 4.050456 | 4.192142 | 300.04 / 300.05 | 300.51 / 304.96 |
| uniform vacancy | 3960 / 2495 | 0.6300505 | 4.044686 | 4.182705 | 299.89 / 299.95 | 299.70 / 302.70 |
| x1 | 4000 / 4000 | 1 | 4.123131 | 4.322798 | 299.99 / 300.12 | 296.93 / 297.02 |

Here a is the last-half preparation mean, not the fixed NVE cell divided by its repeats; both are supplied separately in `data/case_summary.csv`. NVE T is the measured total kinetic temperature with three center-of-mass degrees of freedom removed. Neither temperatures nor frequencies have been rescaled to 300 K.

Diffraction provides useful nearby context rather than an exact composition-and-temperature match. The Risø foil report gives virgin Pd a = 3.895 Å and β-PdD a = 4.053 Å, with the latter composition inferred as x = 0.67–0.70; its cell stayed at or below 303.15 K, but the exact diffraction specimen temperature is not reported. Schirber–Morosin measured β-PdD over 0.8 < x < 0.98 at 77 K and extrapolated a = 4.084 Å to x = 1. That last value is neither an x = 1 measurement nor a 300 K anchor. Figure 1 keeps these conditions visible.

### The full dispersion maps show the loading-dependent vibrational changes

Figure 2 supplies separate Pd and D spectral-energy-density maps for every composition and both laws, along Γ–X [100], the short X–U edge equivalent to X–K, Γ–K [110], Γ–L [111], and the [001] direction. Figure 3 supplies the full q-integrated velocity DOS of the same records, including the high-energy remainder. Empty D panels at x0 mean no D atoms, not a measured zero spectrum.

At x = 0.63 the summed D Γ maximum in the 25–110 meV optical band is 39.3777 meV for ACE-D3 and 27.2615 meV for Zhou-D. The nearby 295 K neutron marker is 38.04 meV, at a reduced-q separation of 0.00810 from Γ in its digitized redraw. ACE-D3's D DOS maximum, 43.4164 meV, is a different observable and is not substituted for the Γ maximum. At x = 1 the Γ maxima are 40.3874 and 25.2421 meV. Figure 5 places the x063 force-law contrasts side by side without merging their different realized volumes or temperatures.

The neutron points are measurements on PdD0.63, separately marked at 150 and 295 K, digitized from the cited Rowe-data redraw. They appear only with the x063 dispersion comparison. Their visible vertical bars are redraw energy bars, not linewidths; the added digitization allowance is 0.5 meV and the within-redraw q allowance is 0.01 r.l.u. There is no measured DOS in these data and no measured dispersion at the other simulated compositions in this capsule. The 4.096 ps Hann record has 1.00968 meV bins and 1.51453 meV equivalent-noise bandwidth. The maxima describe finite-record velocity correlations, not fitted phonon lifetimes. Initial site labels are retained even when atoms move between sites, and disorder mixes wave vectors; the maps therefore show labelled-velocity correlations rather than assuming exact Bloch modes.

### D nearest distances retain a finite, loading-dependent short-distance population

Figure 4 gives the entire per-D nearest-neighbour distributions with their finite directed atom-frame counts, rather than only the smallest distance.

| Population | ACE / Zhou sampled minimum (Å) | ACE / Zhou directed counts strictly below 2 Å | D atom-frame exposure per law |
|---|---:|---:|---:|
| deep | 23.2805 / 22.9633 | 0 / 0 | 164 |
| near | 2.21487 / 2.33765 | 0 / 0 | 4346 |
| x063 | 1.69415 / 2.15595 | 148 / 0 | 206640 |
| uniform vacancy | 1.73394 / 2.14338 | 262 / 0 | 204590 |
| x1 | 1.82147 / 2.05817 | 72 / 0 | 328000 |

A nearest-distance observation is directed by the tracked D ID. Two D sharing a nearest pair can contribute twice, and successive configurations are correlated. The deep cell contains exactly two D, hence one unordered pair: its two nearest-distance entries in each frame are the same distance, not independent pairs. The zero counts mean no such samples in these records, not zero physical probability. There is no D-nearest distribution at x0. Nearest bins are `[lo,hi)`; raw counts, exposure, probability mass and density are supplied, with an explicit overflow bin. These distributions are not a density-normalized pair correlation g(r), encounter rates, or diffusion coefficients.

The uniform-vacancy cell removes 40 of the 4000 original Pd sites and has its own initial D layout. It has more sub-2 Å ACE samples than the pristine x063 record, but the different quenched layouts and realized states prevent treating that difference alone as a causal vacancy effect. The exact pristine/vacancy causal comparison below instead holds every common coordinate fixed.

### Frozen deletion isolates a local D-induced energetic response

The separate frozen quartet compares Pd32D20, Pd31D20, Pd32 and Pd31 at identical shared coordinates, deleting the same Pd ID 128. Its observable is

`Δ_D E_delete = [E(Pd31D20) − E(Pd32D20)] − [E(Pd31) − E(Pd32)]`.

Negative values mean D lowers the Pd-deletion cost in this particular frozen geometry. The quartet is cut from one 301.214 K ACE-D3 parent at D/Pd = 0.65625; the loaded coupon itself has D/Pd = 20/32. It is not the earlier cold local vacancy cage, the x063 periodic ensemble, or a re-equilibrated defect.

| Method | Frozen balanced contrast (eV) |
|---|---:|
| GPAW PBE, 3×3×3 electronic mesh | −0.883837 |
| GPAW PBE, 4×4×4 electronic mesh | −0.822302 |
| ACE-D3 | −0.762188 |
| Zhou EAM | −2.107671 |

The measured mesh movement is 0.061535 eV. ACE-D3 differs from the finer PBE value by 0.060114 eV; Zhou differs by 1.285369 eV. This comparison uses plain PBE, whereas ACE-D3 was trained to a PBE+D3 reference family. Figure 6 also supplies the signed radial force changes: the first-shell Pd response in the loaded cage is inward for all 12 tracked Pd in both PBE meshes; the five nearby D have mixed signs. These are force changes, not observed atomic motion. Bare-host radial errors need not follow the loaded-cage ranking.

`data/vacancy_absolute_energies.csv` retains each method's four raw energies and the separate PBE force-consistent and smearing-extrapolated energies. Absolute zeros differ between methods and species. Only the balanced same-method subtraction above cancels them; comparing unlike absolute energies would have no physical meaning. The quartet measures a conditional frozen response, not a relaxed vacancy formation free energy, a segregation free energy or a hop barrier.

## Methods

Native LAMMPS with the complete published Ngoipala ACE-D3 (`pace product`) and Zhou Pd–H EAM (`eam/alloy`) interactions was used with Pd = 106.42 u and D = 2.01410177812 u; the electronic H species in the potential is assigned the D mass. Each law consumes the same immutable initial atom/site cohort for a given composition. All atoms move in three periodic directions, with fixed species counts: 10×10×10 conventional fcc cells except the deep 18×18×18 cell with 23328 Pd and exactly two D. The six populations and realized temperatures are tabulated above. Following native minimization, each record has 4 ps isotropic zero-pressure NPT preparation near 300 K and 4.096 ps fixed-cell NVE at a 0.5 fs timestep; velocities are saved every 4 fs and positions every 0.05 ps. The ACE x1 record is the original locally continued CPU record, not another GPU realization. SED uses unitary spatial transforms of mass-weighted velocities on the initial site labels, four fcc reciprocal aliases, and one periodic-Hann time window; DOS integrates over q and velocity channels. Nearest distances use the actual periodic cell. The separate frozen quartet uses GPAW 26.7.0/ASE 3.29.0, neutral spin-paired PBE, 500 eV plane waves, Pd.10/H PAWs, 0.10 eV Gaussian occupations and 3³/4³ Γ-centered electronic meshes in an 8.119375839 Å cubic cell, with no ionic relaxation; the force-consistent electronic energy enters the balance.

## Three physical ingredients omitted

1. **Quantum nuclear motion.** These are classical trajectories. D zero-point spread and quantum anharmonic sampling can change the optical spectrum and short-distance population; bead coordinates or fictitious bead velocities have not been mixed into these spectra.
2. **Relaxed defect and long-time transport thermodynamics.** A frozen deletion and a short periodic record do not include equilibrium vacancy populations, relaxed trapping free energies or long-lag diffusion. Those mechanisms determine whether the sampled local rearrangements persist and redistribute D; the optional diffusion decision is supplied separately.
3. **Electronic excitation, beam energy deposition and nuclear reactions.** The selected ground-state force laws omit nonthermal electronic screening, stopping, and reaction products. They describe the unirradiated material landscape, not an impact or heat-production mechanism.

## Sources and figure data

Figure files, domains and plotting rules are in `figure_map.json`; all numerical inputs are mapped to SHA-256/byte identities in `data/provenance.json` and `sources.json`. The capsule contains tables and native inputs, not rendered figures. Principal sources: [Zhou et al., JMR 23, 704 (2008)](https://doi.org/10.1557/jmr.2008.0090); [Ngoipala et al., Advanced Materials](https://doi.org/10.1002/adma.202410951); [Rowe et al., PRL 33, 1297 (1974)](https://doi.org/10.1103/PhysRevLett.33.1297), digitized from [Mishra et al., Fig. S4(f)](https://arxiv.org/abs/2608.14949); [Risø-M-2806](https://backend.orbit.dtu.dk/ws/portalfiles/portal/55831261/ris_m_2806.pdf); [Schirber and Morosin, PRB 12, 117 (1975)](https://doi.org/10.1103/PhysRevB.12.117).
