# G17 potential comparison

## Thermal forces and energy differences

**ACE-D3 better reproduces PBE forces across all six snapshots.** Pooling both snapshots within each loading, the change in PBE forces between k3 and k4 is too small to reverse any species ranking. All snapshots came from ACE-D3 dynamics; the comparison does not cover off-equilibrium impact configurations or establish transferability to other trajectories.

| D/Pd | Species | ACE-D3 vs PBE k4 (eV/Å) | Zhou vs PBE k4 (eV/Å) | PBE k3→k4 (eV/Å) |
|---:|---|---:|---:|---:|
| 0 | Pd | 0.02924 | 0.22592 | 0.01416 |
| 0.625 | Pd | 0.05098 | 0.26720 | 0.01459 |
| 0.625 | D | 0.02260 | 0.10684 | 0.00737 |
| 1 | Pd | 0.04312 | 0.21386 | 0.01191 |
| 1 | D | 0.03185 | 0.16515 | 0.00954 |

These are Cartesian component RMS values, not norms of force vectors. Snapshots were prescribed at 5 and 9 ps without selection for instantaneous temperature or agreement. Time-sampled means from 4 to 9 ps were 308.79, 296.62 and 301.34 K; the coarse-grained trajectory temperature is not the instantaneous kinetic temperature of each small cell.

**ACE-D3 is closer on the two end-member energy differences; Zhou is closer on the mid-loading pair at the finer meshes.** These are total-energy differences `s2−s1` at fixed composition. Absolute energy offsets across models are not errors.

| D/Pd | PBE k3 free (eV) | PBE k4 free (eV) | PBE k5 free (eV) | ACE-D3 (eV) | Zhou (eV) |
|---:|---:|---:|---:|---:|---:|
| 0 | +0.16604 | +0.17143 | — | +0.16630 | +0.08738 |
| 0.625 | −0.09436 | −0.12912 | −0.11821 | −0.06693 | −0.12704 |
| 1 | −0.45968 | −0.44468 | — | −0.44398 | −0.23298 |

At x = 0.625, k3→k4 changed which potential was closer. The k5 check on only those two frozen geometries moved the contrast by 0.01091 eV (free) and 0.01321 eV (extrapolated) relative to k4, below the 0.03 eV target. Zhou's absolute error at k5 is 0.00882/0.00722 eV (free/extrapolated), versus 0.05128/0.05289 eV for ACE-D3. The k4→k5 force change is only 0.00850 eV/Å for Pd and 0.00403 for D. This contrast favors Zhou on this pair despite its larger force errors; it is not a claim about relative energies in all PdD configurations.

## Dilute hopping and the column diffusivity gap

**Both potentials underestimate the PBE hop barrier, but only Zhou preserves PBE's ordering of the two sites.** All three independently optimized CI-NEBs between adjacent octahedral wells retain a tetrahedral well on the tested route. There is one D in the same periodic 27-Pd cell for each model; this is not an extrapolation to zero concentration. The table reports the higher of the two passes; forward and reverse values agree to the precision shown.

| Method | Peak relative to O (eV) | T−O (eV) | Peak relative to T (eV) | Max band residual (eV/Å) |
|---|---:|---:|---:|---:|
| GPAW/PBE k2 CI-NEB | 0.20585 | +0.07272 | 0.13313 | 0.01498 |
| GPAW/PBE k3 on fixed k2 landmarks | 0.19799 | +0.07250 | 0.12549 | not optimized |
| ACE-D3 CI-NEB | 0.14733 | −0.00985 | 0.15717 | 0.01455 |
| Zhou CI-NEB | 0.13714 | +0.10742 | 0.02972 | 0.01313 |

The k3 single points lower both PBE saddle heights relative to O by 0.0079 eV, without changing the ordering of the wells. Both candidates underestimate that refined reference by about 0.05–0.06 eV. ACE-D3's reversal is **not just a consequence of relaxing different geometries**: on the *same* relaxed PBE k2 O and T geometries, T−O is +0.07272 eV for PBE, −0.01018 eV for ACE-D3 and +0.14069 eV for Zhou (`hop/common-pbe-k2.json`). Thus ACE-D3’s much better thermal force agreement does not extend to the relative stability of these dilute wells. Local host-relaxed D curvature is not a full Pd+D Hessian.

The first PBE CI-NEB stopped above tolerance because of a spacing force on a nonclimbing image. The first leg resumed from its saved geometry, and both legs converged without relaxing the force tolerance. The capsule preserves both runs. The k3 values test mesh sensitivity at fixed coordinates; they are not a separately optimized path.

**Zhou’s low dilute barrier is consistent with faster diffusion, but it does not explain the column ratio on its own.** The graded, unirradiated, single-crystal Zhou column had mean D/Pd 0.00807. Its drift-centered tracer diffusivity, pooled over three axes and 5–30 ps lags, was $4.793\times10^{-6}$ cm²/s. The [1971 Gorsky polycrystal D fit](https://doi.org/10.1515/zna-1971-0522) for 0.2–0.6 at.% gives $5.731\times10^{-7}$ cm²/s at 299 K with activation $0.206\pm0.007$ eV. The quotient is 8.36, not a matched specimen, thermal bin, direction or transport observable. At 299 K an 8.36× rate factor would correspond to a 0.0547 eV barrier reduction **if all prefactors and mechanisms were equal**. Neither that assumption nor the substitution of a static Born–Oppenheimer barrier for an experimental activation slope is justified here. In particular, ACE-D3’s different lowest well could change occupation and escape kinetics; it is not a demonstrated correction to the Zhou rate.

A single chosen crowded hop at D/Pd ≈0.63 would not adjudicate the graded column comparison, so no loaded barrier is inferred. A loading-specific transport claim needs a defined distribution of occupied local environments and matched kinetic observables.
