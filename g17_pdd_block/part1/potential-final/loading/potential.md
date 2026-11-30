## Comparing the force laws on the same thermal atoms

**ACE-D3 gives smaller thermal force errors for every species and loading on both PBE meshes.** Pooling equal-weight Cartesian component residuals over two frozen 300 K-target frames per loading gives the following k4 comparison. The same-frame k3→k4 change is a measure of observed mesh sensitivity, not an error bound.

| D/Pd | Species | ACE-D3 RMS (eV/Å) | Zhou RMS (eV/Å) | PBE k3→k4 RMS change (eV/Å) |
|---:|:---|---:|---:|---:|
| 0 | Pd | 0.0292 | 0.2259 | 0.0142 |
| 0.625 | Pd | 0.0510 | 0.2672 | 0.0146 |
| 0.625 | D | 0.0226 | 0.1068 | 0.0074 |
| 1 | Pd | 0.0431 | 0.2139 | 0.0119 |
| 1 | D | 0.0319 | 0.1652 | 0.0095 |

These frozen configurations come from classical ACE-D3 NVT, so both models are tested on the same atoms rather than on separate equilibrium ensembles.

**The force ranking does not carry over to every energy difference.** At x = 0.625 the within-composition s2−s1 change is −0.067 eV for ACE-D3 and −0.127 eV for Zhou. PBE’s electronic free-energy change moves from −0.094 eV at k3 to −0.129 eV at k4 and −0.118 eV at k5; its extrapolated-energy change at k5 is −0.120 eV. Zhou is closer on this pair at k4 and k5 for both conventions. At k5 the absolute differences from PBE are 8.8/7.2 meV (free/extrapolated) for Zhou and 51.3/52.9 meV for ACE-D3. ACE-D3 is closer at k3 on this pair, and at k3 and k4 for the two end-member pairs. The k5 check covers only x = 0.625. This is a comparison of differences within each method, not a ranking of absolute energy zeros or of energies across the full Pd–D landscape.

**The measured tracer motion and the dilute hop are different observables.** The 40.096 ps periodic ACE-D3 PdD₀.₆₃ record near 302 K gives 5.24 × 10⁻⁷ cm²/s from the 5–10 ps lag window; the two 20 ps halves give 4.94 and 5.51 × 10⁻⁷ cm²/s. In the separate, single-D Pd₂₇D cell, the relaxed barriers are 0.206 eV for PBE k2, 0.147 eV for ACE-D3 and 0.137 eV for Zhou. Frozen k3 evaluation of the PBE landmarks gives 0.198 eV. ACE-D3 also places the dilute tetrahedral well below O by about 10 meV, whereas PBE places it 73 meV above O; scoring identical PBE wells preserves that disagreement. The static dilute path diagnoses a site-energy bias, not its size or kinetic consequence in the loaded tracer record, where occupancy and correlated returns matter.
