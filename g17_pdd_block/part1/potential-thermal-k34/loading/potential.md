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

**The two-frame energy difference at x = 0.625 is more sensitive to the electronic mesh than the force ranking.** The within-composition s2−s1 energy change is −0.067 eV with ACE-D3 and −0.127 eV with Zhou. The PBE electronic free-energy change moves from −0.094 eV at k3 to −0.129 eV at k4; the extrapolated-energy change moves from −0.094 to −0.133 eV. With either energy convention, ACE-D3 is closer at k3 and Zhou is closer at k4. For x = 0 and x = 1, ACE-D3 is closer at both meshes for these two-frame differences. The result at x = 0.625 is mesh-sensitive; neither these within-method energy differences nor the pending k5 comparison can be replaced by comparing absolute energy zeros.

**The periodic ACE-D3 material shows sustained D tracer motion, but this is not a measurement of one dilute hop.** The 40.096 ps PdD₀.₆₃ trajectory near 302 K gives 5.24 × 10⁻⁷ cm²/s from the 5–10 ps lag window; the two 20 ps halves give 4.94 and 5.51 × 10⁻⁷ cm²/s. In separate dilute Pd₂₇D paths, the relaxed barriers are 0.147 eV in ACE-D3 and 0.137 eV in Zhou, but their tetrahedral intermediate lies below the octahedral ends in ACE-D3 and above in Zhou. **[Pending native PBE CI-NEB + k3 landmarks: report the electronic path ordering separately from the x = 0.63 tracer estimate.]** Static barriers and site preference do not set the net tracer rate at x = 0.63, where site occupancy, correlated returns and the different host volume change the link from a barrier to a displacement.
