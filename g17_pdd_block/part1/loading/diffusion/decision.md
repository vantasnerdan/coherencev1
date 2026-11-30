# Optional x063 ACE-D3 diffusion decision — no continuation launched

## What the existing record says

The original classical ACE-D3 x063 position stream is now available: asset **812399715**, `g17-x063-ace-d3-classical-position-force.bin`, 34,230,162 bytes, SHA-256 `3bdf567c11c6ca12553066e9a8f1b818217edad6bb50a64ac32c04359f1c5378`. Its 82 frames cover native steps 0…8100, or 0…4.05 ps, at 0.05 ps stride; the underlying NVE run ends at 4.096 ps. It contains 4000 Pd and 2520 D in the fixed 40.5110388083 Å cubic cell.

`data/lag_msd.csv`, `data/origin_msd.csv` and `data/diffusion_readout.json` contain a direct readout, reproducible with `scripts/diffusion_readout.py`. Each atom is unwrapped by consecutive minimum-image increments; the instantaneous unwrapped Pd center of mass is subtracted before forming every D displacement. The largest observed saved-interval Cartesian increment is 1.36322 Å, well below half the cell length. The Pd COM changes by (0.000170, 0.000132, −0.000268) Å across the record. This small observed drift was removed, not assumed absent.

The averaged lag MSD already has a positive, approximately linear trend over portions of the sub-2 ps lag range. It does **not** yet identify a unique long-time Einstein diffusion coefficient:

| Lag fit (ps) | Slope (Å²/ps) | Free intercept (Å²) | Descriptive apparent slope/6 (m²/s) | R² |
|---|---:|---:|---:|---:|
| 0.25–1.00 | 0.037491 | 0.209845 | 6.249×10⁻¹¹ | 0.9725 |
| 0.50–1.50 | 0.034831 | 0.211799 | 5.805×10⁻¹¹ | 0.9901 |
| 1.00–2.00 | 0.027384 | 0.221137 | 4.564×10⁻¹¹ | 0.9872 |

Over the last range, early-origin and late-origin slopes are 0.022401 and 0.032257 Å²/ps, corresponding descriptively to 3.734×10⁻¹¹ and 5.376×10⁻¹¹ m²/s. These origin sets overlap in physical time and are not independent error bars. The change of all-origin slope with fitting lag is about 27% between the first and last ranges, while the approximately 0.21–0.22 Å² cage/vibrational intercept is still much larger than the extra lag-dependent displacement across one picosecond. A high R² alone cannot distinguish cage relaxation from asymptotic transport. No zero diffusivity is inferred, and no diffusion coefficient is added to the loading paper.

## Minimum useful extra clock, conditional on the science question

**Question:** does the positive lag-dependent growth survive beyond cage motion and persist across origins and time blocks for this exact classical law/cohort? The smallest useful next record is about **40 ps total NVE**, not another 4 ps window. Choose **36.000 ps additional**, yielding **40.096 ps total** and 72,000 additional native steps, only if separately authorized.

Two sensitivities explain that clock:

* With a late observed intercept c ≈ 0.22 Å² and slope s ≈ 0.027 Å²/ps, the lag-dependent term becomes comparable with cage motion only near c/s ≈ 8 ps. A first target fitting range of 5–10 ps, with at least four times the largest lag in total record length, is therefore informative. At slower true D it will not be enough: for D = 10⁻¹¹ m²/s, 6D = 0.006 Å²/ps and the same crossover is roughly 37 ps.
* For an **illustrative uncorrelated nearest-octahedral hop model**, hop length squared is a²/2 ≈ 8.2067 Å² and per-atom hop rate is Γ = 6D/(a²/2), using D in Å²/ps. N_D = 2520 gives roughly 9.21 pooled hops/ps at D = 5×10⁻¹¹ m²/s. A Poisson 10% one-standard-deviation count precision would need 100 independent events, about 10.9 ps. At D = 10⁻¹¹ m²/s it needs about 54.3 ps. If only 10% of pooled events are effectively independent because of correlated hops or backtracking, these clocks become about 109 and 543 ps. These are sensitivity estimates, not measured hop counts or a promise of precision. A correlation factor and stable site dwell would have to be measured before using this model to interpret D.

The 40 ps record is therefore a minimum **decision experiment** for the observed trend, not an automatic high-precision transport measurement. Stop there and report either persistent lag/volume-dependent transport evidence or continuing ambiguity; do not automatically extend to the sensitivity clocks.

## Actual rate and bounded proposed use

The original x063 ACE `lammps.log` reports **8192 NVE steps in 396.659 s**, **20.653 timesteps/s**, or **0.892 ns/day**, on the original GPU-A execution. That is 4.096 ps in 396.659 s, about 96.84 s per ps of native production with its saved outputs. At the same measured rate, 36 extra ps costs about **3486 s (58 min)** before restart/startup/transfer overhead. The separate NPT loop was 8000 steps in 381.122 s; it is not charged again because this proposal consumes the existing NVE final state. The original log SHA and bytes are in `sources.json`; the table-source return is asset 804519436.

Proposed authorization, **not granted by this note**: one GPU-A continuation of that exact x063 ACE state, at most 72,000 additional steps and 4,200 s native wall time, one job only, no new seed, no new thermostat/NPT, no new loading or force law, no retries or further clocks without another decision. Reaching either cap stops native work. A wall interruption leaves the attained clock explicit; it does not authorize completion beyond the cap. No job has been started here.

## Exact state consumption and analysis

1. Obtain the original `final.restart` from the same x063 ACE return lineage: **574,666 bytes**, SHA-256 **`11a74e3bebbfecabcf90b1fd3b867a5841b5409e7997907367ae9e3cbeab6c7f`**, recorded in the immutable `return-manifest.json`. It is still a GPU-A retained object, not presumed to be in the compact return. Use the compatible native LAMMPS/PACE build and original ACE potential SHA **`ab6a56f93d2e89570825930299f20174b2251bd177e7d76840066bc396037705`**. Consume the existing native positions, velocities, cell, species and IDs, rather than recreating velocities from `thermal.data` or `final.data`. This is a proposal until the actual restart bytes are supplied and bound.
2. Preserve the 0.5 fs timestep, 4000 Pd/2520 D, fixed 40.5110388083 Å cubic cell, zero bath and the actual Pd/D masses. Continue from native step 8192 to 80192, retaining the original absolute production clock. Do not minimize, rethermalize, resample velocities, remap occupancy, or substitute a different checkpoint. Save every 100 native steps (0.05 ps) with stable IDs and periodic image flags or unwrapped coordinates; retain a same-step export and restart at each attained endpoint. Record any new native build identity and distinguish exact state continuation from byte-identical subsequent dynamics.
3. Keep the original frames at steps 0…8100. The continuation's regular dump grid resumes at step 8200, so the combined regular sampling is 0,100,…80100 without inventing a frame at 8192. Boundary exports at 8192 and the final 80192 are separate witnesses, not extra points in a uniform FFT/lag grid. Reject a duplicated/missing native ID or wrong populated isotope; never repair the scientific cohort silently.
4. Apply the same consecutive unwrap and Pd-COM correction as the existing script. Compute all-origin M(τ) = mean\_i,t |[r_i(t+τ)−R_Pd(t+τ)]−[r_i(t)−R_Pd(t)]|², with origin counts. Report Cartesian components as well as the sum. Fit **free-intercept** lines over 2–5, 5–10 and the available 10–15 ps ranges, retaining rather than suppressing window dependence. The 5–10 ps fit is the primary first decision; the longer range has fewer independent spans.
5. Repeat the 5–10 ps fit separately in the first and last 20 ps halves; use block-length sensitivity and nonoverlapping time origins to describe uncertainty. Do not treat overlapping lag origins, 2520 atoms, or all CSV rows as independent trials. Relate changes to actual temperature/energy drift. If a site-hop analysis is used, assign nearest octahedral sites in the host-registered cell, require sustained residence on both sides of a transition and report the chosen dwell time and its sensitivity; rapid recrossings are not independent hops. No threshold converts the current short-time MSD directly into counted hops.

The **J2r Zhou graded-column 50 ps preparation plus 100.352 ps record is not interchangeable**: its force law, geometry, loading profile, boundaries and clock differ. It supplies no extra x063 ACE lag origins. The loading/vacancy science page and its figures are complete independently of this optional decision.
