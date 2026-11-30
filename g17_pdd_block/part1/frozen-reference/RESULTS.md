# G17 Part 1: frozen PdD reference

**Keep ACE-D3 as the Part 1 baseline on the evidence from this frozen quartet.** It is closer to PBE than Zhou EAM on the balanced energy and every species-resolved whole-frame force comparison at both meshes. This ranking is not a general potential validation. The parent was an ACE-D3 trajectory, and the comparison is against plain PBE, not a reconstruction of the ACE-D3 training labels.

## Frozen energy balance

The observable is `[E(Pd31D20)−E(Pd32D20)]−[E(Pd31)−E(Pd32)]`, removing the same Pd ID 128 and holding all common atoms fixed. Negative means D loading lowers the deletion cost in this particular configuration. It is not a relaxed vacancy formation free energy.

| Reference or potential | Frozen contrast (eV) |
| --- | ---: |
| GPAW PBE, 3³ | −0.88384 |
| GPAW PBE, 4³ | −0.82230 |
| ACE-D3 | −0.76219 |
| Zhou EAM | −2.10767 |

The observed mesh change is 0.06154 eV. ACE-D3 is 0.06011 eV from fine PBE; EAM is 1.28537 eV away. A third mesh is not needed to distinguish these candidates on this result; this is not a bound on the continuum-k value or a proof of absolute agreement.

## Local forces

Radial numbers are changes in force, not motion. In the loaded cage the first-shell Pd force change is inward on all 12 tracked Pd, and the five cage D have mixed signs. None of these signs flips between GPAW meshes.

| Tracked cage species | GPAW mesh movement (eV/Å RMS) | ACE-D3 error vs 4³ | EAM error vs 4³ |
| --- | ---: | ---: | ---: |
| Loaded Pd | 0.00766 | 0.06519 | 0.10976 |
| Loaded D | 0.00404 | 0.07048 | 0.11005 |
| Bare host Pd | 0.01355 | 0.04040 | 0.03957 |

The bare-host radial ranking is unresolved at the measured mesh spread. It must not inherit the loaded result. `comparison.json` contains the exact stable IDs, Cartesian component errors, and signed radial values.

No new fit is indicated by this set. The largest remaining omissions are independent temperatures/loadings and other cages, relaxation/free-energy and surface behavior, and fast close-approach/electronic dynamics. No surface or impact claim, nuclear inference, or G16 thermal correction follows from this result. See `REPLAY.md` for the native and saved-output commands.
