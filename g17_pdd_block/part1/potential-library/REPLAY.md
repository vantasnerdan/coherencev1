# Exact sources and replay

The thermal coordinates in `thermal/input/` and the dilute seed in `hop/` are immutable scientific inputs. The two exact potential bytes travel with the capsule under `potentials/`. `SHA256SUMS` binds all members. A path embedded in a native record names the original producer's location; SHA-256, not that path, is its portable identity. Preserve source files byte for byte when moving a case.

| Source | Identity and role |
|---|---|
| ACE-D3 (`pdH_D3.yaml`) | `ab6a56f93d2e89570825930299f20174b2251bd177e7d76840066bc396037705`. [Ngoipala et al., Experimental Section](https://pmc.ncbi.nlm.nih.gov/articles/PMC11775870/#adma202410951-sec-0080), PBE-D3-trained ACE. This is the G17 production file, not a generic ACE or a new fit. |
| Zhou (`PdH_Zhou_June29_2007_2.set`) | `bd816b2f8510b1642671afd0dd15bc4590df2fb6ed3cce585b3f9ca7ae06e7b5`. [Zhou et al., *J. Mater. Res.* 23, 704–718 (2008)](https://doi.org/10.1557/JMR.2008.0090), [NIST Pd–H potential repository](https://www.ctcms.nist.gov/potentials/system/Pd-H/). D is H type with the isotope mass. |
| LAMMPS native evaluator | Official static Linux `30Sep2026_update1` bundle `6a28f4b9ae1b484cd8082102306a3656a97f3a14e933923bfeac28c23a388df8`; archived per-result executable SHA. ACE `pace product`, Zhou `eam/alloy`. Archived G17 coupon was replayed on this build before new calculations. |
| Plain PBE reference | GPAW `26.7.0`, ASE `3.29.0`; `Pd.10.PBE.gz` `3c6cfd1de7e6d6815d58c9521b2bc7cec27ede8e83554ed1f0151f979761bbb4` and `H.PBE.gz` `3136ad73c02d471f99dd5f82e451b2061952970556a260d38b53b5020dc94ae7`; no explicit dispersion. The original reference sets, full decks and executable identifiers are recorded in native inputs/outputs. |
| G14 constrained scan | Included under `hop/g14/`; producer summary `a68ab8a4090724c8e5f10ddf2e1005d03a9b8df0f3db9cd99fac7c0b08a3edcd`. Original relaxed scan images and signed O/T displacement records seed the unrestrained finite-cell bands; they are not CI-NEB results. |
| Graded Zhou column | Unpublished Coherencev1 draft asset 811746649; archive `96861018f9ab0abfcd0ca1973d20edc7702a94de10e191e72050fbab45665ebc`, `lagged-displacement-summary.json` `765bc60c0fa6fdac41d8697afdcf4ab30fcf252aafc872b7aeefcf1718bc15fc`. Paper asset 812419827 includes the run context and plotted fit. |
| Experimental PdD diffusivity | G. Wollenweber, K.-H. Klatt, J. Völkl and G. Alefeld, “Reversed Isotope Dependence for Hydrogen Diffusion in Palladium,” [*Z. Naturforsch. A* 26, 922–923 (1971)](https://doi.org/10.1515/zna-1971-0522). Read the original PDF (bytes SHA `0432e745a7eb4f9f2ac03cf478cf785144c8b84398e3f8e796099c4d3a201d5b`), Fig. 1 and fit. Not a static or directional barrier measurement. |

Readouts do not rerun any solver. Validate outer and member hashes first, then run (output paths must be new):

```sh
python scripts/thermal_compare.py --input thermal/input --reference thermal/gpaw \
  --candidates thermal/candidates --output replay/thermal --production-mesh 4 --control-mesh 3 --control-mesh 5
return_dir=hop/native/returns/g17-potential-dilute-neb-k2-cont-k3-return
python scripts/hop_compare.py --seed hop/hop-input.json --ace-d3 hop/native/ace-d3 \
  --zhou hop/native/zhou --pbe-k2 "$return_dir/pbe-k2-cont" \
  --pbe-k3 "$return_dir/pbe-k3" --transfer "$return_dir" --output replay/hop.csv
```

Replay CSVs have hash-stable numerical content; the thermal JSON also records local artifact paths. `thermal/input/<loading>/` has the actual generated LAMMPS deck, initial positions, native dumps, reported temperatures and log. The two run notes under `scripts/` specify exact native invocations and independent CPU placement. Runtime settings are scientific inputs; do not substitute a sampling thermostat, potential, PAW file, ordinary energy gauge for GPAW forces, or a coarser mesh silently.

For a redacted remote NEB return, pass `--transfer` pointing to each preserved return root with `SHA256SUMS` and its `ORIGINAL-SHA256SUMS-*` manifests. Point `--pbe-k2` and `--pbe-k3` to the actual transferred case subdirectories. The hop reader requires the source hash from the original manifest and independently checks the delivered redacted bytes against their separate member hash. It emits both identities and rejects a step-limited NEB as a converged reference. Do not edit or re-pin an archived redacted file to make it appear original.

`hop/common-pbe-k2.json` reports both potentials on exactly the converged PBE k2 wells and climbing images. To regenerate it with the exact LAMMPS binary and `LAMMPS_COMMAND` set, use `scripts/hop_fixed.py --seed hop/hop-input.json --seed-sha256 f54fa1fff029562646e8636ed63a8271e8c3331107c30a31e883bb2aeb30d49c --pbe-k2 "$return_dir/pbe-k2-cont" --transfer "$return_dir" --potentials potentials --output replay/common-pbe-k2.json`. `evidence/hop-fixed-g14.json` is the separately constrained seven-image seed comparison, not the CI-NEB.
