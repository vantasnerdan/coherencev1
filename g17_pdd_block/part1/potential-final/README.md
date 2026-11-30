# Potential comparison inserts for the three Pd–D papers

`column/potential.md`, `loading/potential.md` and `quantum/potential.md` are separate editorial inserts. This refresh uses Giuliano’s completed native benchmark, superseding the earlier partial figures and the “PBE path still running” wording. The two figures can be shared across papers.

| Figure | Single data file | Rendering contract |
|---|---|---|
| Thermal force parity | `figures/thermal-force-parity.json` | Use k4 as the primary view and k3 as the control. Plot PBE Cartesian force on x and model force on y (eV/Å), with equal axes, grouped by method, loading and species. `by_loading` gives pooled residual RMS and exact coverage. Omit x0/D. The force arrays are unchanged; `final_energy_comparison.rows` appends the complete native s2−s1 energy table by method, mesh and convention, including the two x=.625 k5 points. Use rows for frame s2 for contrasts, not absolute-energy parity. |
| Dilute migration | `figures/dilute-hop.json` | Left `panels.common_coordinate`: all three laws scored the same five relaxed PBE k2 locations in O0→peak-O0-T→T→peak-T-O1→O1 order. Right `panels.independent_neb`: the separately relaxed bands of each law; show k3 PBE as unconnected fixed-geometry markers, not a fourth relaxed path. Plot `relative_O0_eV` against `seed_fraction` (original path labels, not length or time). Each series has its own O0 energy zero. `g14_constrained_reference` holds the historical seven-point comparison; do not substitute it for either principal panel. |

## Reproduce and refresh from native returns

Use the exact integrated native archive in `sources/native-returns.json`: Coherencev1 draft 460942972, asset **813999368**. Verify its outer digest, extract, and run `sha256sum -c SHA256SUMS` from `g17-potential-library/`. If the earlier complete k3/k4 parity JSON is already available from asset 812967691, reuse it. Otherwise generate it from the integrated native root using the first command.

```sh
NATIVE_ROOT=/path/to/g17-potential-library
python3 read_thermal_points.py --input "$NATIVE_ROOT/thermal/input" \
   --reference "$NATIVE_ROOT/thermal/gpaw" --candidates "$NATIVE_ROOT/thermal/candidates" \
   --output k34-parity.json
python3 read_final_comparison.py "$NATIVE_ROOT" k34-parity.json regenerated
```

The final projector reads the accepted native terminal bands and their CSV identities. The remotely transferred PBE receipts preserve separate archived and original SHA-256s. This is figure extraction only, with no native simulation, refit or force evaluation. `MANIFEST.sha256` binds the files of this handoff. No rendered images are included.
