# Potential comparison inserts for the three Pd–D papers

`column/potential.md`, `loading/potential.md`, and `quantum/potential.md` are separate editorial inserts. Bold pending passages identify what can be filled from later native outputs; they are not estimates. Mark or remove pending passages before publishing. The two figures can be shared by all three papers.

| Figure | Single data file | Rendering contract |
|---|---|---|
| Thermal force parity | `figures/thermal-force-parity.json` | Use `force_parity.by_mesh.k4` for the primary view and `k3` for the mesh control. Facet by loading (0, 0.625, 1), species, and potential; draw PBE force as x and model force as y, in eV/Å with equal scales, against y=x. Label the `by_loading` pooled component RMS and source coverage (two frames per loading; 24/24 native point records). Use `mesh_movement` for the observed same-frame k4−k3 RMS, not as an uncertainty bar. Omit x0/D. Relative energies are s2−s1 within a method, mesh and energy convention. The closest model at x = 0.625 depends on mesh; k5 is not in this return. |
| Dilute migration profile | `figures/dilute-hop.json` | Left: `panels.common_coordinate` shows the seven archived, identically constrained G14 geometries. Right: `panels.independent_neb` shows separately optimized paths and native leg boundaries; do not imply their Cartesian geometry matches. Horizontal seed fractions are path labels, not geometric arc length. Use meV or eV with explicit units; zero each series at its own first O as provided. Plot k3 PBE as unconnected frozen-landmark markers only. Pending/diagnostic records do not yield a saddle or a finite barrier. Do not connect a model’s independent path to the left panel or fill a PBE gap with its constrained shoulder. |

## Reproduce and refresh from native returns

See `sources/native-returns.json` for the exact release assets. Extract assets 812735771 and 812742408 into separate directories, verify `SHA256SUMS` in each, then overlay their nonconflicting `thermal/` and `hop/` trees under `NATIVE_ROOT`. The files retain Giuliano’s relative paths: `thermal/input/index.json`, `thermal/candidates/{ace-d3,zhou}/FRAME/point.json`, `thermal/gpaw/k{3,4}/FRAME/point.json`, `hop/{ace-d3,zhou}/terminal.json`, `hop/input.json` and `hop/fixed-constrained.json`. Add subsequent immutable PBE outputs at their matching mesh/frame paths after checking the returned hashes.
Extract `hop_neb.py` from input-method asset 812449310 to `NATIVE_ROOT/hop_neb.py` unchanged; the hop reader checks its exact hash as part of the native terminal contract.
For this thermal refresh extract **812959075** separately and verify its `SHA256SUMS`. Use that asset's `thermal/input`, `thermal/gpaw` and `thermal/candidates` together for the first command; the earlier two assets still supply the hop tree used by the second command.

```sh
python3 read_thermal_points.py --input NATIVE_ROOT/thermal/input \
   --reference NATIVE_ROOT/thermal/gpaw --candidates NATIVE_ROOT/thermal/candidates \
   --output regenerated-thermal-force-parity.json
python3 read_neb_terminals.py --source-root NATIVE_ROOT \
   --producer NATIVE_ROOT/hop_neb.py --output regenerated-dilute-hop.json
```

For PBE paths stored outside the default tree, add `--pbe-k2 PATH_TO_K2_TERMINAL --pbe-k3 PATH_TO_K3_TERMINAL` to the second command. The k3 result uses the terminal SHA and unchanged k2 coordinates. Write to a new output filename; the delivered files name exactly the currently available source set. Both readers are standard-library Python and launch no engine. The native input-method packets and source outputs remain on draft 460942972; `sources/native-returns.json` also binds the published-paper figures quoted in the inserts. `MANIFEST.sha256` records the files of this handoff. No rendered images are included.
