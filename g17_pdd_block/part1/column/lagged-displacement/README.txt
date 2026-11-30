Lagged D self-displacement readout of the J2r a1 graded column (readout only, no MD).

Inputs: the 49 committed D-coordinate objects of generation-000034 history (hashes in selected-objects.json and
in the summary), window-000 damped-ids.txt and production-bounds.txt from the a1 return, and the
production-reference / final-frame dumps for host drift. All object hashes were checked on read.

Run: python3 -I msd_readout.py <part1 bundle dir> <objects dir> selected-objects.json damped-ids.txt production-bounds.txt <out>
(numpy 2.x; trajectory.frames from the part1 bundle reads the native dumps.)

lagged-displacement.csv: subset x depth bin x origin block x lag x axis -> pairs, atoms at origin (all-origin rows),
<dr>, <dr^2>, centered <dr^2>-<dr>^2 (A, A^2). lagged-displacement-summary.json: clock, units, geometry, bath
definition, unwrap check, centered-MSD slopes over 5-30 ps per subset/depth with per-block values and spread,
and the Pd host drift by depth between steps 0 and 200704.
