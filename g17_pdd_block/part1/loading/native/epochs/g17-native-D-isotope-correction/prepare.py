"""Build immutable full-depth Pd-D inputs and native reproducible LAMMPS decks.

Depth is physical Angstrom from the beam-facing (001) plane; SI profile bins
are converted once. Occupancy is static but every surviving atom is mobile.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import numpy as np
from model import HERE, MASS, sites, sha256

PROFILE = HERE/'evidence/profile-source.json'
ORIGINAL_PROFILE_SHA256 = 'e2e91077595de602b815ae86f45c1a675d6a553153272d0e1295b72e2a5a9943'


def chart_record():
    record=json.loads(PROFILE.read_text())
    if record['case']['condition']!='PdD' or record['case']['E_cm_keV']!=2.5:
        raise ValueError('The archived chart is not the selected 2.5-keV CM PdD record')
    return record


def bin_values(z_A, layers, values):
    z_m=np.asarray(z_A)*1e-10
    bottom=np.array([l[1] for l in layers])
    index=np.searchsorted(bottom,z_m,side='right')
    if np.any(index>=len(bottom)):
        raise ValueError('Requested geometry extends beyond supplied loading chart')
    return np.asarray(values)[index]


def cases():
    r=chart_record(); layers=r['layers']
    deep=next(l for l in layers if l[0]<=129e-9<l[1])
    ratio=np.array([l[3]/l[6] for l in layers])
    # `v` uses the same physical transport cells as the layer table; do not
    # interpolate a vacancy across the measured/modelled depth discontinuity.
    v=np.asarray(r['state']['v'])
    if len(v)!=len(layers):
        raise ValueError('Vacancy state and layers are not one-to-one')
    graded=lambda z:bin_values(z,layers,ratio)
    vac=lambda z:bin_values(z,layers,v)
    return {'x0':(0.,None),'near':(r['end']['DM5'],None),
            'deep':(deep[3]/deep[6],None),'x063':(.63,None),'x1':(1.,None),
            'graded':(graded,None),'graded_vacancy':(graded,vac)}


def write_data(path,s,free_surface=True):
    xyz=s['site_xyz']; cell=s['cell_A']; n=len(xyz)
    with Path(path).open('w') as f:
        f.write(f'Pd-D (001) fully mobile; immutable occupancy\n\n{n} atoms\n2 atom types\n\n')
        zlo,zhi=(-20.,cell[2,2]+20.) if free_surface else (0.,cell[2,2])
        f.write(f'0 {cell[0,0]:.15g} xlo xhi\n0 {cell[1,1]:.15g} ylo yhi\n{zlo:.15g} {zhi:.15g} zlo zhi\n\n')
        f.write(f'Masses\n\n1 {MASS[0]}\n2 {MASS[1]}\n\nAtoms # atomic\n\n')
        # Chunking avoids a second full 5-column floating copy of the block.
        for start in range(0,n,100000):
            stop=min(start+100000,n)
            row=np.column_stack((s['id'][start:stop],s['species'][start:stop],xyz[start:stop]))
            np.savetxt(f,row,fmt=['%d','%d','%.10f','%.10f','%.10f'])


def deck(out,s,thermal_ps=50.,production_ps=100.352,stride=8,dt_ps=.0005,
         force_law='eam',velocity_file=None):
    from model import forcefield
    style,potential=forcefield(force_law)
    lx,ly,lz=np.diag(s['cell_A']); guard=lz-150.; side=30.
    out=out.relative_to(HERE)
    velocity_file=velocity_file or out/'classical-velocity.bin'
    # Side damping keeps the seams outside the undamped observation core.
    return f'''# Run from Part 1 directory. Angstrom, ps, eV, u; D is type 2.
units metal
atom_style atomic
boundary p p f
atom_modify map array sort 0 0.0
read_data {out/'block.data'}
# Expand only empty space; no remap changes any occupied coordinate.
# m keeps a safe minimum box and follows any legitimately escaping atom.
change_box all z final -200 {lz+200:.12g} boundary p p m units box
group Pd type 1
group D type 2
compute pd_top Pd reduce min z
compute pd_back Pd reduce max z
pair_style {style}
pair_coeff * * {potential.relative_to(HERE)} Pd H
# The electronic H interaction does not define the nuclear isotope.
mass 1 {MASS[0]:.14g}
mass 2 {MASS[1]:.14g}
neighbor 1.0 bin
neigh_modify delay 0 every 1 check yes
thermo 100
thermo_style custom step time atoms temp pe ke etotal press pxx pyy pzz vol c_pd_top c_pd_back
thermo_modify lost error flush yes
min_style cg
min_modify dmax 0.05 norm max
minimize 1e-9 1e-4 1000 10000
reset_timestep 0
velocity all create 300 261128 mom yes rot no dist gaussian
timestep {dt_ps}
# Zero-pressure mobile lateral preparation; z has free surfaces.
fix equil all npt temp 300 300 0.05 x 0 0 0.5 y 0 0 0.5 couple xy
run {round(thermal_ps/dt_ps)}
unfix equil
variable physical_top equal $(c_pd_top:%.16g)
variable physical_back equal $(c_pd_back:%.16g)
variable guard_back equal ${{physical_back}}-150
print "${{physical_top}} ${{physical_back}} ${{guard_back}}" file {out/'production-bounds.txt'}
write_data {out/'thermal.data'}
write_restart {out/'thermal.restart'}
reset_timestep 0
write_dump all custom {out/'production-reference.bin'} id type x y z fx fy fz modify sort id
# Membership is fixed at the actual thermal positions, not the ideal sites.
region back block INF INF INF INF ${{guard_back}} INF units box
variable left equal xlo+{side}
region xlow block INF ${{left}} INF INF INF INF units box
variable right equal xhi-{side}
region xhigh block ${{right}} INF INF INF INF INF units box
variable lower equal ylo+{side}
region ylow block INF INF INF ${{lower}} INF INF units box
variable upper equal yhi-{side}
region yhigh block INF INF ${{upper}} INF INF INF units box
region outer union 5 back xlow xhigh ylow yhigh
group bath region outer
write_dump bath custom {out/'damped-ids.txt'} id modify sort id
fix motion all nve
fix absorb bath langevin 300 300 0.2 261129 zero yes
dump velocities all custom {stride} {velocity_file} id vx vy vz
dump_modify velocities sort id first yes
# Exact native-double witness, without splitting/restarting the production run.
variable witness_step equal "ternary(step<32,step+8,1000000000)"
dump witness all custom {stride} {out/'velocity-native-witness.bin'} id vx vy vz
dump_modify witness sort id first yes every v_witness_step
# Sparse all-atom configurations retain raw forces and geometry for DFT.
dump configurations all custom 1000 {out/'classical-position-force.bin'} id type x y z fx fy fz
dump_modify configurations sort id
restart 20000 {out/'classical-a.restart'} {out/'classical-b.restart'}
run {round(production_ps/dt_ps)}
undump velocities
undump configurations
undump witness
write_data {out/'classical-final.data'}
write_restart {out/'classical-final.restart'}
'''


def configuration(force_law):
    from model import forcefield
    style,potential=forcefield(force_law)
    return dict(frame_dt_ps=.004,frame_stride=8,velocity_unit='A/ps',dt_ps=.0005,
                frames=25089,production_ps=100.352,thermal_preparation_ps=50.,
                native_first_step=8,native_last_step=200704,excluded_native_boundary_step=0,
                require_relaxed_reference=True,allow_z_buffer_changes=True,
                force_law=force_law,model_sha256=sha256(potential))


def refresh(case,force_law='eam'):
    """Refresh executable settings without rewriting immutable occupied inputs."""
    out=HERE/'evidence'/case
    m=json.loads((out/'metadata.json').read_text())
    m.update(configuration(force_law))
    m.update(profile_sha256=ORIGINAL_PROFILE_SHA256,selected_chart_sha256=sha256(PROFILE))
    with np.load(out/'sites.npz') as source:
        counts=np.bincount(source['species'],minlength=3)
        m.update(Pd_atoms=int(counts[1]),D_atoms=int(counts[2]),
                 vacancy_count=int(len(source['vacancy_site_id'])))
    m['temperature_kind']='requested target; observed kinetic temperatures come from actual velocities'
    (out/'metadata.json').write_text(json.dumps(m,indent=2)+'\n')
    (out/'in.block').write_text(deck(out,{'cell_A':np.asarray(m['cell_A'])},force_law=force_law))
    return m


def prepare(case,repeats,a,force_law='eam'):
    """Generate actual occupied coordinates, immutable identity and native deck."""
    loading,vacancy=cases()[case]
    out=HERE/'evidence'/case;out.mkdir(parents=True,exist_ok=True)
    if (out/'block.data').exists() or (out/'sites.npz').exists():
        raise FileExistsError('Occupied inputs are immutable; --refresh changes only the executable settings')
    s=sites(repeats,a,loading,seed=261128,vacancies=vacancy)
    write_data(out/'block.data',s)
    np.savez_compressed(out/'sites.npz',**s)
    counts=np.bincount(s['species'],minlength=3)
    metadata=dict(case=case,temperature_K=300.,loading=float(counts[2]/counts[1]),
                  Pd_atoms=int(counts[1]),D_atoms=int(counts[2]),
                  vacancy_count=int(len(s['vacancy_site_id'])),
                  temperature_kind='requested target; observed kinetic temperatures come from actual velocities',
                  requested_loading='depth-profile' if callable(loading) else loading,
                  cell_origin_A=[0.,0.,0.],cell_A=s['cell_A'].tolist(),repeats=list(repeats),
                  orientation=[[1,0,0],[0,1,0],[0,0,1]],pbc=[True,True,False],
                  guard_start_z_A=float(s['cell_A'][2,2]-150),lateral_guard_A=30.,
                  **configuration(force_law),profile_sha256=ORIGINAL_PROFILE_SHA256,
                  selected_chart_sha256=sha256(PROFILE),
                  adsorbate_sheet_D_m2=chart_record()['nads_m2'],adsorbate_sheet_included=False,
                  state_x_xt_v='retained separately in profile-source.json; x+xt are not two octahedral populations',
                  occupancy_seed=261128,atoms=int(len(s['id'])),frozen_atoms=0,
                  depth_A=float(s['cell_A'][2,2]),top_plane_A=0.,z_depth_unit='Angstrom')
    (out/'metadata.json').write_text(json.dumps(metadata,indent=2)+'\n')
    (out/'in.block').write_text(deck(out,s,force_law=force_law))
    return metadata


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case',choices=cases(),required=True)
    parser.add_argument('--repeats',type=int,nargs=3)
    parser.add_argument('--a',type=float)
    parser.add_argument('--force-law',choices=['eam','ace-d3'],default='eam')
    parser.add_argument('--refresh',action='store_true')
    args=parser.parse_args()
    if args.refresh:
        result=refresh(args.case,args.force_law)
    else:
        if args.repeats is None or args.a is None:parser.error('--repeats and --a are required to generate occupied inputs')
        result=prepare(args.case,args.repeats,args.a,args.force_law)
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
