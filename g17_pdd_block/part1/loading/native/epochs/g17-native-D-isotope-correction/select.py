"""One native EAM decision witness: equation of state, elastic/optical and local BO.

The small periodic cells are force-law/volume witnesses, never the delivered
block spectrum. Actual velocity spectra come from run_block.py products.
"""
from __future__ import annotations
import json
import time
from pathlib import Path
import numpy as np
from model import (HERE, POTENTIAL, MASS, EV_A2_AMU_TO_FS2, engine, sites,
                   gather, scatter, relax, record, sha256)

ROOT = HERE.parents[1]


def phonons(lmp, xyz, species, a, qfrac):
    q = np.asarray(qfrac) * 2*np.pi/a
    phase = np.exp(1j * (xyz @ q))
    n = np.array([np.count_nonzero(species == s) for s in (1, 2)])
    matrix = np.zeros((6, 6), complex)
    delta = 1e-3
    for sb in range(2):
        selected = species == sb+1
        for cart in range(3):
            response = np.zeros_like(xyz, dtype=complex)
            for f, factor in ((np.cos(xyz@q), 1.), (np.sin(xyz@q), 1j)):
                disp = np.zeros_like(xyz)
                disp[selected, cart] = delta*f[selected]
                scatter(lmp, 'x', xyz+disp); lmp.command('run 0')
                plus = gather(lmp, 'f')
                scatter(lmp, 'x', xyz-disp); lmp.command('run 0')
                response += factor*(plus-gather(lmp, 'f'))/(2*delta)
            for sa in range(2):
                sel = species == sa+1
                matrix[3*sa:3*sa+3,3*sb+cart] = -(response[sel]*phase[sel,None].conj()).sum(axis=0) / np.sqrt(n[sa]*n[sb]*MASS[sa]*MASS[sb])
    scatter(lmp, 'x', xyz); lmp.command('run 0')
    defect = float(np.max(np.abs(matrix-matrix.conj().T)))
    eig, vec = np.linalg.eigh((matrix+matrix.conj().T)/2)
    omega_fs = np.sign(eig)*np.sqrt(np.abs(eig)*EV_A2_AMU_TO_FS2)
    return dict(q_fraction=np.asarray(qfrac), omega_fs=omega_fs,
                energy_meV=1000*0.6582119569*omega_fs, eigenvectors=vec,
                dynamical_eV_A2_u=matrix, hermitian_defect=defect)


def local_records():
    """Evaluate saved exact fixed BO cuts; absolute energy zeros never mixed."""
    pair = ROOT/'g10_quantum_site/pdd-nearest-pair'
    zero = json.loads((pair/'references/Pd_zero.json').read_text())
    xyz = np.asarray(zero['positions_A'])
    geometry = zero['profile']['geometry']
    species = np.array([1 if z == 46 else 2 for z in geometry['atomic_numbers']])
    cell = np.asarray(geometry['cell_A'])
    # General primitive cell is transformed faithfully to restricted triclinic.
    from ase.calculators.lammps.coordinatetransform import Prism
    prism = Prism(cell)
    restricted = prism.lammps_tilt
    def evaluate(pos, kind, source):
        # Prism transformation retains every periodic image and original index.
        transformed = prism.vector_to_lammps(pos, wrap=True)
        lmp = triclinic_engine(transformed, species, restricted)
        out = record(lmp, species, np.arange(len(species)))
        forces = prism.vector_to_ase(out['force_eV_A'])
        e = float(out['energy_eV']); lmp.close()
        np.savez_compressed(HERE/'evidence'/f'bo-{kind}.npz', **out,
                            original_xyz_A=pos, original_cell_A=cell,
                            original_force_eV_A=forces, source=np.array(source))
        return e, forces
    e0, f0 = evaluate(xyz, 'bulk-zero', str((pair/'references/Pd_zero.json').relative_to(ROOT)))
    rows=[]
    for disp in (.12,.24,.36,.48,.80):
        axis=np.array([1,1,0])/np.sqrt(2)
        values={}; reference={}
        for role in ('A','B','AB'):
            p=xyz.copy()
            if 'A' in role: p[25]+=disp*axis
            if 'B' in role: p[63]-=disp*axis
            e,f=evaluate(p,f'bulk-{role}-{disp:.2f}', 'matched-frozen-cut')
            values[role]=(e-e0,f)
        # Reference one-B is symmetry-derived as in original G10 readout.
        r=json.loads((pair/'pair-wells.json').read_text())
        rows.append(dict(displacement_A=disp, separation_A=float(np.linalg.norm(xyz[63]-xyz[25])-2*disp),
                         total_eV=values['AB'][0], connected_eV=values['AB'][0]-values['A'][0]-values['B'][0],
                         axial_force_A_eV_A=float(values['AB'][1][25]@axis)))
    return rows


def triclinic_engine(xyz, species, cell):
    from lammps import lammps
    import ctypes
    lmp=lammps(cmdargs=['-screen','none','-log','none'])
    lx,ly,lz=cell.diagonal(); xy,xz,yz=cell[1,0],cell[2,0],cell[2,1]
    lmp.commands_string(f'''units metal
atom_style atomic
boundary p p p
atom_modify map array sort 0 0.0
box tilt large
region b prism 0 {lx} 0 {ly} 0 {lz} {xy} {xz} {yz} units box
create_box 2 b
pair_style eam/alloy
pair_coeff * * {POTENTIAL} Pd H
mass 1 {MASS[0]:.14g}
mass 2 {MASS[1]:.14g}
neighbor 1.0 bin
''')
    lmp.create_atoms(len(species), np.arange(1,len(species)+1,dtype=np.int32),
                     np.asarray(species,dtype=np.int32),np.asarray(xyz,float).ravel())
    lmp.command('run 0'); return lmp


def main():
    (HERE/'evidence').mkdir(exist_ok=True)
    chart=json.loads((ROOT/'g4_beam/merit/profiles.json').read_text())
    r=next(r for r in chart['records'] if r['case']['condition']=='PdD' and r['case']['E_cm_keV']==2.5)
    layer=next(l for l in r['layers'] if l[0]<=129e-9<l[1])
    cases={'x0':0.,'near':r['end']['DM5'],'deep':layer[3]/layer[6], 'x063':.63,'x1':1.}
    result={'model_sha256':sha256(POTENTIAL),'engine_version':None,'bulk':{},'choice':'Zhou-2008',
            'ACE_scope':'Native PACE unavailable in pinned engine. Published PBE ACE has zero-pressure stoichiometric instability; do not stabilize by undocumented pressure.'}
    for name,x in cases.items():
        s=sites((4,4,4),3.89+.20*x,x)
        lmp=engine(s['site_xyz'],s['species'],s['cell_A'])
        result['engine_version']=lmp.version()
        relax(lmp,cell=True)
        t=time.perf_counter()
        average = HERE/'evidence'/f'bulk-{name}-thermo.dat'
        lmp.commands_string(f'''velocity all create 300 172901 mom yes rot no dist gaussian
timestep 0.0005
fix equil all npt temp 300 300 0.05 iso 0 0 0.5
variable avol equal vol
variable atemp equal temp
variable apress equal press
fix average all ave/time 10 100 1000 v_avol v_atemp v_apress file {average}
thermo 1000
thermo_style custom step temp pe press vol
run 20000
unfix equil
unfix average
''')
        elapsed=time.perf_counter()-t
        means = np.loadtxt(average)
        means = means[len(means)//2:]
        a = float(np.mean(np.cbrt(means[:,1]))/4)
        xyz=gather(lmp,'x')
        thermal=record(lmp,s['species'],s['site_id']);thermal['site_xyz_A']=s['site_xyz']
        np.savez_compressed(HERE/'evidence'/f'bulk-{name}-thermal.npz',**thermal)
        # Separate static zero-pressure tangent from finite-temperature geometry.
        # A short barostat excursion is not an equilibrium lattice parameter.
        lmp.close()
        s_static=sites((4,4,4),3.89+.20*x,x)
        lmp=engine(s_static['site_xyz'],s_static['species'],s_static['cell_A'])
        relax(lmp,cell=True)
        lo,hi,*_=lmp.extract_box(); a_static=float((np.asarray(hi)-lo).mean()/4)
        entry={'requested_loading':x,'loading':float(np.count_nonzero(s['species']==2)/np.count_nonzero(s['species']==1)),
               'a_300K_A':a,'a_static_A':a_static,'mean_T_K':float(means[:,2].mean()),
               'mean_pressure_GPa':float(means[:,3].mean()*1e-4),
               'a_block_means_A':(np.cbrt(means[:,1])/4).tolist(),
               'bulk_thermal_wall_s':elapsed,'atoms':len(xyz),'ps':10.0}
        if name=='x1':
            ref=gather(lmp,'x')
            for label,q in [('Gamma',(0,0,0)),('q001',(0,0,.25))]:
                modes=phonons(lmp,ref,s['species'],a_static,q)
                np.savez_compressed(HERE/'evidence'/f'modes-{label}.npz',**modes,
                                    xyz_A=ref,species=s['species'],cell_A=np.diag([4*a_static]*3),model_sha256=np.array(result['model_sha256']))
                entry[label+'_meV']=modes['energy_meV'].tolist()
            e0=lmp.get_thermo('pe'); n=len(ref)
            elastic={}
            for strain,label in [((1,0,0),'C11'),((0,1,0),'C12'),((0,0,1),'C44')]:
                # Elastic constants by stress derivative from static matched cells.
                stresses=[]
                for sign in (-1,1):
                    h=sign*1e-4
                    if label=='C44':
                        lmp.command('change_box all triclinic')
                        lmp.command(f'change_box all xy final {h*4*a_static} remap units box')
                        lmp.command('run 0');stresses.append(lmp.get_thermo('pxy'))
                        lmp.command('change_box all xy final 0 remap units box')
                    else:
                        lmp.command(f'change_box all x scale {1+h} remap units box')
                        lmp.command('run 0');stresses.append(lmp.get_thermo('pxx' if label=='C11' else 'pyy'))
                        lmp.command(f'change_box all x scale {1/(1+h)} remap units box')
                elastic[label+'_GPa']=float(-(stresses[1]-stresses[0])/(2e-4)*1e-4)
            entry['elastic']=elastic
        result['bulk'][name]=entry
        lmp.close()
        print(name,entry,flush=True)
    result['pair_cuts']=local_records()
    (HERE/'evidence/selection.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':
    main()
