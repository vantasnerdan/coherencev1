"""Native i-PI PIMD on the same fully mobile Pd-D LAMMPS target.

One MPI force client cycles over all ring-polymer beads, avoiding one resident
LAMMPS target per bead. Bead coordinates are equilibrium samples, not physical
phonon trajectories. Exact isotope masses survive the ASE input bridge.
"""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import uuid
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read as ase_read, write as ase_write
from model import HERE, MASS, sha256, require_native_isotopes
from trajectory import frames as native_frames


def prepare(data,out,beads=8,steps=20000,dt_fs=.5,free_surface=True,force_law='eam',coordinate_stride=500,gpu=False,force_trace=False):
    """Preserve the native force cell and record its exact centering transform."""
    from model import forcefield
    style,potential=forcefield(force_law)
    if gpu and force_law=='ace-d3':style+=' chunksize 1024'
    data=Path(data).resolve();out=Path(out).resolve()
    if (out/'ipi.log').exists() or (out/'quantum-run.json').exists():
        raise FileExistsError('Preserve an actual quantum/witness lineage; use a fresh output directory')
    out.mkdir(parents=True,exist_ok=True)
    atoms=ase_read(data,format='lammps-data',atom_style='atomic',Z_of_type={1:46,2:1},sort_by_id=True)
    if set(atoms.numbers)-{1,46}: raise ValueError('Quantum target is not Pd-D')
    source_isotopes=require_native_isotopes(data,D_present=bool(np.any(atoms.numbers==1)))
    atoms.set_masses(np.where(atoms.numbers==46,MASS[0],MASS[1]))
    bounds={}
    with data.open() as f:
        for line in f:
            fields=line.split()
            if len(fields)>=4 and fields[2:4] in (['xlo','xhi'],['ylo','yhi'],['zlo','zhi']):
                bounds[fields[2][0]]=list(map(float,fields[:2]))
            if line.strip().startswith('Atoms'): break
    if len(bounds)!=3: raise ValueError('Native orthogonal bounds not recovered')
    center=np.array([np.mean(bounds[k]) for k in 'xyz'])
    atoms.positions-=center
    registry=data.parent/'sites.npz'
    if registry.exists():
        with np.load(registry,allow_pickle=False) as s:
            if len(s['id'])!=len(atoms) or not np.array_equal(s['id'],np.arange(1,len(atoms)+1)):
                raise ValueError('Native/i-PI consecutive-ID registry mismatch')
            np.savez_compressed(out/'native-id-map.npz',native_id=s['id'],
                                ipi_index=s['id']-1,original_site_id=s['site_id'],
                                species=s['species'])
    atoms.set_pbc([True,True,not free_surface])
    ase_write(out/'initial.extxyz',atoms,format='extxyz')
    address='g17-'+out.name[:25]+'-'+uuid.uuid4().hex[:12]
    mass_sample=[int(np.flatnonzero(atoms.numbers==number)[0])+1 for number in (46,1) if np.any(atoms.numbers==number)]
    # Native i-PI socket specifies all forces. No second nve/nvt integrator is
    # installed in the client and no substrate atom is frozen.
    client=f'''units metal
atom_style atomic
boundary p p {'f' if free_surface else 'p'}
atom_modify map array sort 0 0.0
read_data {os.path.relpath(data,out)}
pair_style {style}
pair_coeff * * {os.path.relpath(potential,out)} Pd H
mass 1 {MASS[0]:.14g}
mass 2 {MASS[1]:.14g}
group isotope_witness id {' '.join(map(str,mass_sample))}
write_dump isotope_witness custom actual-client-masses.bin id type mass modify sort id
neighbor 1.0 bin
neigh_modify delay 0 every 1 check {'no' if gpu else 'yes'}
thermo 1000
thermo_style custom step atoms pe
fix quantum all ipi {address} 32345 unix
run 100000000
'''
    (out/'in.client').write_text(client)
    spread_property=',r_gyration(H){angstrom}' if np.any(atoms.numbers==1) else ''
    property_stride=1 if steps<20 else 20
    force_output=('    <trajectory stride="1" filename="force_positions" format="ase" cell_units="ase">positions{ase}</trajectory>\n'
                  '    <trajectory stride="1" filename="force_trace" format="ase" cell_units="ase">forces{ase}</trajectory>') if force_trace else ''
    xml=f'''<simulation verbosity="medium">
  <output prefix="pimd">
    <properties stride="{property_stride}" filename="out">[step,time{{picosecond}},temperature{{kelvin}},potential{{electronvolt}},kinetic_cv{{electronvolt}},pressure_cv{{bar}},stress_cv{{bar}}{spread_property}]</properties>
    <trajectory stride="{coordinate_stride}" filename="beads" format="xyz">positions{{angstrom}}</trajectory>
    <trajectory stride="{coordinate_stride}" filename="centroid" format="xyz">x_centroid{{angstrom}}</trajectory>
{force_output}
    <checkpoint stride="2000"/>
  </output>
  <total_steps>{steps}</total_steps>
  <prng><seed>261131</seed></prng>
  <ffsocket name="pd-d" mode="unix"><address>{address}</address><latency>0.001</latency></ffsocket>
  <system>
    <initialize nbeads="{beads}">
      <file mode="ase">initial.extxyz</file>
      <velocities mode="thermal" units="kelvin">300</velocities>
    </initialize>
    <forces><force forcefield="pd-d"/></forces>
    <motion mode="dynamics"><dynamics mode="nvt">
      <timestep units="femtosecond">{dt_fs}</timestep>
      <thermostat mode="pile_g"><tau units="femtosecond">100</tau></thermostat>
    </dynamics></motion>
    <ensemble><temperature units="kelvin">300</temperature></ensemble>
  </system>
</simulation>
'''
    (out/'input.xml').write_text(xml)
    m=dict(beads=beads,steps=steps,dt_fs=dt_fs,target_temperature_K=300.,atoms=len(atoms),
           original_native_data=data.name,source_data_sha256=sha256(data),
           isotope_mass_u={'Pd':float(MASS[0]),'D':float(MASS[1])},ipi_chemical_label_D='H',
           native_source_isotopes=source_isotopes,native_client_mass_witness='actual-client-masses.bin',
           original_to_ipi_translation_A=(-center).tolist(),
           ipi_to_original_translation_A=center.tolist(),cell_A=atoms.cell.array.tolist(),
           pbc=[True,True,not free_surface],all_atoms_mobile=True,
           force_law=force_law,model_sha256=sha256(potential),
           velocity_interpretation='No fictitious bead velocity is a physical phonon trajectory',
           ensemble='canonical PIMD at the supplied classical-relaxed lateral cell; no applied pressure or zero-quantum-stress assumption',
           quantum_stress=dict(property='stress_cv{bar}',components=['xx','yy','zz','xy','xz','yz'],
                               volume='entire native cell including vacuum; not a solid-volume correction'),
           software={'i-PI':'3.3.1','LAMMPS':'22Jul2025 Update6','ACE':'2025.12.4p1'},
           coordinate_stride_steps=coordinate_stride,coordinate_frame_dt_ps=coordinate_stride*dt_fs/1000,
           native_trajectory_format='i-PI xyz, coordinates Angstrom; each bead file is a complete identical-ID atom order')
    m.update(gpu=gpu,force_trace=force_trace,
             force_trace_meaning='ASE eV/Angstrom interatomic forces, not spring forces or fictitious bead velocities',
             native_gpu_arguments=['-k','on','g','1','-sf','kk','-pk','kokkos','neigh','half','newton','on'] if gpu else [])
    (out/'quantum-input.json').write_text(json.dumps(m,indent=2)+'\n')
    return address,m


def checkpoint_contract(path):
    """Read actual consumed masses/count/step from the native i-PI checkpoint."""
    from ipi.utils.units import Constants
    root=ET.parse(path).getroot()
    beads=root.find('.//beads')
    mass=np.fromstring(beads.find('m').text.replace('[','').replace(']','').replace(',',' '),sep=' ')/Constants.amu
    labels=[s.strip() for s in beads.find('names').text.replace('[','').replace(']','').replace('\n','').split(',') if s.strip()]
    if set(labels)-{'Pd','H'}:raise ValueError('Unknown isotope label in PIMD checkpoint')
    wanted=np.array([MASS[0] if s=='Pd' else MASS[1] for s in labels])
    if len(mass)!=int(beads.attrib['natoms']) or not np.allclose(mass,wanted,rtol=1e-8,atol=1e-8):
        raise ValueError('Native PIMD checkpoint did not retain Pd/D isotope masses')
    return dict(completed_native_step=int(root.find('step').text),
                checkpoint_atoms=len(mass),checkpoint_beads=int(beads.attrib['nbeads']),
                observed_mass_u_by_label={s:float(mass[labels.index(s)]) for s in sorted(set(labels))},
                checkpoint_sha256=sha256(path))


def run(out,address,lmp,mpiexec=None,ranks=1,wall_seconds=6900):
    """Supervise this finite native server/client pair, retaining both logs."""
    out=Path(out).resolve()
    setup=json.loads((out/'quantum-input.json').read_text())
    if setup.get('gpu') and (mpiexec or ranks!=1):raise ValueError('GPU i-PI uses one nompi force client')
    deadline=time.monotonic()+wall_seconds
    # Remove only this invocation's native-loader overrides, never operator
    # environment files or another engine installation.
    child_env=dict(os.environ)
    if not setup.get('gpu'):child_env.pop('LD_LIBRARY_PATH',None);child_env.pop('PYTHONPATH',None)
    child_env['OMP_NUM_THREADS']='1';child_env['OPENBLAS_NUM_THREADS']='1'
    with (out/'ipi.log').open('w') as slog,(out/'client.log').open('w') as clog:
        server=subprocess.Popen([sys.executable,str(Path(sys.executable).with_name('i-pi')),str(out/'input.xml')],cwd=out,stdout=slog,stderr=subprocess.STDOUT,env=child_env)
        client=None
        try:
            socket_deadline=min(deadline,time.monotonic()+1500)
            while not Path('/tmp/ipi_'+address).exists():
                if server.poll() is not None: raise RuntimeError('i-PI server failed before socket creation; see ipi.log')
                if time.monotonic()>socket_deadline: raise TimeoutError('i-PI did not create its socket')
                time.sleep(.05)
            command=([mpiexec,'-launcher','fork','-n',str(ranks)] if mpiexec else [])+[lmp]+setup.get('native_gpu_arguments',[])+['-in',str(out/'in.client'),'-screen','none','-log',str(out/'lammps.log')]
            client=subprocess.Popen(command,cwd=out,stdout=clog,stderr=subprocess.STDOUT,env=child_env)
            code=server.wait(timeout=max(.1,deadline-time.monotonic()))
            client_code=client.wait(timeout=30)
            if code: raise RuntimeError('Native i-PI integration failed; see ipi.log')
            # LAMMPS fix ipi deliberately raises an EXIT message when the
            # successful finite server completes; accept only that exact exit.
            if client_code and 'Got EXIT message from i-PI. Now leaving!' not in (out/'lammps.log').read_text():
                raise RuntimeError('LAMMPS force client failed independently of normal i-PI EXIT')
            props=np.loadtxt(out/'pimd.out')
            if props.ndim==1: props=props[None,:]
            quantum_metadata=json.loads((out/'quantum-input.json').read_text())
            requested=quantum_metadata['steps']
            stride=1 if requested<20 else 20
            if props[-1,0]<requested-stride: raise RuntimeError('Native server ended before requested trajectory')
            result=dict(completed=True,last_saved_step=int(props[-1,0]),server_exit=code,client_exit=client_code,
                        interpretation=('Actual finite P1 socket/integrator witness, not quantum equilibrium' if quantum_metadata['beads']==1 else 'Actual finite PIMD trajectory; equilibrium requires the reported trajectory diagnostics'))
            witness=next(native_frames(out/'actual-client-masses.bin'))
            actual={int(row[1]):float(row[2]) for row in witness['data']}
            required=quantum_metadata['native_source_isotopes']['populated_types']
            if sorted(actual)!=required or any(not np.isclose(actual[t],MASS[t-1],rtol=0,atol=1e-10) for t in required):
                raise RuntimeError('Native force-client isotope witness differs from the physical i-PI nuclei')
            result['actual_native_client_masses_amu']=actual
            result.update(checkpoint_contract(out/'RESTART'))
            if result['completed_native_step']!=requested:
                raise RuntimeError('Native PIMD checkpoint step differs from requested endpoint')
            (out/'quantum-run.json').write_text(json.dumps(result,indent=2)+'\n')
            return result
        finally:
            # Only children launched in this invocation are managed here.
            if server.poll() is None: server.terminate();server.wait(timeout=30)
            if client is not None and client.poll() is None: client.terminate();client.wait(timeout=30)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--beads',type=int,default=8);p.add_argument('--steps',type=int,default=20000)
    p.add_argument('--dt-fs',type=float,default=.5);p.add_argument('--periodic',action='store_true')
    p.add_argument('--coordinate-stride',type=int,default=500)
    p.add_argument('--lmp');p.add_argument('--mpiexec');p.add_argument('--ranks',type=int,default=1)
    p.add_argument('--force-law',choices=['eam','ace-d3'],default='eam')
    p.add_argument('--gpu',action='store_true');p.add_argument('--force-trace',action='store_true')
    p.add_argument('--wall-seconds',type=float,default=6900)
    a=p.parse_args()
    address,m=prepare(a.data,a.out,a.beads,a.steps,a.dt_fs,not a.periodic,a.force_law,a.coordinate_stride,a.gpu,a.force_trace)
    print(json.dumps(m,indent=2),flush=True)
    if a.lmp: print(json.dumps(run(a.out,address,a.lmp,a.mpiexec,a.ranks,a.wall_seconds),indent=2))


if __name__=='__main__': main()
