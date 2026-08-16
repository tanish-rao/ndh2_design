#!/usr/bin/env python3
from vina import Vina
import numpy as np
import os

OUT_DIR = os.path.join('pipeline_results','parent_analysis')
RECEPTOR_PDBQT = os.path.join(OUT_DIR, 'parent_ndh2_lactobacillus.pdbqt')
NADH_PDBQT = os.path.join(OUT_DIR, 'nadh.pdbqt')
DHNA_PDBQT = os.path.join(OUT_DIR, 'dhna.pdbqt')

# Compute search box from receptor heavy atoms (PDBQT columns align with PDB)
coords = []
with open(RECEPTOR_PDBQT) as f:
    for line in f:
        if line.startswith(('ATOM','HETATM')):
            try:
                x = float(line[30:38]); y = float(line[38:46]); z = float(line[46:54])
                coords.append([x,y,z])
            except Exception:
                pass
coords = np.array(coords)
center = coords.mean(axis=0)
size = coords.max(axis=0) - coords.min(axis=0) + 10.0

# Redock NADH
v = Vina(sf_name='vina', seed=42, verbosity=0)
try:
    import os as _os
    cpu = int(_os.environ.get('SLURM_CPUS_PER_TASK','8'))
    v.set_cpu(cpu)
except Exception:
    pass
v.set_receptor(RECEPTOR_PDBQT)
v.set_ligand_from_file(NADH_PDBQT)
v.compute_vina_maps(center=center.tolist(), box_size=size.tolist())
v.dock(exhaustiveness=32, n_poses=5)
energy_nadh = v.energies(n_poses=1)[0][0]
v.write_poses(os.path.join(OUT_DIR,'parent_nadh_out.pdbqt'), n_poses=1)
print(f'NADH energy: {energy_nadh:.2f}')

# Redock DHNA
v = Vina(sf_name='vina', seed=42, verbosity=0)
try:
    import os as _os
    cpu = int(_os.environ.get('SLURM_CPUS_PER_TASK','8'))
    v.set_cpu(cpu)
except Exception:
    pass
v.set_receptor(RECEPTOR_PDBQT)
v.set_ligand_from_file(DHNA_PDBQT)
v.compute_vina_maps(center=center.tolist(), box_size=size.tolist())
v.dock(exhaustiveness=32, n_poses=5)
energy_dhna = v.energies(n_poses=1)[0][0]
v.write_poses(os.path.join(OUT_DIR,'parent_dhna_out.pdbqt'), n_poses=1)
print(f'DHNA energy: {energy_dhna:.2f}')
