#!/bin/bash
#SBATCH --job-name=parent_fad_docking
#SBATCH --output=logs/parent_fad_docking_%j.out
#SBATCH --error=logs/parent_fad_docking_%j.err
#SBATCH --time=01:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --partition=expansion
#SBATCH --account=shapirolab

set -eo pipefail
source /resnick/groups/shapirolab/trao2/miniconda3/bin/activate docking
cd /resnick/groups/shapirolab/trao2/ndh2_design
OUT="pipeline_results/parent_analysis"
REC_PDB="parent_info/outputs/parent_ndh2_lactobacillus.pdb"
REC_PDBQT="$OUT/parent_ndh2_lactobacillus.pdbqt"
FAD_SMILES="CC1=CC2=C(C=C1C)N(C3=NC(=O)NC(=O)C3=N2)C[C@@H]([C@@H]([C@@H](COP(=O)(O)OP(=O)(O)OC[C@@H]4[C@H]([C@H]([C@@H](O4)N5C=NC6=C(N=CN=C65)N)O)O)O)O)O"

mkdir -p "$OUT"
# Prepare receptor
obabel "$REC_PDB" -O "$REC_PDBQT" -xr
# Prepare FAD
obabel -:"$FAD_SMILES" -O "$OUT/fad.pdb" --gen3d
obabel "$OUT/fad.pdb" -O "$OUT/fad.pdbqt" -xh

python - <<'PY'
from vina import Vina
import numpy as np, os
out = os.path.join('pipeline_results','parent_analysis')
receptor = os.path.join(out,'parent_ndh2_lactobacillus.pdbqt')
lig = os.path.join(out,'fad.pdbqt')
# Compute box from receptor atoms
coords=[]
with open(receptor) as f:
    for line in f:
        if line.startswith(('ATOM','HETATM')):
            try:
                x=float(line[30:38]); y=float(line[38:46]); z=float(line[46:54])
                coords.append([x,y,z])
            except:
                pass
import numpy as np
coords=np.array(coords)
center=coords.mean(axis=0)
size=coords.max(axis=0)-coords.min(axis=0)+10
v = Vina(sf_name='vina', seed=42, verbosity=0)
try:
    import os
    cpu = int(os.environ.get('SLURM_CPUS_PER_TASK','8'))
    v.set_cpu(cpu)
except Exception:
    pass
v.set_receptor(receptor)
v.set_ligand_from_file(lig)
v.compute_vina_maps(center=center.tolist(), box_size=size.tolist())
v.dock(exhaustiveness=32, n_poses=5)
energy = v.energies(n_poses=1)[0][0]
v.write_poses(os.path.join(out,'parent_fad_out.pdbqt'), n_poses=1)
with open(os.path.join(out,'fad_energy.txt'),'w') as fh:
    fh.write(f"{energy:.2f}\n")
print('FAD binding energy:', energy)
PY
