"""Positive control: can Vina re-dock a ubiquinone into 4G73 (yeast NDH-2) where the crystal says it binds?

Receptor is the crystal's own chain A (best case: side chains already in quinone-competent
conformations). Reference quinone = chain A UQ5 604 (the copy 3.3 A from the flavin; the other UQ5
copies sit 16-26 A away on the membrane-facing surface). Ligands: CoQ0 (head only) and CoQ2 (head +
2 isoprenes, so the tail disambiguates head orientation). Metric: symmetry-aware heavy-atom RMSD of
the 14 head atoms (ring, substituents, tail anchor C7) against the crystal, no superposition.
"""
import os, subprocess, sys, json
import numpy as np
from rdkit import Chem
from vina import Vina

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "results", "vina"); os.makedirs(OUT, exist_ok=True)
PDB = os.path.join(ROOT, "inputs", "4G73.pdb")
LIG = {"coq0": "COC1=C(OC)C(=O)C(C)=C(C)C1=O",
       "coq2": "COC1=C(OC)C(=O)C(C/C=C(\\C)CC/C=C(\\C)C)=C(C)C1=O"}
ISO = {"N1","C2","O2","N3","C4","O4","C4X","N5","C5X","C6","C7","C7M","C8","C8M","C9","C9A","N10","C10"}
HEAD_NAMES = ["C1","C1M","C2","O2","C3","O3","C3M","C4","O4","C4M","C5","O5","C6","C7"]
QUERY = Chem.MolFromSmarts("[#6]1(-[#6;H3])~[#6](~[#8])~[#6](~[#8]~[#6])~[#6](~[#8]~[#6])~[#6](~[#8])~[#6]~1-[#6]")

def xyz(l): return np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
lines = [l for l in open(PDB) if l.startswith(("ATOM", "HETATM"))]
A = [l for l in lines if l[21] == "A"]
prot = [l for l in A if l.startswith("ATOM")]
fad = [l for l in A if l[17:20] == "FAD"]
nai = [l for l in A if l[17:20] == "NAI"]
ref = {l[12:16].strip(): xyz(l) for l in A if l[17:20] == "UQ5" and l[22:26].strip() == "604"}
ref_head = np.array([ref[n] for n in HEAD_NAMES])
ring = np.array([xyz(l) for l in fad if l[12:16].strip() in ISO]); centre = ring.mean(0)

def sh(cmd): return subprocess.run(cmd, capture_output=True, text=True)

def receptor(tag, extra):
    pdb = f"{OUT}/rec_{tag}.pdb"; q = pdb.replace(".pdb", ".pdbqt")
    open(pdb, "w").write("".join(prot + fad + extra) + "END\n")
    sh(["obabel", pdb, "-O", q, "-xr"])
    assert os.path.getsize(q) > 0, f"receptor prep failed {tag}"
    return q

def ligand(name):
    sdf, q = f"{OUT}/{name}.sdf", f"{OUT}/{name}.pdbqt"
    sh(["obabel", f"-:{LIG[name]}", "-O", sdf, "--gen3d", "--best", "-h"])
    sh(["obabel", sdf, "-O", q])
    return sdf, q

def pose_heavy(pdbqt, n):
    """Heavy-atom coords of each pose, in input-file atom order."""
    poses, cur = [], {}
    for l in open(pdbqt):
        if l.startswith("MODEL"): cur = {}
        elif l.startswith(("ATOM", "HETATM")) and l[76:78].strip() not in ("H", "HD"):
            cur[int(l[6:11])] = xyz(l)
        elif l.startswith("ENDMDL"): poses.append(np.array([cur[k] for k in sorted(cur)]))
    return poses

def head_rmsd(sdf, heavy):
    mol = Chem.RemoveHs(Chem.MolFromMolFile(sdf, removeHs=False))
    best = 1e9
    for m in mol.GetSubstructMatches(QUERY, uniquify=False):
        d = heavy[list(m)] - ref_head
        best = min(best, float(np.sqrt((d ** 2).sum(1).mean())))
    return best

rows = []
for rtag, extra in (("fad_only", []), ("fad_nadh", nai)):
    rq = receptor(rtag, extra)
    for lname in LIG:
        sdf, lq = ligand(lname)
        for seed in (1, 2, 3):
            v = Vina(sf_name="vina", seed=seed, verbosity=0)
            v.set_receptor(rq); v.set_ligand_from_file(lq)
            v.compute_vina_maps(center=list(centre), box_size=[22.0] * 3)
            v.dock(exhaustiveness=32, n_poses=9)
            en = [float(e[0]) for e in v.energies(n_poses=9)]
            pf = f"{OUT}/pose_{rtag}_{lname}_s{seed}.pdbqt"; v.write_poses(pf, n_poses=9, overwrite=True)
            rm = [head_rmsd(sdf, h) for h in pose_heavy(pf, 9)]
            near = [i for i, r in enumerate(rm) if r < 2.0]
            rows.append(dict(receptor=rtag, ligand=lname, seed=seed, top1_energy=en[0], top1_rmsd=round(rm[0], 2),
                             best_rmsd=round(min(rm), 2), n_poses=len(rm),
                             first_native_rank=(near[0] + 1) if near else None,
                             native_energy=en[near[0]] if near else None))
            print(rows[-1], flush=True)
json.dump(rows, open(f"{OUT}/summary.json", "w"), indent=1)
