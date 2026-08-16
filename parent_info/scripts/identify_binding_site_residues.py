#!/usr/bin/env python3
import csv
import json
import math
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
PROJECT = BASE.parents[0]
PARENT_PDB_CANDIDATES = [
    BASE / 'outputs' / 'parent_ndh2_lactobacillus.pdb',
    PROJECT / 'pipeline_results' / 'parent_analysis' / 'parent_ndh2_lactobacillus.pdb',
    PROJECT / 'filter_outputs' / 'experiments' / 'tier6_7_shortlist_20260715_01' / 'structures' / 'parent_esm150.pdb',
]

POSE_CANDIDATES = {
    'NADH': [
        PROJECT / 'pipeline_results' / 'parent_analysis' / 'parent_nadh_out.pdbqt',
        PROJECT / 'pipeline_results' / 'parent_analysis' / 'parent_nadh_top.pdb',
        PROJECT / 'pipeline_results' / 'parent_analysis' / 'nadh.pdbqt',
        PROJECT / 'pipeline_results' / 'parent_analysis' / 'nadh.pdb',
    ],
    'DHNA': [
        PROJECT / 'pipeline_results' / 'parent_analysis' / 'parent_dhna_out.pdbqt',
        PROJECT / 'pipeline_results' / 'parent_analysis' / 'parent_dhna_top.pdb',
        PROJECT / 'pipeline_results' / 'parent_analysis' / 'dhna.pdbqt',
        PROJECT / 'pipeline_results' / 'parent_analysis' / 'dhna.pdb',
    ],
    'FAD': [
        PROJECT / 'pipeline_results' / 'parent_analysis' / 'parent_fad_out.pdbqt',
    ],
}

OUT_DIR = BASE / 'binding_sites'
OUT_DIR.mkdir(parents=True, exist_ok=True)
JSON_OUT = OUT_DIR / 'parent_binding_site_residues.json'

CUTOFF = 5.0  # Angstroms


def parse_pdb_atoms(pdb_path):
    atoms = []
    with open(pdb_path) as f:
        for line in f:
            if not (line.startswith('ATOM') or line.startswith('HETATM')):
                continue
            try:
                name = line[12:16].strip()
                if name.startswith('H'):
                    # skip hydrogens for distance/contact reporting
                    continue
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                resname = line[17:20].strip()
                chain = line[21].strip() or 'A'
                resseq = line[22:26].strip()
                icode = line[26].strip()
            except Exception:
                continue
            atoms.append({
                'name': name,
                'x': x, 'y': y, 'z': z,
                'resname': resname,
                'chain': chain,
                'resseq': resseq,
                'icode': icode,
            })
    return atoms


def group_atoms_by_residue(atoms):
    by_res = {}
    for a in atoms:
        key = (a['chain'], a['resseq'], a['icode'], a['resname'])
        by_res.setdefault(key, []).append(a)
    return by_res


def parse_ligand_pose(pose_path):
    # Accept PDB or PDBQT; treat lines like PDB
    return [a for a in parse_pdb_atoms(pose_path)]


def min_dist2_between(res_atoms, lig_atoms):
    md2 = float('inf')
    cnt = 0
    for ra in res_atoms:
        rx, ry, rz = ra['x'], ra['y'], ra['z']
        for la in lig_atoms:
            lx, ly, lz = la['x'], la['y'], la['z']
            dx = rx - lx; dy = ry - ly; dz = rz - lz
            d2 = dx*dx + dy*dy + dz*dz
            if d2 < md2:
                md2 = d2
            if d2 <= CUTOFF*CUTOFF:
                cnt += 1
    return md2, cnt


def main():
    # Choose receptor PDB
    receptor_pdb = None
    for cand in PARENT_PDB_CANDIDATES:
        if cand.exists():
            receptor_pdb = cand
            break
    if receptor_pdb is None:
        raise SystemExit('ERROR: Could not find parent receptor PDB in expected locations.')

    prot_atoms = parse_pdb_atoms(receptor_pdb)
    by_res = group_atoms_by_residue(prot_atoms)

    results = {}
    for lig_name, cand_list in POSE_CANDIDATES.items():
        pose_path = next((p for p in cand_list if p.exists()), None)
        if pose_path is None:
            # Gracefully skip missing ligands
            results[lig_name] = {
                'receptor_pdb': str(receptor_pdb),
                'pose_file': 'NOT_FOUND',
                'residues': [],
                'note': 'pose file not found',
            }
            continue
        lig_atoms = parse_ligand_pose(pose_path)
        rows = []
        for (chain, resseq, icode, resname), res_atoms in by_res.items():
            md2, contacts = min_dist2_between(res_atoms, lig_atoms)
            md = math.sqrt(md2) if math.isfinite(md2) else float('inf')
            if md <= CUTOFF:
                rows.append({
                    'chain': chain,
                    'resseq': resseq,
                    'icode': icode,
                    'resname': resname,
                    'min_distance_A': round(md, 3),
                    'contact_atom_pairs': contacts,
                })
        # Sort by distance then by contact count desc
        rows.sort(key=lambda r: (r['min_distance_A'], -r['contact_atom_pairs']))
        results[lig_name] = {
            'receptor_pdb': str(receptor_pdb),
            'pose_file': str(pose_path),
            'cutoff_A': CUTOFF,
            'residues': rows,
        }

    with open(JSON_OUT, 'w') as f:
        json.dump(results, f, indent=2)

    # Also emit simple CSV per ligand for quick viewing
    for lig_name, data in results.items():
        csv_path = OUT_DIR / f'{lig_name.lower()}_site_residues.csv'
        with open(csv_path, 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=['resname','chain','resseq','icode','min_distance_A','contact_atom_pairs'])
            w.writeheader()
            for r in data.get('residues', []):
                w.writerow(r)

    print('WROTE', JSON_OUT)
    for lig_name in POSE_CANDIDATES:
        p = OUT_DIR / f'{lig_name.lower()}_site_residues.csv'
        if p.exists():
            print('WROTE', p)

if __name__ == '__main__':
    main()
