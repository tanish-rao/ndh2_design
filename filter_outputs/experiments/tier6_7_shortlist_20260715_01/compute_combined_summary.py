#!/usr/bin/env python3
import csv, json, math
from pathlib import Path

BASE = Path(__file__).resolve().parent
# Project root is two levels up from this experiment dir (i.e., .../ndh2_design)
PARENT_JSON = BASE.parents[2] / 'parent_info' / 'parent_results.json'
T6_CSV = BASE / 'tier6' / 'chunks' / 'chunk_0_scores.csv'
T7_CSV = BASE / 'tier7' / 'tier7_shortlist_scores.csv'
PLDDT_CSV = BASE / 'structures' / 'plddt_summary.csv'
OUT_CSV = BASE / 'tier6_7_combined_summary.csv'

# Load parent baselines and parent DFT + pLDDT
with open(PARENT_JSON) as f:
    pj = json.load(f)
parent_sid = pj.get('dft',{}).get('sequence_id') or 'parent'
parent_nadh = float(pj['docking']['nadh_kcal_mol'])
parent_dhna = float(pj['docking']['dhna_kcal_mol'])
parent_fad  = float(pj['docking']['fad_kcal_mol'])
parent_comb = parent_nadh + parent_dhna
parent_gap  = float(pj.get('dft',{}).get('gap_eV', 'nan'))
parent_homo = float(pj.get('dft',{}).get('homo_eV', 'nan'))
parent_lumo = float(pj.get('dft',{}).get('lumo_eV', 'nan'))
plddt_parent_mean = None
plddt_parent_median = None
try:
    ca = pj.get('plddt',{}).get('ca_residues', {})
    plddt_parent_mean = float(ca.get('mean')) if ca.get('mean') is not None else None
    plddt_parent_median = float(ca.get('median')) if ca.get('median') is not None else None
except Exception:
    pass

# Read Tier 6 scores
rows6 = {}
with open(T6_CSV, newline='') as f:
    r = csv.DictReader(f)
    for row in r:
        sid = row.get('sequence_id') or row.get('id') or row.get('seq_id')
        def fnum(k):
            try:
                return float(row.get(k, ''))
            except Exception:
                return float('nan')
        nadh = fnum('nadh_energy')
        dhna = fnum('dhna_energy')
        fad  = fnum('fad_energy')
        comb = (nadh + dhna) if (math.isfinite(nadh) and math.isfinite(dhna)) else float('nan')
        rows6[sid] = {
            'nadh_energy': nadh,
            'dhna_energy': dhna,
            'fad_energy': fad,
            'combined_energy': comb,
            'delta_nadh_vs_parent': (nadh - parent_nadh) if math.isfinite(nadh) else float('nan'),
            'delta_dhna_vs_parent': (dhna - parent_dhna) if math.isfinite(dhna) else float('nan'),
            'delta_fad_vs_parent':  (fad  - parent_fad)  if math.isfinite(fad)  else float('nan'),
            'delta_combined_vs_parent': (comb - parent_comb) if math.isfinite(comb) else float('nan'),
        }

# Read Tier 7 scores
rows7 = {}
with open(T7_CSV, newline='') as f:
    r = csv.DictReader(f)
    for row in r:
        sid = row.get('sequence_id') or row.get('id') or row.get('seq_id')
        def fnum(k):
            try:
                return float(row.get(k, ''))
            except Exception:
                return float('nan')
        rows7[sid] = {
            'homo_eV': fnum('homo_eV'),
            'lumo_eV': fnum('lumo_eV'),
            'gap_eV': fnum('gap_eV'),
        }

# Read variant pLDDT
plddt = {}
if PLDDT_CSV.exists():
    with open(PLDDT_CSV, newline='') as f:
        r = csv.DictReader(f)
        for row in r:
            sid = row.get('id')
            def fnumv(k):
                try:
                    return float(row.get(k, ''))
                except Exception:
                    return float('nan')
            plddt[sid] = {
                'plddt_mean': fnumv('plddt_mean'),
                'plddt_median': fnumv('plddt_median'),
            }

# Build combined rows
seq_ids = sorted(rows6.keys())
rows_out = []
# Parent row
rows_out.append({
    'sequence_id': parent_sid,
    'is_parent': True,
    'nadh_energy': parent_nadh,
    'dhna_energy': parent_dhna,
    'fad_energy': parent_fad,
    'combined_energy': parent_comb,
    'delta_nadh_vs_parent': 0.0,
    'delta_dhna_vs_parent': 0.0,
    'delta_fad_vs_parent': 0.0,
    'delta_combined_vs_parent': 0.0,
    'homo_eV': parent_homo,
    'lumo_eV': parent_lumo,
    'gap_eV': parent_gap,
    't7_pass': (parent_gap >= 2.0) if math.isfinite(parent_gap) else '',
    'plddt_mean': plddt_parent_mean if plddt_parent_mean is not None else '',
    'plddt_median': plddt_parent_median if plddt_parent_median is not None else '',
})

# Variant rows
for sid in seq_ids:
    r6 = rows6.get(sid, {})
    r7 = rows7.get(sid, {})
    rp = plddt.get(sid, {})
    gap = r7.get('gap_eV')
    rows_out.append({
        'sequence_id': sid,
        'is_parent': False,
        'nadh_energy': r6.get('nadh_energy'),
        'dhna_energy': r6.get('dhna_energy'),
        'fad_energy': r6.get('fad_energy'),
        'combined_energy': r6.get('combined_energy'),
        'delta_nadh_vs_parent': r6.get('delta_nadh_vs_parent'),
        'delta_dhna_vs_parent': r6.get('delta_dhna_vs_parent'),
        'delta_fad_vs_parent': r6.get('delta_fad_vs_parent'),
        'delta_combined_vs_parent': r6.get('delta_combined_vs_parent'),
        'homo_eV': r7.get('homo_eV'),
        'lumo_eV': r7.get('lumo_eV'),
        'gap_eV': gap,
        't7_pass': (gap >= 2.0) if (gap is not None and math.isfinite(gap)) else '',
        'plddt_mean': rp.get('plddt_mean', ''),
        'plddt_median': rp.get('plddt_median', ''),
    })

# Write output
with open(OUT_CSV, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=[
        'sequence_id','is_parent',
        'nadh_energy','dhna_energy','fad_energy','combined_energy',
        'delta_nadh_vs_parent','delta_dhna_vs_parent','delta_fad_vs_parent','delta_combined_vs_parent',
        'homo_eV','lumo_eV','gap_eV','t7_pass',
        'plddt_mean','plddt_median',
    ])
    w.writeheader()
    for r in rows_out:
        w.writerow(r)

print('WROTE', OUT_CSV)
