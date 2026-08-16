#!/usr/bin/env python3
import csv, json, math
from pathlib import Path

BASE = Path(__file__).resolve().parent
PARENT_JSON = BASE.parents[3] / 'parent_info' / 'parent_results.json'
T6_CSV = BASE / 'tier6' / 'chunks' / 'chunk_0_scores.csv'
OUT_CSV = BASE / 'tier6' / 'shortlist_vs_parent_deltas.csv'

# Load parent baselines
with open(PARENT_JSON) as f:
    pj = json.load(f)
parent_nadh = float(pj['docking']['nadh_kcal_mol'])
parent_dhna = float(pj['docking']['dhna_kcal_mol'])
parent_fad  = float(pj['docking']['fad_kcal_mol'])
parent_comb = parent_nadh + parent_dhna

# Read Tier 6 scores and compute deltas
rows_out = []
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
        d_nadh = nadh - parent_nadh if math.isfinite(nadh) else float('nan')
        d_dhna = dhna - parent_dhna if math.isfinite(dhna) else float('nan')
        d_fad  = fad  - parent_fad  if math.isfinite(fad)  else float('nan')
        d_comb = comb - parent_comb if math.isfinite(comb) else float('nan')
        rows_out.append({
            'sequence_id': sid,
            'nadh_energy': nadh,
            'dhna_energy': dhna,
            'fad_energy': fad,
            'combined_energy': comb,
            'delta_nadh_vs_parent': d_nadh,
            'delta_dhna_vs_parent': d_dhna,
            'delta_fad_vs_parent': d_fad,
            'delta_combined_vs_parent': d_comb,
        })

# Write output CSV
OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
with open(OUT_CSV, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=[
        'sequence_id','nadh_energy','dhna_energy','fad_energy','combined_energy',
        'delta_nadh_vs_parent','delta_dhna_vs_parent','delta_fad_vs_parent','delta_combined_vs_parent'
    ])
    w.writeheader()
    for r in rows_out:
        w.writerow(r)

print('WROTE', OUT_CSV)
