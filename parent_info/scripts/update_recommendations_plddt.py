#!/usr/bin/env python3
import csv
import json
from pathlib import Path

REC_CSV = Path('filter_outputs/pipeline_results/analyze_passed_outputs/tier7_msa/recommendations_top_positions.csv')
PARENT_JSON = Path('parent_info/parent_results.json')

# Load parent pLDDT (CA residues)
with open(PARENT_JSON) as f:
    pj = json.load(f)
ca = (pj.get('plddt') or {}).get('ca_residues') or {}
mean = ca.get('mean')
median = ca.get('median')

# Read CSV
with open(REC_CSV, newline='') as f:
    r = csv.DictReader(f)
    rows = list(r)
    fieldnames = list(r.fieldnames or [])

# Ensure columns exist
for col in ('parent_plddt_mean_esm150','parent_plddt_median_esm150'):
    if col not in fieldnames:
        fieldnames.append(col)

# Update rows
for row in rows:
    row['parent_plddt_mean_esm150'] = mean
    row['parent_plddt_median_esm150'] = median

# Write back
with open(REC_CSV, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=fieldnames)
    w.writeheader()
    for row in rows:
        w.writerow(row)

print('UPDATED', REC_CSV)
print('Parent CA pLDDT mean/median:', mean, median)
