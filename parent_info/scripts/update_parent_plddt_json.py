#!/usr/bin/env python3
import json, math, statistics as st
from pathlib import Path

def percl(vs, p):
    if not vs:
        return None
    vs_sorted=sorted(vs)
    i = min(len(vs_sorted)-1, max(0, int(round(p*(len(vs_sorted)-1)))))
    return vs_sorted[i]

def pack(vs):
    if not vs:
        return {}
    return {
      'n': len(vs),
      'mean': round(st.mean(vs), 4),
      'median': round(st.median(vs), 4),
      'min': round(min(vs), 4),
      'p10': round(percl(vs,0.10), 4),
      'p25': round(percl(vs,0.25), 4),
      'p75': round(percl(vs,0.75), 4),
      'p90': round(percl(vs,0.90), 4),
      'max': round(max(vs), 4),
    }

base = Path(__file__).resolve().parents[1]
json_path = base / 'parent_results.json'
pdb_path = base / 'outputs' / 'parent_ndh2_lactobacillus.pdb'

vals=[]; ca_vals=[]
with open(pdb_path) as f:
    for line in f:
        if not (line.startswith('ATOM') or line.startswith('HETATM')):
            continue
        try:
            b=float(line[60:66])
        except Exception:
            continue
        vals.append(b)
        if line[12:16].strip()=='CA' and line[17:20].strip()!='HOH':
            ca_vals.append(b)
vals=[v for v in vals if math.isfinite(v)]
ca_vals=[v for v in ca_vals if math.isfinite(v)]
pl = {'all_atoms': pack(vals), 'ca_residues': pack(ca_vals)}

with open(json_path) as f:
    data=json.load(f)

data['plddt'] = pl

with open(json_path,'w') as f:
    json.dump(data,f,indent=2)

print('Updated', json_path)
