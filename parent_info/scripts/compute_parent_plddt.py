#!/usr/bin/env python3
import math
from pathlib import Path
import statistics as st

p = Path(__file__).resolve().parents[1] / 'outputs' / 'parent_ndh2_lactobacillus.pdb'
vals=[]; ca_vals=[]
with open(p) as f:
    for line in f:
        if not (line.startswith('ATOM') or line.startswith('HETATM')):
            continue
        try:
            b = float(line[60:66])
        except Exception:
            continue
        vals.append(b)
        if line[12:16].strip()=='CA' and line[17:20].strip()!='HOH':
            ca_vals.append(b)
vals=[v for v in vals if math.isfinite(v)]
ca_vals=[v for v in ca_vals if math.isfinite(v)]
mean = st.mean(vals) if vals else float('nan')
med = st.median(vals) if vals else float('nan')
mn = min(vals) if vals else float('nan')
mx = max(vals) if vals else float('nan')
print('Parent pLDDT (all atoms): mean={:.2f}, median={:.2f}, min={:.2f}, max={:.2f}'.format(mean,med,mn,mx))
if ca_vals:
    print('Parent pLDDT (CA residues): mean={:.2f}, median={:.2f}, n={}'.format(st.mean(ca_vals), st.median(ca_vals), len(ca_vals)))
else:
    print('No CA values found')
