#!/usr/bin/env python3
import csv
from pathlib import Path
import math

STRUCT_DIR = Path('structures')
OUT_CSV = Path('structures/plddt_summary.csv')

OUT_CSV.parent.mkdir(parents=True, exist_ok=True)

rows = []
for pdb in sorted(STRUCT_DIR.glob('*.pdb')):
    resid_to_b = {}
    with open(pdb) as f:
        for line in f:
            if not (line.startswith('ATOM') or line.startswith('HETATM')):
                continue
            # residue key by chain+resid+icode
            chain = line[21:22]
            resseq = line[22:26]
            icode = line[26:27]
            atom = line[12:16].strip()
            key = (chain, resseq, icode)
            try:
                b = float(line[60:66])
            except Exception:
                continue
            # Prefer CA to represent residue; else take max across atoms
            if key not in resid_to_b:
                resid_to_b[key] = (b, atom)
            else:
                old_b, old_atom = resid_to_b[key]
                if old_atom != 'CA' and atom == 'CA':
                    resid_to_b[key] = (b, atom)
                elif old_atom != 'CA' and atom != 'CA' and b > old_b:
                    resid_to_b[key] = (b, atom)
    vals = [v for (v, a) in resid_to_b.values() if math.isfinite(v)]
    vals.sort()
    if not vals:
        rows.append({'id': pdb.stem, 'length': 0, 'plddt_mean': 'NA', 'plddt_median': 'NA', 'plddt_min': 'NA', 'plddt_p10': 'NA', 'plddt_p25': 'NA', 'plddt_p75': 'NA', 'plddt_p90': 'NA', 'plddt_max': 'NA'})
        continue
    n = len(vals)
    def perc(p):
        if n == 0:
            return float('nan')
        i = min(n-1, max(0, int(round(p*(n-1)))))
        return vals[i]
    mean = sum(vals)/n
    med = perc(0.5)
    out = {
        'id': pdb.stem,
        'length': n,
        'plddt_mean': f"{mean:.2f}",
        'plddt_median': f"{med:.2f}",
        'plddt_min': f"{vals[0]:.2f}",
        'plddt_p10': f"{perc(0.10):.2f}",
        'plddt_p25': f"{perc(0.25):.2f}",
        'plddt_p75': f"{perc(0.75):.2f}",
        'plddt_p90': f"{perc(0.90):.2f}",
        'plddt_max': f"{vals[-1]:.2f}",
    }
    rows.append(out)

with open(OUT_CSV, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['id','length','plddt_mean','plddt_median','plddt_min','plddt_p10','plddt_p25','plddt_p75','plddt_p90','plddt_max'])
    w.writeheader()
    for r in rows:
        w.writerow(r)

print(f"WROTE {OUT_CSV} ({len(rows)} entries)")
