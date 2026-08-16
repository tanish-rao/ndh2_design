#!/usr/bin/env python3
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parent
PROJECT_ROOT = BASE.parents[2]
PARENT_FASTA = PROJECT_ROOT / 'filter_outputs' / 'pipeline_results' / 'tier7' / 'parent_run' / 'parent.fasta'
OUT_PDB = BASE / 'structures' / 'parent_esm150.pdb'
OUT_PDB.parent.mkdir(parents=True, exist_ok=True)

# Robust FASTA reader for first record only
hdr = None
seq = []
with open(PARENT_FASTA) as f:
    for line in f:
        s = line.strip()
        if not s:
            continue
        if s.startswith('>'):
            if hdr is None:
                hdr = s[1:].split()[0]
                continue
            else:
                break
        # accept only A-Z and '-' letters; stop if other content appears
        if all(('A' <= c <= 'Z') or (c == '-') for c in s):
            seq.append(s)
        else:
            break
if not seq:
    sys.exit(f"ERROR: Could not parse parent sequence from {PARENT_FASTA}")
parent_seq = ''.join(seq)

# Run ESMFold 150M to generate PDB
import torch
import esm
print('Loading ESMFold 150M model...')
model = esm.pretrained.esmfold_structure_module_only_150M()
model = model.eval().float()
print(f'Inferring PDB for parent (length {len(parent_seq)})...')
with torch.no_grad():
    pdb_str = model.infer_pdb(parent_seq)
with open(OUT_PDB, 'w') as w:
    w.write(pdb_str)
print('WROTE', OUT_PDB)
