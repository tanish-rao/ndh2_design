#!/usr/bin/env python3
import re
from pathlib import Path
from typing import List, Tuple

# Config
PARENT_FASTA = Path('../../pipeline_results/tier7/parent_run/parent.fasta').resolve()
OUT_FASTA = Path('sequences/shortlist_variants.fasta')
OUT_FASTA.parent.mkdir(parents=True, exist_ok=True)

# Substitutions: (pos_1based, parent_aa, new_aa)
SUBS: List[Tuple[int,str,str]] = [
    # Pos 46
    (46,'M','K'),
    (46,'M','I'),
    # Pos 56
    (56,'R','L'),
    # Pos 25
    (25,'H','G'),
    (25,'H','P'),
    (25,'H','E'),
    # Pos 61
    (61,'H','I'),
    (61,'H','E'),
    # Pos 48
    (48,'E','T'),
    (48,'E','R'),
    # Pos 63
    (63,'Q','A'),
    (63,'Q','L'),
]

def read_parent_seq(path: Path) -> Tuple[str,str]:
    hdr, seq = None, []
    if not path.exists():
        raise SystemExit(f"Parent FASTA not found: {path}")
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if hdr is None:
                    hdr = line[1:].strip().split()[0]
                else:
                    break
                continue
            # stop if non-AA chars appear (defensive against appended shell text)
            if not re.fullmatch(r'[A-Z\-]+', line):
                break
            seq.append(line)
    if hdr is None or not seq:
        raise SystemExit('Failed to parse parent FASTA header/sequence')
    return hdr, ''.join(seq)

hdr, parent_seq = read_parent_seq(PARENT_FASTA)

records = []
for pos, paa, naa in SUBS:
    i = pos - 1
    if i < 0 or i >= len(parent_seq):
        print(f"Skip {pos}{paa}->{naa}: position out of range")
        continue
    if parent_seq[i] != paa:
        print(f"Warning: parent residue at {pos} is {parent_seq[i]}, expected {paa}; applying anyway")
    var_seq = parent_seq[:i] + naa + parent_seq[i+1:]
    rec_id = f"parent_{pos}{paa}{naa}"
    records.append((rec_id, var_seq))

with open(OUT_FASTA, 'w') as w:
    for rid, seq in records:
        w.write(f">")
        w.write(rid)
        w.write("\n")
        for i in range(0, len(seq), 80):
            w.write(seq[i:i+80] + "\n")

print(f"WROTE {OUT_FASTA} with {len(records)} variants")
