#!/usr/bin/env python3
import csv
from pathlib import Path
from Bio import SeqIO
import argparse

ap = argparse.ArgumentParser()
ap.add_argument('--scores', default='filter_outputs/pipeline_results/tier6/tier6_docking_scores.csv')
ap.add_argument('--passed_fasta', default='filter_outputs/pipeline_results/tier6/tier6_docking.fasta')
ap.add_argument('--out_dir', default='filter_outputs/pipeline_results/tier7')
ap.add_argument('--topN', type=int, default=20)
args = ap.parse_args()

scores_path = Path(args.scores)
fa_passed = Path(args.passed_fasta)
out_dir = Path(args.out_dir)
out_dir.mkdir(parents=True, exist_ok=True)

# Load passed IDs
passed = {r.id: r for r in SeqIO.parse(str(fa_passed), 'fasta')}

# Read scores and compute combined energy (NADH + DHNA)
rows = []
with open(scores_path, newline='') as f:
    reader = csv.DictReader(f)
    for r in reader:
        sid = r['sequence_id']
        if sid not in passed:
            continue
        try:
            nadh = float(r.get('nadh_energy', 'nan'))
            dhna = float(r.get('dhna_energy', 'nan'))
        except Exception:
            continue
        if any(map(lambda x: x!=x, [nadh, dhna])):  # NaN check
            continue
        rows.append({**r, 'combined': nadh + dhna})

# Sort by most negative combined energy (ascending)
rows.sort(key=lambda r: r['combined'])
sel = rows[:args.topN]

# Write topN FASTA and IDs
ids = [r['sequence_id'] for r in sel]
with open(out_dir / 'topN_ids.txt', 'w') as f:
    for sid in ids:
        f.write(sid + '\n')

SeqIO.write([passed[i] for i in ids if i in passed], out_dir / 'topN.fasta', 'fasta')
print(f"Selected {len(ids)} sequences -> {out_dir}/topN.fasta and topN_ids.txt")
