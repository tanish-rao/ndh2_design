import csv, math
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

base = Path('filter_outputs/pipeline_results/tier6')
plots = base / 'plots'
plots.mkdir(parents=True, exist_ok=True)

csv_path = base / 'tier6_docking_scores.csv'
cols = {
    'nadh_energy': {'color': '#4C78A8', 'title': 'NADH binding energy'},
    'dhna_energy': {'color': '#F58518', 'title': 'DHNA binding energy'},
    'fad_energy':  {'color': '#54A24B', 'title': 'FAD binding energy'},
}

rows = []
with open(csv_path, newline='') as f:
    reader = csv.DictReader(f)
    headers = reader.fieldnames or []
    for r in reader:
        rows.append(r)

for k, meta in cols.items():
    if k not in headers:
        continue
    vals = []
    for r in rows:
        v = r.get(k, '')
        try:
            x = float(v)
            if math.isfinite(x):
                vals.append(x)
        except Exception:
            pass
    if not vals:
        continue
    plt.figure(figsize=(6,4))
    plt.hist(vals, bins=30, color=meta['color'], edgecolor='white')
    plt.xlabel('Binding energy (kcal/mol)')
    plt.ylabel('Count')
    plt.title(f"{meta['title']} (n={len(vals)})")
    if k in ('nadh_energy','dhna_energy'):
        plt.axvline(-7.0, color='#777', linestyle='--', linewidth=1)
        ymax = plt.gca().get_ylim()[1]
        plt.text(-7.0, ymax*0.9, '-7.0', rotation=90, va='top', ha='right', color='#777')
    plt.tight_layout()
    out_png = plots / f'hist_{k}_tier6.png'
    plt.savefig(out_png, dpi=150)
    plt.close()

print('WROTE', plots)
