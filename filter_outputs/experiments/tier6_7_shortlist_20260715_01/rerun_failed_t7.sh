#!/bin/bash
#SBATCH --job-name=ndh2_t7_rerun3
#SBATCH --output=logs/t7_rerun3_%j.out
#SBATCH --error=logs/t7_rerun3_%j.err
#SBATCH --time=08:00:00
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --partition=expansion
#SBATCH --account=shapirolab

set -euo pipefail
module load orca/6.1.0 >/dev/null 2>&1 || true
source /resnick/groups/shapirolab/trao2/miniconda3/etc/profile.d/conda.sh
conda activate my_esmfold

cd /resnick/groups/shapirolab/trao2/ndh2_design/filter_outputs/experiments/tier6_7_shortlist_20260715_01/tier7/work

SIDS=(parent_25HG parent_46MK parent_48ET)

ORCA_EXE=${ORCA_EXE:-/central/software9/external/orca/orca_6_1_0_linux_x86-64_shared_openmpi418_avx2/orca}

for sid in "${SIDS[@]}"; do
  if [[ ! -f "${sid}.inp" ]]; then
    echo "Skipping $sid (no input .inp found)" >&2
    continue
  fi
  echo "[Re-run] Cleaning previous artifacts for $sid"
  find . -maxdepth 1 -type f -name "${sid}.*" ! -name "${sid}.inp" -delete || true
  # Ensure ORCA does not try to reuse a previous .gbw guess with mismatched geometry
  if ! grep -q "NoAutoStart" "${sid}.inp"; then
    awk 'NR==1 && /^!/ {print $0" NoAutoStart"; next} {print}' "${sid}.inp" >"${sid}.inp.tmp" && mv "${sid}.inp.tmp" "${sid}.inp"
  fi
  # Strengthen SCF convergence: add TightSCF to keyword line and set SOSCF, higher MaxIter
  if ! grep -q "TightSCF" "${sid}.inp"; then
    awk 'NR==1 && /^!/ {print $0" TightSCF"; next} {print}' "${sid}.inp" >"${sid}.inp.tmp" && mv "${sid}.inp.tmp" "${sid}.inp"
  fi
  # Replace %scf block with robust settings
  awk '
    BEGIN{in_scf=0}
    /^%scf/{print "%scf"; print "  MaxIter 1000"; print "  SOSCF Start 1"; in_scf=1; next}
    in_scf && /end/{print "end"; in_scf=0; next}
    in_scf{next}
    {print}
  ' "${sid}.inp" >"${sid}.inp.tmp" && mv "${sid}.inp.tmp" "${sid}.inp"
  echo "[Re-run] Running ORCA for $sid"
  "${ORCA_EXE}" "${sid}.inp" >"${sid}.out" 2>&1 || true
  echo "[Re-run] Done $sid"
  sleep 1
 done

cd ..

# Rebuild the scores CSV from all available .out files
python - <<'PY'
import re, csv, pathlib
work = pathlib.Path('work')
out_csv = pathlib.Path('tier7_shortlist_scores.csv')
pattern = re.compile(r"\s*(\d+)\s+([0-9.]+)\s+([A-Z]+)\s+([-0-9.]+)\s+([-0-9.]+)\s+")

def parse_out(path: pathlib.Path):
    txt = path.read_text(errors='ignore')
    # detect orbital blocks
    blocks = []
    lines = txt.splitlines()
    in_block = False
    for ln in lines:
        if 'ORBITAL ENERGIES' in ln or 'SPIN UP ORBITALS' in ln:
            in_block = True
            continue
        if in_block and ('SPIN DOWN ORBITALS' in ln or '-----------------' in ln and 'ORBITAL ENERGIES' not in ln and 'SPIN UP ORBITALS' not in ln):
            # heuristic end on separator after data started
            pass
        if in_block:
            m = pattern.match(ln)
            if m:
                occ = float(m.group(2))
                ev = float(m.group(5))
                blocks.append((occ, ev))
    if not blocks:
        return None
    occ_sorted = sorted(blocks, key=lambda x: (x[0], x[1]))
    # HOMO = last with occ>0, LUMO = first with occ==0
    homo = None
    lumo = None
    for occ, ev in blocks:
        if occ > 0.0:
            homo = ev
        elif lumo is None and occ == 0.0:
            lumo = ev
    if homo is None or lumo is None:
        return None
    return {'homo_eV': homo, 'lumo_eV': lumo, 'gap_eV': lumo - homo}

rows = []
for out in sorted(work.glob('*.out')):
    sid = out.stem
    res = parse_out(out)
    if res:
        rows.append({'sequence_id': sid, **res})

with open(out_csv, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['sequence_id','homo_eV','lumo_eV','gap_eV'])
    w.writeheader()
    for r in rows:
        w.writerow(r)
print('WROTE', out_csv)
PY

# Regenerate combined summary to pull in new Tier 7 values
cd /resnick/groups/shapirolab/trao2/ndh2_design/filter_outputs/experiments/tier6_7_shortlist_20260715_01
python compute_combined_summary.py
