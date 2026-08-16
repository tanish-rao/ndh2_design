#!/bin/bash
#SBATCH --job-name=ndh2_t7_rerun_serial
#SBATCH --output=logs/t7_rerun_serial_%j.out
#SBATCH --error=logs/t7_rerun_serial_%j.err
#SBATCH --time=08:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --partition=expansion
#SBATCH --account=shapirolab

set -eo pipefail
source /resnick/groups/shapirolab/trao2/miniconda3/etc/profile.d/conda.sh
conda activate my_esmfold
module load openmpi >/dev/null 2>&1 || true
module load orca/6.1.0 >/dev/null 2>&1 || true

cd /resnick/groups/shapirolab/trao2/ndh2_design/filter_outputs/experiments/tier6_7_shortlist_20260715_01/tier7/work

SIDS=(parent_25HG parent_46MK parent_48ET)

ORCA_EXE=${ORCA_EXE:-/central/software9/external/orca/orca_6_1_0_linux_x86-64_shared_openmpi418_avx2/orca}

for sid in "${SIDS[@]}"; do
  if [[ ! -f "${sid}.inp" ]]; then
    echo "Skipping $sid (no input .inp found)" >&2
    continue
  fi
  echo "[Serial Re-run] Cleaning previous artifacts for $sid"
  find . -maxdepth 1 -type f -name "${sid}.*" ! -name "${sid}.inp" -delete || true
  # Ensure keywords have NoAutoStart and TightSCF
  if ! grep -q "NoAutoStart" "${sid}.inp"; then
    awk 'NR==1 && /^!/ {print $0" NoAutoStart"; next} {print}' "${sid}.inp" >"${sid}.inp.tmp" && mv "${sid}.inp.tmp" "${sid}.inp"
  fi
  if ! grep -q "TightSCF" "${sid}.inp"; then
    awk 'NR==1 && /^!/ {print $0" TightSCF"; next} {print}' "${sid}.inp" >"${sid}.inp.tmp" && mv "${sid}.inp.tmp" "${sid}.inp"
  fi
  # Optionally remove COSX acceleration to improve robustness on some systems
  if [[ "${DISABLE_COSX:-1}" == "1" ]]; then
    awk '{ if ($0 ~ /RIJCOSX/) next; print }' "${sid}.inp" >"${sid}.inp.tmp" && mv "${sid}.inp.tmp" "${sid}.inp"
  fi
  # Force single-core: replace any %pal block with nprocs 1
  awk '
    BEGIN{in_pal=0}
    /^%pal/{print "%pal"; print " nprocs 1"; in_pal=1; next}
    in_pal && /end/{print "end"; in_pal=0; next}
    in_pal{next}
    {print}
  ' "${sid}.inp" >"${sid}.inp.tmp" && mv "${sid}.inp.tmp" "${sid}.inp"
  # Robust %scf block (no SOSCF to avoid parsing issues)
  awk '
    BEGIN{in_scf=0}
    /^%scf/{print "%scf"; print "  MaxIter 1000"; in_scf=1; next}
    in_scf && /end/{print "end"; in_scf=0; next}
    in_scf{next}
    {print}
  ' "${sid}.inp" >"${sid}.inp.tmp" && mv "${sid}.inp.tmp" "${sid}.inp"

  echo "[Serial Re-run] Running ORCA (1 core) for $sid"
  "${ORCA_EXE}" "${sid}.inp" >"${sid}.out" 2>&1 || true
  echo "[Serial Re-run] Done $sid"
  sleep 1
 done

cd ..

# Rebuild the scores CSV from all available .out files
python - <<'PY'
import re, csv, pathlib
work = pathlib.Path('work')
out_csv = pathlib.Path('tier7_shortlist_scores.csv')
orb_pat = re.compile(r"\s*(\d+)\s+([0-9.]+)\s+([A-Z]+)\s+([-0-9.]+)\s+([-0-9.]+)\s+")

def parse_out(path: pathlib.Path):
    txt = path.read_text(errors='ignore')
    blocks = []
    in_orb = False
    for ln in txt.splitlines():
        if 'ORBITAL ENERGIES' in ln or 'SPIN UP ORBITALS' in ln:
            in_orb = True
            continue
        if in_orb and ('SPIN DOWN ORBITALS' in ln):
            break
        if in_orb:
            m = orb_pat.match(ln)
            if m:
                occ = float(m.group(2))
                ev = float(m.group(5))
                blocks.append((occ, ev))
    if not blocks:
        return None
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
