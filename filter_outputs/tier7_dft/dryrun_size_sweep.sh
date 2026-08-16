#!/bin/bash
# Tier 7 region-size sweep.
#
# Builds QM regions for a sample of candidates at several cutoffs WITHOUT
# running ORCA, so the cost of a real Tier 7 run can be estimated before any
# CPU time is committed. Protonated receptors are cached in the shared work
# directory, so only the first cutoff pays the ~140 s/structure PDBFixer cost.
#
# Usage: bash filter_outputs/tier7_dft/dryrun_size_sweep.sh [N_SEQUENCES]
#
# Note: deliberately NOT 'set -u'. The my_esmfold environment's conda
# activate.d hooks reference MKL_INTERFACE_LAYER unbound, so 'set -u' makes
# 'conda activate' abort -- the same failure that killed the 2026-07-22
# t7_rerun_serial job.
set -eo pipefail

cd /resnick/groups/shapirolab/trao2/ndh2_design
source /resnick/groups/shapirolab/trao2/miniconda3/etc/profile.d/conda.sh
conda activate my_esmfold

N=${1:-10}
OUT=filter_outputs/pipeline_results/tier7/dryrun_v2
WORK=$OUT/work
mkdir -p "$OUT"

python - "$N" "$OUT" <<'PY'
import sys
from Bio import SeqIO
n, out = int(sys.argv[1]), sys.argv[2]
records = list(SeqIO.parse('filter_outputs/pipeline_results/tier7/topN.fasta', 'fasta'))[:n]
SeqIO.write(records, f'{out}/sample.fasta', 'fasta')
print(f'sample: {len(records)} sequences -> {out}/sample.fasta')
PY

for CUT in 4.0 4.5; do
  for MODE in sidechain residue; do
    echo "=== cutoff=${CUT} mode=${MODE} ==="
    python -u filter_outputs/tier7_dft/tier7_dft.py \
      --input "$OUT/sample.fasta" \
      --output "$OUT/unused_${MODE}_${CUT}.fasta" \
      --structures_dir filter_outputs/pipeline_results/tier5_structures \
      --docking_dir filter_outputs/pipeline_results/tier6/work \
      --scores_file "$OUT/sizes_${MODE}_${CUT}.csv" \
      --work_dir "$WORK" \
      --ligand nadh --ligand_core auto \
      --cutoff "$CUT" --region_mode "$MODE" \
      --max_qm_atoms 100000 --dry_run
    # region_metadata.json is overwritten per run; keep a labelled copy
    cp "$WORK/region_metadata.json" "$OUT/region_metadata_${MODE}_${CUT}.json"
  done
done

echo "=== summary ==="
python filter_outputs/tier7_dft/summarize_region_sizes.py "$OUT"
