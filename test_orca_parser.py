#!/usr/bin/env python3
"""
Test the fixed ORCA parser on existing output files
"""
import sys
sys.path.insert(0, '/resnick/groups/shapirolab/trao2/ndh2_design')

from filters.tier7_dft import parse_orca_output
from pathlib import Path

work_dir = Path("pipeline_results/tier7_dft_work")

sequences = [
    "ndh2_10k_generated_1023",
    "ndh2_10k_generated_4856",
    "ndh2_10k_generated_1377",
    "ndh2_10k_generated_2405",
    "ndh2_10k_generated_5506"
]

print("=" * 70)
print("TESTING FIXED ORCA PARSER")
print("=" * 70)

for seq_id in sequences:
    out_file = work_dir / f"{seq_id}.out"
    
    if not out_file.exists():
        print(f"\n{seq_id}: FILE NOT FOUND")
        continue
    
    print(f"\n{seq_id}:")
    result = parse_orca_output(str(out_file))
    
    if result:
        print(f"  ✓ HOMO: {result['homo']:.4f} eV")
        print(f"  ✓ LUMO: {result['lumo']:.4f} eV")
        print(f"  ✓ Gap:  {result['gap']:.4f} eV")
        
        if result['gap'] >= 2.0:
            print(f"  ✓ PASSES filter (gap >= 2.0 eV)")
        else:
            print(f"  ✗ FAILS filter (gap < 2.0 eV)")
    else:
        print(f"  ✗ PARSING FAILED")

print(f"\n{'=' * 70}")
print("PARSER TEST COMPLETE")
print(f"{'=' * 70}")
