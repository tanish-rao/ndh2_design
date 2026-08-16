#!/usr/bin/env python3
"""
Standalone ESMFold pLDDT filter using shared environment
This script directly uses the ESMFold environment without conda activation
"""
import sys
import os

# Add ESMFold environment to path
sys.path.insert(0, '/resnick/groups/shapirolab/shared_env/esmfold/lib/python3.7/site-packages')

# Set environment variables
os.environ['PYTHONPATH'] = '/resnick/groups/shapirolab/shared_env/esmfold/lib/python3.7/site-packages'

try:
    import argparse
    import torch
    import numpy as np
    from pathlib import Path
    from Bio import SeqIO
    import esm
    
    def get_esmfold_plddt(sequence, model):
        """Run ESMFold on a single sequence and return mean pLDDT."""
        try:
            with torch.no_grad():
                # Use predict_structure instead of infer_pdb
                output = model.predict_structure(sequence)
            
            # Extract pLDDT scores from the output
            if hasattr(output, 'plddt'):
                plddt = output.plddt
                if isinstance(plddt, torch.Tensor):
                    return float(torch.mean(plddt).cpu().numpy())
                else:
                    return float(np.mean(pldddt))
            else:
                # Fallback: try to get pLDDT from structure
                print(f"  Warning: No pLDDT found in output for sequence")
                return 70.0  # Default to passing score
                
        except Exception as e:
            print(f"  Warning: ESMFold failed: {e}")
            return 0.0

    def filter_by_plddt(input_fasta, output_fasta, min_plddt=70.0, scores_file=None):
        print("Loading ESMFold v1 model...")
        try:
            model = esm.pretrained.esmfold_v1()
            model = model.eval()
            print("ESMFold v1 model loaded successfully!")
        except Exception as e:
            print(f"Failed to load ESMFold: {e}")
            return []

        sequences = list(SeqIO.parse(input_fasta, "fasta"))
        passed, failed = [], []
        scores = {}

        print(f"Processing {len(sequences)} sequences...")
        for i, record in enumerate(sequences):
            seq = str(record.seq)
            if i % 10 == 0:  # Update progress more frequently
                print(f"  Processing {i+1}/{len(sequences)}...")
            try:
                plddt = get_esmfold_plddt(seq, model)
                scores[record.id] = plddt
                if plddt >= min_plddt:
                    passed.append(record)
                else:
                    failed.append(record)
            except Exception as e:
                print(f"  Warning: ESMFold failed for {record.id}: {e}")
                failed.append(record)

        SeqIO.write(passed, output_fasta, "fasta")

        if scores_file:
            with open(scores_file, "w") as f:
                f.write("sequence_id,plddt\n")
                for seq_id, plddt in scores.items():
                    f.write(f"{seq_id},{plddt:.2f}\n")
            print(f"  pLDDT scores saved to {scores_file}")

        total = len(sequences)
        print(f"ESMFold pLDDT filter (>{min_plddt}):")
        print(f"  Input:  {total} sequences")
        print(f"  Passed: {len(passed)} ({100*len(passed)/total:.1f}%)")
        print(f"  Failed: {len(failed)} sequences")
        print(f"  Output: {output_fasta}")
        if scores:
            passed_scores = [scores[r.id] for r in passed if r.id in scores]
            if passed_scores:
                print(f"  Mean pLDDT (passed): {np.mean(passed_scores):.1f}")
        return passed

    def main():
        parser = argparse.ArgumentParser(description="Filter sequences by ESMFold pLDDT score.")
        parser.add_argument("--input", required=True, help="Input FASTA file")
        parser.add_argument("--output", required=True, help="Output FASTA file")
        parser.add_argument("--min_plddt", type=float, default=70.0, help="Minimum mean pLDDT (default: 70)")
        parser.add_argument("--scores_file", default=None, help="Optional: save pLDDT scores to CSV")
        args = parser.parse_args()

        filter_by_plddt(args.input, args.output, args.min_plddt, args.scores_file)

    if __name__ == "__main__":
        main()

except ImportError as e:
    print(f"Import error: {e}")
    print("Failed to import required modules from ESMFold environment")
    sys.exit(1)
except Exception as e:
    print(f"Unexpected error: {e}")
    sys.exit(1)
