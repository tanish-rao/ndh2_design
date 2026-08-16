"""
Re-apply the Tier 3 pLDDT filter using full ESMFold v1 confidences.

The original Tier 3 run scored 1,443 linker-appended sequences with
`esmfold_structure_module_only_150M`. That model never exceeded pLDDT 58.8 on
any sequence, so the documented ">= 70" criterion could not be used and the run
fell back to >= 45 -- which keeps 72% of its input and is close to no filter at
all. With ESMFold v1 confidences a real threshold becomes meaningful, and a
different set of sequences advances.

This script merges the per-chunk pLDDT files, reports the distribution, applies
a threshold, and quantifies how the selection changes relative to the old run.
"""
from __future__ import annotations

import argparse
import csv
import glob
import os
import statistics as stats
from pathlib import Path
from typing import Dict, List

from Bio import SeqIO


def merge_chunks(structures_dir: str) -> List[Dict]:
    rows: List[Dict] = []
    seen = set()
    for path in sorted(glob.glob(os.path.join(structures_dir, "plddt_v1_chunk*.csv"))):
        with open(path) as handle:
            for row in csv.DictReader(handle):
                if row["sequence_id"] in seen:
                    continue
                seen.add(row["sequence_id"])
                rows.append(row)
    return rows


def main():
    parser = argparse.ArgumentParser(description="Re-apply Tier 3 using ESMFold v1 pLDDT.")
    parser.add_argument("--structures_dir", required=True)
    parser.add_argument("--input_fasta", required=True,
                        help="Linker-appended FASTA that was folded")
    parser.add_argument("--output_fasta", required=True)
    parser.add_argument("--scores_out", required=True)
    parser.add_argument("--min_plddt", type=float, default=70.0)
    parser.add_argument("--old_scores", default=None,
                        help="Original tier3_plddt_scores.csv, for comparison")
    parser.add_argument("--old_selection", default=None,
                        help="Original tier3_esmfold.fasta, for comparison")
    args = parser.parse_args()

    rows = merge_chunks(args.structures_dir)
    folded = [r for r in rows if r["status"] in ("ok", "cached") and r["plddt_ca"]]
    if not folded:
        raise SystemExit(f"No successful folds found under {args.structures_dir}")

    values = [float(r["plddt_ca"]) for r in folded]
    print(f"ESMFold v1 pLDDT(CA) over {len(folded)} structures:")
    print(f"  min {min(values):.1f}  median {stats.median(values):.1f}  max {max(values):.1f}")
    for threshold in (45, 50, 60, 70, 80):
        n = sum(1 for v in values if v >= threshold)
        print(f"    >= {threshold:<3d} {n:5d}  ({100 * n / len(values):5.1f}%)")

    keep = {r["sequence_id"] for r in folded if float(r["plddt_ca"]) >= args.min_plddt}
    records = [r for r in SeqIO.parse(args.input_fasta, "fasta") if r.id in keep]
    Path(args.output_fasta).parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(records, args.output_fasta, "fasta")
    print(f"\nThreshold {args.min_plddt}: {len(records)} sequences -> {args.output_fasta}")

    with open(args.scores_out, "w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=["sequence_id", "length", "plddt_all", "plddt_ca",
                                "seconds", "status"])
        writer.writeheader()
        writer.writerows(rows)
    print(f"Merged scores -> {args.scores_out}")

    if args.old_scores and os.path.exists(args.old_scores):
        old = {r["sequence_id"]: float(r["plddt"])
               for r in csv.DictReader(open(args.old_scores))}
        common = [(old[r["sequence_id"]], float(r["plddt_ca"]))
                  for r in folded if r["sequence_id"] in old]
        if common:
            deltas = [new - o for o, new in common]
            print(f"\nvs the 150M run over {len(common)} shared sequences:")
            print(f"  mean pLDDT {stats.mean(o for o, _ in common):.1f} -> "
                  f"{stats.mean(n for _, n in common):.1f}")
            print(f"  change: median {stats.median(deltas):+.1f}, "
                  f"min {min(deltas):+.1f}, max {max(deltas):+.1f}")

    if args.old_selection and os.path.exists(args.old_selection):
        old_ids = {r.id for r in SeqIO.parse(args.old_selection, "fasta")}
        new_ids = keep
        print(f"\nselection change vs the original Tier 3 output:")
        print(f"  old kept {len(old_ids)}, new keeps {len(new_ids)}")
        print(f"  retained {len(old_ids & new_ids)}")
        print(f"  newly included {len(new_ids - old_ids)}")
        print(f"  dropped {len(old_ids - new_ids)}")


if __name__ == "__main__":
    main()
