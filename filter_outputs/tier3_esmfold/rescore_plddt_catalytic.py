"""
Re-score Tier 3 pLDDT over the catalytic domain only.

Candidates are built as [generated catalytic domain] + [parent linker, AA 423-636].
That linker is the same 214 residues in every candidate, so it carries almost no
information about the design, and it folds poorly because ESMFold has no
membrane to place it in. Measured over 40 candidates:

    catalytic domain   mean pLDDT 83.9   sd 6.2
    appended linker    mean pLDDT 70.5   sd 1.8

Averaging over the whole construct therefore does two unhelpful things. It drags
every score down by a near-constant amount, and because construct lengths vary
(564-724 aa) while the linker is fixed at 214, it dilutes short catalytic
domains more than long ones - a length bias unrelated to design quality.

This script recomputes mean CA pLDDT over the catalytic domain alone and reports
how the Tier 3 selection changes.
"""
from __future__ import annotations

import argparse
import csv
import os
import statistics as stats
import warnings
from pathlib import Path
from typing import Dict, List, Optional

warnings.filterwarnings("ignore")

# Parent AA 423-636 appended to every candidate by add_parent_linker.py.
DEFAULT_LINKER_LENGTH = 214


def ca_plddt_by_region(pdb_path: str, linker_length: int):
    """Mean CA pLDDT for (catalytic domain, linker, whole chain)."""
    values: List[float] = []
    for line in open(pdb_path):
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            try:
                values.append(float(line[60:66]))
            except ValueError:
                continue
    if not values:
        return None, None, None
    split = len(values) - linker_length
    if split <= 0:
        return None, None, stats.mean(values)
    catalytic = values[:split]
    linker = values[split:]
    return (stats.mean(catalytic), stats.mean(linker) if linker else None,
            stats.mean(values))


def main():
    parser = argparse.ArgumentParser(
        description="Re-score Tier 3 pLDDT over the catalytic domain only.")
    parser.add_argument("--structures_dir", required=True)
    parser.add_argument("--input_fasta", required=True,
                        help="Linker-appended FASTA that was folded")
    parser.add_argument("--scores_out", required=True)
    parser.add_argument("--linker_length", type=int, default=DEFAULT_LINKER_LENGTH)
    parser.add_argument("--old_selection", default=None,
                        help="Current tier3_esmfold_v1.fasta, for comparison")
    parser.add_argument("--threshold", type=float, default=None,
                        help="If given, also write the selection at this cutoff")
    parser.add_argument("--output_fasta", default=None)
    args = parser.parse_args()

    from Bio import SeqIO

    records = list(SeqIO.parse(args.input_fasta, "fasta"))
    rows: List[Dict] = []
    for record in records:
        pdb = os.path.join(args.structures_dir, f"{record.id}.pdb")
        if not os.path.exists(pdb):
            continue
        catalytic, linker, whole = ca_plddt_by_region(pdb, args.linker_length)
        if catalytic is None:
            continue
        rows.append({
            "sequence_id": record.id,
            "length": len(record.seq),
            "catalytic_length": len(record.seq) - args.linker_length,
            "plddt_catalytic": round(catalytic, 2),
            "plddt_linker": round(linker, 2) if linker else "",
            "plddt_whole": round(whole, 2),
        })

    if not rows:
        raise SystemExit("No structures scored; check --structures_dir")

    catalytic = [r["plddt_catalytic"] for r in rows]
    whole = [r["plddt_whole"] for r in rows]
    linker = [r["plddt_linker"] for r in rows if r["plddt_linker"] != ""]

    print(f"Scored {len(rows)} structures (linker = last {args.linker_length} residues)\n")
    print(f"  {'region':22s} {'mean':>6s} {'sd':>5s} {'min':>6s} {'max':>6s}")
    for label, values in (("catalytic domain", catalytic), ("linker", linker),
                          ("whole construct", whole)):
        if values:
            print(f"  {label:22s} {stats.mean(values):6.1f} {stats.pstdev(values):5.1f} "
                  f"{min(values):6.1f} {max(values):6.1f}")

    print(f"\n  catalytic-domain pLDDT, sequences at or above:")
    for t in (70, 75, 80, 85, 90):
        n = sum(1 for v in catalytic if v >= t)
        print(f"    >= {t:<3d} {n:5d}  ({100 * n / len(catalytic):5.1f}%)")

    os.makedirs(os.path.dirname(os.path.abspath(args.scores_out)) or ".", exist_ok=True)
    with open(args.scores_out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"\n  scores -> {args.scores_out}")

    if args.old_selection and os.path.exists(args.old_selection):
        old_ids = {r.id for r in SeqIO.parse(args.old_selection, "fasta")}
        print(f"\n  vs the current selection ({len(old_ids)} sequences, "
              "whole-construct pLDDT >= 70):")
        for t in (70, 75, 80, 85):
            new_ids = {r["sequence_id"] for r in rows if r["plddt_catalytic"] >= t}
            print(f"    catalytic >= {t:<3d}: {len(new_ids):4d} kept | "
                  f"{len(old_ids & new_ids):4d} shared | "
                  f"{len(new_ids - old_ids):3d} newly in | "
                  f"{len(old_ids - new_ids):4d} dropped")

    if args.threshold is not None and args.output_fasta:
        keep = {r["sequence_id"] for r in rows if r["plddt_catalytic"] >= args.threshold}
        selected = [r for r in records if r.id in keep]
        Path(args.output_fasta).parent.mkdir(parents=True, exist_ok=True)
        SeqIO.write(selected, args.output_fasta, "fasta")
        print(f"\n  threshold {args.threshold}: {len(selected)} sequences "
              f"-> {args.output_fasta}")


if __name__ == "__main__":
    main()
