"""
Find point-mutation candidates from the NDH-2 family alignment.

Why this is worth doing when everything structural failed
---------------------------------------------------------
Every failed metric in this project depended on a PREDICTED STRUCTURE: docking
scores on apo rotamers, DFT on chopped QM regions, Boltz confidence at S/N 1.5,
and a mutation panel in which 4 of 5 known-lethal substitutions were invisible.

MSA statistics do not. Conservation across thousands of natural homologs is a
direct record of what evolution tolerates, measured on real sequences that were
under real selection. It is independent of every failure mode above.

Consensus mutagenesis
---------------------
Where the parent carries a minority residue at a position the family strongly
prefers, mutating parent -> consensus is a well-established route to improved
stability and often activity. The signal is strongest when:

  * the column is highly conserved (low entropy, high consensus frequency);
  * the parent's own residue is rare in the family;
  * the position is near the catalytic site (optional, from our contact data).

Caveats stated up front: MSAs are biased by database composition and by
over-represented clades, so sequences are weighted by redundancy. Conservation
identifies positions that matter, but a conserved residue may be conserved for
folding, expression or regulation rather than catalysis - it predicts
IMPORTANCE, not the direction of any activity change.
"""
from __future__ import annotations

import argparse
import csv
import math
import os
from collections import Counter
from typing import Dict, List, Optional, Tuple

AA = "ACDEFGHIKLMNPQRSTVWY"


def read_a3m(path: str, max_seqs: Optional[int] = None) -> List[str]:
    """
    Read an a3m alignment into query-length strings.

    In a3m, lowercase letters are insertions relative to the query and are
    dropped; uppercase and '-' occupy query columns.
    """
    rows: List[str] = []
    current: List[str] = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if current:
                    rows.append("".join(current))
                    current = []
                if max_seqs and len(rows) >= max_seqs:
                    break
            elif line:
                current.append("".join(c for c in line if not c.islower()))
    if current and (not max_seqs or len(rows) < max_seqs):
        rows.append("".join(current))
    if not rows:
        return []
    width = len(rows[0])
    return [r for r in rows if len(r) == width]


def sequence_weights(alignment: List[str], threshold: float = 0.8) -> List[float]:
    """
    Down-weight redundant sequences (approximate Henikoff position-based scheme).

    Without this, a heavily sequenced genus dominates the column statistics and
    manufactures apparent conservation.
    """
    n = len(alignment)
    width = len(alignment[0])
    weights = [0.0] * n
    for column in range(width):
        counts = Counter(seq[column] for seq in alignment if seq[column] != "-")
        distinct = len(counts)
        if distinct == 0:
            continue
        for index, seq in enumerate(alignment):
            aa = seq[column]
            if aa != "-":
                weights[index] += 1.0 / (distinct * counts[aa])
    total = sum(weights) or 1.0
    return [w * n / total for w in weights]


def main():
    ap = argparse.ArgumentParser(description="MSA consensus point-mutation sites.")
    ap.add_argument("--a3m", nargs="+", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--max_seqs", type=int, default=8000)
    ap.add_argument("--min_gap_frac", type=float, default=0.5,
                    help="Skip columns gapped in more than this fraction")
    ap.add_argument("--contacts_csv", default=None,
                    help="Optional: design_convergence.csv, to flag catalytic contacts")
    args = ap.parse_args()

    alignment: List[str] = []
    query = None
    for path in args.a3m:
        rows = read_a3m(path, args.max_seqs)
        if not rows:
            print(f"  {path}: unreadable/empty"); continue
        if query is None:
            query = rows[0]
        if len(rows[0]) != len(query):
            print(f"  {path}: width {len(rows[0])} != query {len(query)}, skipped"); continue
        alignment.extend(rows if not alignment else rows[1:])
        print(f"  {path}: {len(rows)} sequences")
    if not alignment:
        raise SystemExit("no alignment read")
    print(f"\ncombined alignment: {len(alignment)} sequences x {len(query)} query columns")

    weights = sequence_weights(alignment)
    print(f"effective sequences after redundancy weighting: {sum(weights):.0f}")

    catalytic = set()
    if args.contacts_csv and os.path.exists(args.contacts_csv):
        for row in csv.DictReader(open(args.contacts_csv)):
            if row.get("is_catalytic_contact") == "True":
                catalytic.add(int(row["position"]))

    rows_out: List[Dict] = []
    for column in range(len(query)):
        parent_aa = query[column]
        if parent_aa not in AA:
            continue
        counts: Counter = Counter()
        gap_weight = 0.0
        total_weight = 0.0
        for seq, weight in zip(alignment, weights):
            aa = seq[column]
            total_weight += weight
            if aa == "-":
                gap_weight += weight
            elif aa in AA:
                counts[aa] += weight
        observed = sum(counts.values())
        if not observed or gap_weight / max(total_weight, 1e-9) > args.min_gap_frac:
            continue
        freqs = {aa: c / observed for aa, c in counts.items()}
        consensus_aa, consensus_freq = max(freqs.items(), key=lambda kv: kv[1])
        parent_freq = freqs.get(parent_aa, 0.0)
        entropy = -sum(f * math.log(f, 20) for f in freqs.values() if f > 0)

        rows_out.append({
            "position": column + 1,
            "parent_aa": parent_aa,
            "consensus_aa": consensus_aa,
            "consensus_freq": round(consensus_freq, 3),
            "parent_freq": round(parent_freq, 3),
            "entropy": round(entropy, 3),
            "n_observed": int(observed),
            "gap_frac": round(gap_weight / max(total_weight, 1e-9), 3),
            "is_catalytic_contact": (column + 1) in catalytic,
            # Candidate score: family strongly prefers something the parent lacks.
            "consensus_score": round(consensus_freq - parent_freq, 3),
        })

    os.makedirs(os.path.dirname(os.path.abspath(args.output)) or ".", exist_ok=True)
    with open(args.output, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows_out[0]))
        w.writeheader()
        w.writerows(rows_out)

    deviating = [r for r in rows_out if r["parent_aa"] != r["consensus_aa"]]
    strong = [r for r in deviating if r["consensus_freq"] >= 0.5 and r["parent_freq"] <= 0.15]
    strong.sort(key=lambda r: -r["consensus_score"])

    print(f"\nscored {len(rows_out)} query positions")
    print(f"  parent differs from family consensus at {len(deviating)}")
    print(f"  STRONG candidates (consensus >= 50%, parent <= 15%): {len(strong)}")
    print(f"\ntop consensus-mutagenesis candidates:")
    print(f"  {'mutation':>10s} {'cons_freq':>10s} {'parent_freq':>12s} {'entropy':>8s} "
          f"{'n':>6s} {'catalytic':>10s}")
    for r in strong[:25]:
        print(f"  {r['parent_aa']}{r['position']}{r['consensus_aa']:<7s} "
              f"{r['consensus_freq']:10.3f} {r['parent_freq']:12.3f} {r['entropy']:8.3f} "
              f"{r['n_observed']:6d} {str(r['is_catalytic_contact']):>10s}")
    cat = [r for r in strong if r["is_catalytic_contact"]]
    if cat:
        print(f"\n  of these, {len(cat)} are catalytic-site contacts:")
        for r in cat[:12]:
            print(f"    {r['parent_aa']}{r['position']}{r['consensus_aa']}  "
                  f"consensus {r['consensus_freq']:.0%}, parent {r['parent_freq']:.0%}")
    print(f"\n  -> {args.output}")


if __name__ == "__main__":
    main()
