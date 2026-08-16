"""
Audit the quality of the NDH-2 training set.

The combined training set is Strict+HMM union HMM-filtered-balanced. Three
independent observations suggest the Strict+HMM half is contaminated:

  * 20 of 60 sampled sequences carry neither dinucleotide-binding motif;
  * 6 of 7 used as "natural positives" fail to form an NDH-2 architecture when
    co-folded with FAD and NADH - the cofactor lands at the protein centroid
    (4.4-4.7 A) rather than in a buried Rossmann pocket (12.6 A), leaving no
    adjacent substrate site;
  * they sit at 22-25% identity to the parent, well below the 33% of a genuine
    NDH-2 from another genus.

The likely cause is in run_hmmer_screen.sh: the confirming HMM is built from
`ndh2_proteins_expanded.fasta`, i.e. the same fetched set it screens, so any
contamination is modelled and then confirmed. The allowlist also keeps every
hmmsearch hit with no bit-score or E-value cutoff.

This script measures the damage sequence by sequence, using criteria that do not
depend on the suspect HMM:

  1. Rossmann GxGxxG motifs - NDH-2 has two, an N-terminal FAD motif near
     residue 10 and an NAD(H) motif near residue 170 (parent numbering).
  2. Identity and coverage against verified NDH-2: the parent plus the
     sequences of four crystal structures (4NWZ, 5KMR, 5NA1, 5NA4).

Verdicts are deliberately conservative: "confident" requires both motifs in
roughly the right places AND reasonable similarity to a verified NDH-2.
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import statistics as stats
import warnings
from collections import Counter
from typing import Dict, List, Optional, Tuple

warnings.filterwarnings("ignore")

MOTIF = re.compile(r"(?=(G.G..G))")
# Parent motif positions: FAD at 10-15, NAD(H) at 167-172.
FAD_MOTIF_WINDOW = (1, 80)
NAD_MOTIF_WINDOW = (100, 280)

COLUMNS = ["sequence_id", "source", "length", "n_motifs", "fad_motif_pos",
           "nad_motif_pos", "best_reference", "identity", "coverage", "verdict"]


def motif_positions(seq: str) -> List[int]:
    return [m.start() + 1 for m in MOTIF.finditer(seq)]


def in_window(positions: List[int], window: Tuple[int, int]) -> Optional[int]:
    for p in positions:
        if window[0] <= p <= window[1]:
            return p
    return None


def build_aligner():
    from Bio import Align
    from Bio.Align import substitution_matrices
    aligner = Align.PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -11
    aligner.extend_gap_score = -1
    aligner.mode = "local"      # local: homologs need not span the parent's linker
    return aligner


def compare(aligner, reference: str, query: str) -> Tuple[float, float]:
    """Return (identity over aligned columns, coverage of the shorter sequence)."""
    alignment = aligner.align(reference, query)[0]
    aligned = 0
    identical = 0
    for (rs, re_), (qs, _) in zip(alignment.aligned[0], alignment.aligned[1]):
        for k in range(re_ - rs):
            aligned += 1
            if reference[rs + k] == query[qs + k]:
                identical += 1
    if aligned == 0:
        return 0.0, 0.0
    return identical / aligned, aligned / min(len(reference), len(query))


def verdict(n_fad: Optional[int], n_nad: Optional[int],
            identity: float, coverage: float) -> str:
    both_motifs = n_fad is not None and n_nad is not None
    if both_motifs and identity >= 0.30 and coverage >= 0.55:
        return "confident_ndh2"
    if both_motifs and coverage >= 0.45:
        return "probable_ndh2"
    if not both_motifs and identity < 0.25:
        return "likely_not_ndh2"
    return "questionable"


def main():
    parser = argparse.ArgumentParser(description="Audit NDH-2 training data quality.")
    parser.add_argument("--input", required=True, help="Training protein FASTA")
    parser.add_argument("--references", required=True, help="Verified NDH-2 FASTA")
    parser.add_argument("--output", required=True, help="Per-sequence audit CSV")
    parser.add_argument("--limit", type=int, default=None)
    args = parser.parse_args()

    from Bio import SeqIO

    refs = {r.id: str(r.seq) for r in SeqIO.parse(args.references, "fasta")}
    print(f"verified references: {', '.join(refs)}")
    aligner = build_aligner()

    records = list(SeqIO.parse(args.input, "fasta"))
    if args.limit:
        records = records[:args.limit]
    print(f"auditing {len(records)} training sequences\n")

    rows: List[Dict] = []
    for i, record in enumerate(records, start=1):
        seq = str(record.seq)
        positions = motif_positions(seq)
        fad_pos = in_window(positions, FAD_MOTIF_WINDOW)
        nad_pos = in_window(positions, NAD_MOTIF_WINDOW)

        best_name, best_id, best_cov = "", 0.0, 0.0
        for name, ref in refs.items():
            identity, coverage = compare(aligner, ref, seq)
            if identity * coverage > best_id * best_cov:
                best_name, best_id, best_cov = name, identity, coverage

        source = ("strict_hmm" if "strict" in record.id.lower()
                  else "balanced" if "balanced" in record.id.lower() else "unknown")
        rows.append({
            "sequence_id": record.id, "source": source, "length": len(seq),
            "n_motifs": len(positions),
            "fad_motif_pos": fad_pos if fad_pos else "",
            "nad_motif_pos": nad_pos if nad_pos else "",
            "best_reference": best_name, "identity": round(best_id, 3),
            "coverage": round(best_cov, 3),
            "verdict": verdict(fad_pos, nad_pos, best_id, best_cov),
        })
        if i % 200 == 0:
            print(f"  {i}/{len(records)}", flush=True)

    os.makedirs(os.path.dirname(os.path.abspath(args.output)) or ".", exist_ok=True)
    with open(args.output, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)

    print(f"\n{'source':12s} {'n':>5s} " + " ".join(f"{v:>16s}" for v in
          ("confident_ndh2", "probable_ndh2", "questionable", "likely_not_ndh2")))
    for source in sorted({r["source"] for r in rows}):
        sub = [r for r in rows if r["source"] == source]
        counts = Counter(r["verdict"] for r in sub)
        print(f"{source:12s} {len(sub):5d} " + " ".join(
            f"{counts.get(v,0):16d}" for v in
            ("confident_ndh2", "probable_ndh2", "questionable", "likely_not_ndh2")))
    counts = Counter(r["verdict"] for r in rows)
    print(f"{'TOTAL':12s} {len(rows):5d} " + " ".join(
        f"{counts.get(v,0):16d}" for v in
        ("confident_ndh2", "probable_ndh2", "questionable", "likely_not_ndh2")))

    ids = [r["identity"] for r in rows]
    both = sum(1 for r in rows if r["fad_motif_pos"] != "" and r["nad_motif_pos"] != "")
    print(f"\n  identity to nearest verified NDH-2: median {stats.median(ids):.3f}")
    print(f"  carrying both Rossmann motifs in position: {both}/{len(rows)} "
          f"({100*both/len(rows):.1f}%)")
    print(f"\n  per-sequence detail -> {args.output}")


if __name__ == "__main__":
    main()
