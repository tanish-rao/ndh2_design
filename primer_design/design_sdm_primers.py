"""
Design site-directed mutagenesis primers for the NDH-2 point-mutation panel.

IMPORTANT - read before ordering oligos
---------------------------------------
Primers must match the DNA of the construct you actually hold. This script
defaults to the NATIVE Lactiplantibacillus plantarum WCFS1 ndh2 CDS
(EMBL AL935263 / CCC78476.1), which translates exactly to
parent_info/parent_enzyme.fasta.

If your expression construct is a CODON-OPTIMISED synthetic gene - which is
usual for heterologous expression in E. coli - the nucleotide sequence will
differ substantially even though the protein is identical, and primers designed
against the native gene WILL NOT ANNEAL. Supply your own template with
--template in that case.

Design rules (QuikChange-style complementary pairs)
---------------------------------------------------
  * mutation centred, with >= 10-12 matching bases flanking each side
  * length 25-45 nt
  * Tm >= 78 C by the standard QuikChange formula:
        Tm = 81.5 + 0.41*(%GC) - 675/N - %mismatch
  * GC content >= 40%
  * terminates in G or C ("GC clamp") where achievable
  * new codon chosen for high E. coli usage, and maximally different from the
    original codon so screening by sequencing is unambiguous

For each mutation the script reports the forward and reverse primers, their
length, Tm and GC%, the codon change, and - where one can be introduced
silently - a diagnostic restriction-site gain or loss for cheap screening.
"""
from __future__ import annotations

import argparse
import csv
import os
import re
from typing import Dict, List, Optional, Tuple

# High-usage E. coli codons, most-preferred first.
ECOLI_CODONS: Dict[str, List[str]] = {
    "A": ["GCG", "GCC", "GCA"], "C": ["TGC", "TGT"], "D": ["GAT", "GAC"],
    "E": ["GAA", "GAG"], "F": ["TTT", "TTC"], "G": ["GGC", "GGT"],
    "H": ["CAT", "CAC"], "I": ["ATT", "ATC"], "K": ["AAA", "AAG"],
    "L": ["CTG", "TTA"], "M": ["ATG"], "N": ["AAC", "AAT"],
    "P": ["CCG", "CCA"], "Q": ["CAG", "CAA"], "R": ["CGT", "CGC"],
    "S": ["AGC", "TCT"], "T": ["ACC", "ACG"], "V": ["GTG", "GTT"],
    "W": ["TGG"], "Y": ["TAT", "TAC"],
}

COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def gc_percent(seq: str) -> float:
    return 100.0 * sum(1 for c in seq.upper() if c in "GC") / max(len(seq), 1)


def quikchange_tm(seq: str, n_mismatch: int) -> float:
    """Tm = 81.5 + 0.41(%GC) - 675/N - %mismatch (QuikChange convention)."""
    n = len(seq)
    return 81.5 + 0.41 * gc_percent(seq) - 675.0 / n - (100.0 * n_mismatch / n)


def choose_codon(target_aa: str, original_codon: str) -> str:
    """Prefer a high-usage codon that differs from the original as much as possible."""
    options = ECOLI_CODONS.get(target_aa)
    if not options:
        raise ValueError(f"no codon table entry for {target_aa}")
    def differences(codon: str) -> int:
        return sum(1 for a, b in zip(codon, original_codon) if a != b)
    return sorted(options, key=lambda c: (-differences(c), options.index(c)))[0]


def design_pair(template: str, codon_index: int, new_codon: str,
                min_flank: int = 12, max_len: int = 45) -> Optional[Dict]:
    """Grow a centred primer until Tm and GC criteria are met."""
    start = codon_index * 3
    n_mismatch = sum(1 for a, b in zip(template[start:start + 3], new_codon) if a != b)
    best = None
    for flank in range(min_flank, (max_len - 3) // 2 + 1):
        left, right = start - flank, start + 3 + flank
        if left < 0 or right > len(template):
            break
        seq = template[left:start] + new_codon + template[start + 3:right]
        tm, gc = quikchange_tm(seq, n_mismatch), gc_percent(seq)
        clamp = seq[0].upper() in "GC" and seq[-1].upper() in "GC"
        ok = tm >= 78.0 and gc >= 40.0 and len(seq) <= max_len
        cand = {"forward": seq.upper(), "reverse": revcomp(seq).upper(),
                "length": len(seq), "tm": round(tm, 1), "gc": round(gc, 1),
                "gc_clamp": clamp, "meets_criteria": ok, "n_mismatch": n_mismatch}
        if best is None or (ok and not best["meets_criteria"]) or \
           (ok == best["meets_criteria"] and clamp and not best["gc_clamp"]):
            best = cand
        if ok and clamp:
            return cand
    return best


# A few common 6-cutters, for silent screening markers.
ENZYMES = {"EcoRI": "GAATTC", "BamHI": "GGATCC", "HindIII": "AAGCTT",
           "PstI": "CTGCAG", "XhoI": "CTCGAG", "SalI": "GTCGAC",
           "NcoI": "CCATGG", "KpnI": "GGTACC", "SacI": "GAGCTC",
           "NheI": "GCTAGC", "BglII": "AGATCT", "SphI": "GCATGC"}


def site_changes(before: str, after: str) -> str:
    gained, lost = [], []
    for name, site in ENZYMES.items():
        b, a = before.upper().count(site), after.upper().count(site)
        if a > b:
            gained.append(name)
        elif b > a:
            lost.append(name)
    parts = []
    if gained:
        parts.append("gain " + "/".join(gained))
    if lost:
        parts.append("lose " + "/".join(lost))
    return "; ".join(parts)


def main():
    ap = argparse.ArgumentParser(description="SDM primers for the NDH-2 panel.")
    ap.add_argument("--template", default="primer_design/parent_cds_native.fasta",
                    help="CDS of the construct you actually hold")
    ap.add_argument("--mutations", nargs="+", required=True,
                    help="e.g. A354G E174A G167A")
    ap.add_argument("--output", default="primer_design/sdm_primers.csv")
    ap.add_argument("--min_flank", type=int, default=12)
    args = ap.parse_args()

    from Bio import SeqIO
    from Bio.Seq import Seq

    record = next(SeqIO.parse(args.template, "fasta"))
    dna = str(record.seq).upper()
    protein = str(Seq(dna).translate()).rstrip("*")
    print(f"template: {args.template}")
    print(f"  {len(dna)} nt -> {len(protein)} aa\n")

    rows: List[Dict] = []
    for mutation in args.mutations:
        m = re.fullmatch(r"([A-Z])(\d+)([A-Z])", mutation)
        if not m:
            print(f"  {mutation}: cannot parse"); continue
        wt_aa, position, new_aa = m.group(1), int(m.group(2)), m.group(3)
        index = position - 1
        if index >= len(protein):
            print(f"  {mutation}: position beyond template"); continue
        if protein[index] != wt_aa:
            print(f"  {mutation}: template has {protein[index]}{position}, not {wt_aa} — SKIPPED")
            continue
        original = dna[index * 3:index * 3 + 3]
        new_codon = choose_codon(new_aa, original)
        pair = design_pair(dna, index, new_codon, args.min_flank)
        if pair is None:
            print(f"  {mutation}: could not design"); continue
        mutated = dna[:index * 3] + new_codon + dna[index * 3 + 3:]
        window = slice(max(0, index * 3 - 30), min(len(dna), index * 3 + 33))
        marker = site_changes(dna[window], mutated[window])
        rows.append({
            "mutation": mutation, "codon_change": f"{original}->{new_codon}",
            "forward_primer": pair["forward"], "reverse_primer": pair["reverse"],
            "length_nt": pair["length"], "tm_C": pair["tm"], "gc_pct": pair["gc"],
            "gc_clamp": pair["gc_clamp"], "meets_criteria": pair["meets_criteria"],
            "screening_marker": marker or "-",
        })

    if not rows:
        raise SystemExit("no primers designed")
    os.makedirs(os.path.dirname(os.path.abspath(args.output)) or ".", exist_ok=True)
    with open(args.output, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)

    for r in rows:
        flag = "" if r["meets_criteria"] else "   ** review: Tm/GC below target **"
        print(f"{r['mutation']:>7s}  {r['codon_change']:>12s}  "
              f"{r['length_nt']:2d} nt  Tm {r['tm_C']:5.1f} C  GC {r['gc_pct']:4.1f}%"
              f"  {'clamp' if r['gc_clamp'] else '     '}{flag}")
        print(f"         F  5'-{r['forward_primer']}-3'")
        print(f"         R  5'-{r['reverse_primer']}-3'")
        if r["screening_marker"] != "-":
            print(f"         screening: {r['screening_marker']}")
        print()
    print(f"-> {args.output}")


if __name__ == "__main__":
    main()
