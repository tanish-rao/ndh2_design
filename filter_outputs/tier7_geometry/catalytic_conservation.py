"""
Score designs by conservation of the catalytic contact residues.

Every metric used so far assesses GEOMETRY - pLDDT, ligand_iptm, C4->N5 distance.
None assesses CHEMISTRY. A design can fold correctly, place FAD and NADH in
perfect catalytic geometry, and still have replaced the conserved active-site
glutamate with a leucine. No structural confidence measure would flag that.

This uses the Boltz co-folded complexes already on disk:

  1. In each VERIFIED enzyme (parent + the 4NWZ/5KMR/5NA1 crystal sequences),
     find residues contacting FAD or NADH.
  2. Map them to parent numbering by pairwise alignment. Positions in contact in
     most verified enzymes are the "core catalytic positions".
  3. For each design, read the residue at each aligned core position and ask
     whether it is identical, chemically similar, or a substitution.

Orthogonal to everything else measured: it asks what the site is made of, not
where it sits.
"""
from __future__ import annotations

import argparse
import csv
import glob
import os
import sys
import warnings
from collections import Counter, defaultdict
from typing import Dict, List, Optional, Tuple

import numpy as np

warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "tier6_docking"))
from binding_site import _align  # noqa: E402

CONTACT_A = 4.5
# Broad chemical classes; a substitution within a class is far less likely to
# abolish function than one across classes.
CLASS = {}
for group, members in {
    "hydrophobic": "AVLIMC", "aromatic": "FWY", "polar": "STNQ",
    "acidic": "DE", "basic": "KRH", "special": "GP",
}.items():
    for aa in members:
        CLASS[aa] = group

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}

COLUMNS = ["sequence_id", "n_core_positions", "identical", "similar",
           "substituted", "conservation_score", "substitutions"]


def complex_contacts(pdb: str) -> Tuple[List[int], str]:
    """Residue indices (0-based, in chain order) contacting any ligand, plus sequence."""
    from Bio.PDB import PDBParser
    model = PDBParser(QUIET=True).get_structure("c", pdb)[0]
    protein = [r for r in model["A"] if r.id[0] == " "]
    sequence = "".join(THREE_TO_ONE.get(r.get_resname().strip(), "X") for r in protein)

    ligand_xyz = []
    for chain in model:
        if chain.id == "A":
            continue
        for residue in chain:
            ligand_xyz.extend([a.coord for a in residue])
    if not ligand_xyz:
        return [], sequence
    ligand = np.asarray(ligand_xyz, dtype=float)

    contacts = []
    for index, residue in enumerate(protein):
        coords = np.asarray([a.coord for a in residue], dtype=float)
        if coords.size and np.linalg.norm(
                coords[:, None, :] - ligand[None, :, :], axis=-1).min() <= CONTACT_A:
            contacts.append(index)
    return contacts, sequence


def find(pattern: str) -> Optional[str]:
    hits = glob.glob(pattern, recursive=True)
    return hits[0] if hits else None


def main():
    ap = argparse.ArgumentParser(description="Catalytic contact-residue conservation.")
    ap.add_argument("--complexes", required=True, help="Glob for co-folded model PDBs")
    ap.add_argument("--references", nargs="+", required=True,
                    help="IDs of verified enzymes among the complexes")
    ap.add_argument("--parent_id", default="ctrl_parent")
    ap.add_argument("--min_reference_support", type=int, default=3)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    all_pdbs = {os.path.basename(p).replace("_model_0.pdb", ""): p
                for p in glob.glob(args.complexes, recursive=True)}
    parent_pdb = all_pdbs.get(args.parent_id)
    if parent_pdb is None:
        raise SystemExit(f"parent complex {args.parent_id} not found")
    _, parent_seq = complex_contacts(parent_pdb)
    print(f"parent reference: {args.parent_id} ({len(parent_seq)} aa)")

    # --- core catalytic positions, in parent numbering
    support: Counter = Counter()
    for ref_id in args.references:
        pdb = all_pdbs.get(ref_id)
        if pdb is None:
            print(f"  warning: reference {ref_id} not found"); continue
        contacts, seq = complex_contacts(pdb)
        mapping, ident = _align(parent_seq, seq)          # parent idx -> ref idx
        reverse = {v: k for k, v in mapping.items()}
        mapped = [reverse[c] for c in contacts if c in reverse]
        support.update(mapped)
        print(f"  {ref_id:22s} {len(contacts):3d} contacts, {len(mapped):3d} mapped "
              f"(identity to parent {ident:.2f})")

    core = sorted(p for p, n in support.items() if n >= args.min_reference_support)
    print(f"\ncore catalytic positions (contact in >= {args.min_reference_support} "
          f"references): {len(core)}")
    print("  parent residues: " + ", ".join(f"{parent_seq[p]}{p+1}" for p in core[:24])
          + (" ..." if len(core) > 24 else ""))

    # --- score every design
    rows: List[Dict] = []
    designs = {k: v for k, v in all_pdbs.items() if k.startswith("cand_")}
    for i, (seq_id, pdb) in enumerate(sorted(designs.items()), start=1):
        _, seq = complex_contacts(pdb)
        mapping, _ = _align(parent_seq, seq)
        identical = similar = substituted = 0
        subs = []
        for pos in core:
            target = mapping.get(pos)
            if target is None or target >= len(seq):
                substituted += 1
                subs.append(f"{parent_seq[pos]}{pos+1}-")
                continue
            parent_aa, design_aa = parent_seq[pos], seq[target]
            if parent_aa == design_aa:
                identical += 1
            elif CLASS.get(parent_aa) == CLASS.get(design_aa):
                similar += 1
            else:
                substituted += 1
                subs.append(f"{parent_aa}{pos+1}{design_aa}")
        total = len(core)
        rows.append({
            "sequence_id": seq_id, "n_core_positions": total,
            "identical": identical, "similar": similar, "substituted": substituted,
            "conservation_score": round((identical + 0.5 * similar) / total, 3),
            "substitutions": ";".join(subs[:12]),
        })
        if i % 100 == 0:
            print(f"  scored {i}/{len(designs)}", flush=True)

    os.makedirs(os.path.dirname(os.path.abspath(args.output)) or ".", exist_ok=True)
    with open(args.output, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS)
        w.writeheader(); w.writerows(rows)

    import statistics as st
    scores = [r["conservation_score"] for r in rows]
    print(f"\nconservation score over {len(rows)} designs:")
    print(f"  min {min(scores):.3f}  median {st.median(scores):.3f}  max {max(scores):.3f}")
    for t in (0.5, 0.6, 0.7, 0.8):
        print(f"    >= {t:.1f}: {sum(1 for s in scores if s >= t):4d}")
    # which core positions are most often lost
    lost: Counter = Counter()
    for r in rows:
        for s in r["substitutions"].split(";"):
            if s:
                lost[s[:-1] if s.endswith("-") else s[:len(s)-1]] += 1
    print("\n  most frequently substituted core positions:")
    for pos, n in lost.most_common(10):
        print(f"    {pos:>8s}  lost in {n} designs")
    print(f"\n  -> {args.output}")


if __name__ == "__main__":
    main()
