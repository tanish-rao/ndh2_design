"""
Build holo receptors: candidate structures with FAD placed in the cofactor site.

ESMFold predicts protein only, so every candidate structure is apo - an NDH-2
with an empty flavin pocket. Docking NADH into that puts it in the cofactor's
seat rather than the substrate site: across a 30-candidate test the docked NADH
overlapped the flavin position by a median of 20 atoms at 0.4 A, and the
*parent* enzyme did the same (24 atoms at 0.2 A) despite a near-perfect site
superposition. A functional enzyme cannot be catalytically incompetent, so the
fault is the apo receptor, not the designs.

FAD is a cofactor, not a competing ligand: it stays bound through catalytic
cycles and is part of the working enzyme. Writing it into the receptor makes
the flavin pocket occupied, forcing NADH to bind where it really binds.

The reference FAD is transferred into each candidate's frame using the same
anchor superposition that locates the site (see binding_site.py). Steric
agreement with the candidate's own atoms is reported but NOT used to reject:
clash counts correlate with the superposition RMSD (r = +0.63) and no candidate
reaches zero backbone clashes, so a rigid transplant cannot distinguish a pocket
that truly cannot host FAD from one where the placement is slightly off or a
side chain would simply rotate. Treat the clash columns as a caution flag, not
a verdict.
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
import warnings
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from binding_site import (DEFAULT_ANCHOR_RADIUS_A, DEFAULT_REFERENCE_PDB,  # noqa: E402
                          SiteError, _align, load_reference)

# Protein/cofactor heavy-atom pairs closer than this are sterically incompatible.
FAD_CLASH_DISTANCE_A = 2.2
# Clash counts are RECORDED, not used to reject by default. They correlate with
# the anchor superposition RMSD (r = +0.63 over a 60-candidate sample) and no
# candidate reaches zero backbone clashes, so a rigid transplant conflates three
# things: genuine pocket incompatibility, superposition error, and side chains
# that would rotate on binding but cannot here. The purpose of the placed FAD is
# to occupy the flavin pocket so NADH cannot; an imperfect placement still does
# that. Set --max_clash_atoms to reject if you want a hard cut.
MAX_FAD_CLASH_ATOMS = 10**6

REPORT_COLUMNS = [
    "sequence_id", "status", "anchors_mapped", "site_rmsd_A",
    "fad_clash_atoms", "fad_backbone_clash_atoms", "fad_min_distance_A",
    "holo_pdb", "notes",
]

BACKBONE_ATOMS = {"N", "CA", "C", "O", "OXT"}


def superpose_reference_onto_candidate(reference, candidate_pdb: str,
                                       candidate_seq: str):
    """Return (rotation, translation, n_matched, rmsd, candidate_residues)."""
    from Bio.PDB import PDBParser, Superimposer

    chain = list(PDBParser(QUIET=True).get_structure("cand", candidate_pdb)[0])[0]
    candidate_residues = [r for r in chain if r.id[0] == " "]
    mapping, _ = _align(reference.sequence, candidate_seq)

    fixed, moving = [], []
    for index in reference.anchor_indices:
        target = mapping.get(index)
        if target is None or target >= len(candidate_residues):
            continue
        ref_res, cand_res = reference.residues[index], candidate_residues[target]
        if "CA" in ref_res and "CA" in cand_res:
            fixed.append(cand_res["CA"])
            moving.append(ref_res["CA"])
    if len(fixed) < 3:
        raise SiteError(f"only {len(fixed)} anchor CA pairs; cannot superpose")

    sup = Superimposer()
    sup.set_atoms(fixed, moving)
    rotation, translation = sup.rotran
    return rotation, translation, len(fixed), float(sup.rms), candidate_residues


def write_holo_pdb(candidate_pdb: str, fad_atoms: List[Tuple[str, str, np.ndarray]],
                   out_pdb: str, fad_resseq: int) -> None:
    """Copy the candidate's ATOM records and append FAD as HETATM."""
    os.makedirs(os.path.dirname(os.path.abspath(out_pdb)) or ".", exist_ok=True)
    serial = 0
    with open(candidate_pdb) as src, open(out_pdb, "w") as dst:
        for line in src:
            if line.startswith(("ATOM", "TER")):
                dst.write(line)
                if line.startswith("ATOM"):
                    try:
                        serial = max(serial, int(line[6:11]))
                    except ValueError:
                        pass
        for name, element, xyz in fad_atoms:
            serial += 1
            dst.write(
                "HETATM%5d %-4s FAD A%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s\n"
                % (serial, name[:4], fad_resseq, xyz[0], xyz[1], xyz[2], element[:2]))
        dst.write("END\n")


def main():
    parser = argparse.ArgumentParser(
        description="Place FAD into candidate structures to make holo receptors.")
    parser.add_argument("--input", required=True, help="Candidate FASTA")
    parser.add_argument("--structures_dir", required=True, help="Apo ESMFold PDBs")
    parser.add_argument("--out_dir", required=True, help="Directory for holo PDBs")
    parser.add_argument("--report", required=True, help="CSV of placement QC")
    parser.add_argument("--reference_pdb", default=DEFAULT_REFERENCE_PDB)
    parser.add_argument("--anchor_radius", type=float, default=DEFAULT_ANCHOR_RADIUS_A)
    parser.add_argument("--max_clash_atoms", type=int, default=MAX_FAD_CLASH_ATOMS)
    args = parser.parse_args()

    from Bio import SeqIO
    from Bio.PDB import PDBParser

    reference = load_reference(args.reference_pdb, args.anchor_radius)
    chain = list(PDBParser(QUIET=True).get_structure("ref", args.reference_pdb)[0])[0]
    fad = [r for r in chain if r.get_resname().strip() == "FAD"][0]
    fad_names = [a.get_name().strip() for a in fad]
    fad_elements = [(a.element or a.get_name().strip()[0]).strip() for a in fad]
    fad_xyz = np.asarray([a.coord for a in fad], dtype=float)
    print(f"Reference: {args.reference_pdb}  ({len(fad_xyz)} FAD atoms, "
          f"{reference.n_anchors} anchors)")

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    records = list(SeqIO.parse(args.input, "fasta"))
    rows: List[Dict] = []
    built = 0

    for i, record in enumerate(records, start=1):
        row = {c: "" for c in REPORT_COLUMNS}
        row["sequence_id"] = record.id
        apo = os.path.join(args.structures_dir, f"{record.id}.pdb")
        if not os.path.exists(apo):
            row.update(status="missing_structure", notes=f"no {apo}")
            rows.append(row)
            continue

        try:
            rotation, translation, n_matched, rmsd, residues = \
                superpose_reference_onto_candidate(reference, apo, str(record.seq))
        except SiteError as exc:
            row.update(status="superpose_failed", notes=str(exc))
            rows.append(row)
            continue

        placed = fad_xyz @ rotation + translation
        protein_xyz = np.asarray([a.coord for r in residues for a in r], dtype=float)
        distances = np.linalg.norm(placed[:, None, :] - protein_xyz[None, :, :], axis=-1)
        min_distance = float(distances.min())
        clash_atoms = int((distances.min(axis=1) < FAD_CLASH_DISTANCE_A).sum())

        # Backbone clashes are the informative subset: a backbone cannot move
        # aside to admit a cofactor, whereas a side chain usually can.
        backbone_xyz = np.asarray(
            [a.coord for r in residues for a in r
             if a.get_name().strip() in BACKBONE_ATOMS], dtype=float)
        backbone_clashes = int((np.linalg.norm(
            placed[:, None, :] - backbone_xyz[None, :, :], axis=-1
        ).min(axis=1) < FAD_CLASH_DISTANCE_A).sum()) if len(backbone_xyz) else 0

        row.update(anchors_mapped=n_matched, site_rmsd_A=round(rmsd, 2),
                   fad_clash_atoms=clash_atoms,
                   fad_backbone_clash_atoms=backbone_clashes,
                   fad_min_distance_A=round(min_distance, 2))

        if clash_atoms > args.max_clash_atoms:
            row.update(status="pocket_cannot_host_fad",
                       notes=f"{clash_atoms} FAD atoms clash with backbone/side chains")
            rows.append(row)
            continue

        holo = out_dir / f"{record.id}.pdb"
        last_resseq = max((r.id[1] for r in residues), default=0)
        write_holo_pdb(apo, list(zip(fad_names, fad_elements, placed)),
                       str(holo), last_resseq + 1)
        row.update(status="ok", holo_pdb=str(holo))
        rows.append(row)
        built += 1

        if i % 100 == 0 or i == len(records):
            print(f"  {i}/{len(records)} processed, {built} holo receptors written",
                  flush=True)

    os.makedirs(os.path.dirname(os.path.abspath(args.report)) or ".", exist_ok=True)
    with open(args.report, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=REPORT_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)

    from collections import Counter
    counts = Counter(r["status"] for r in rows)
    print(f"\nHolo receptor construction:")
    print(f"  Input:  {len(records)}")
    print(f"  Built:  {built}")
    for status, n in sorted(counts.items()):
        print(f"    {status:24s} {n}")
    clashes = [int(r["fad_clash_atoms"]) for r in rows if r["fad_clash_atoms"] != ""]
    if clashes:
        import statistics as st
        print(f"  FAD-protein clashing atoms: median {st.median(clashes):.0f}, "
              f"max {max(clashes)}")
    print(f"  Report: {args.report}")


if __name__ == "__main__":
    main()
