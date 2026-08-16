"""
Tier 7 (replacement): catalytic geometry of the hydride transfer step.

NDH-2 oxidises NADH by moving a hydride from the nicotinamide C4 of NADH to the
isoalloxazine N5 of FAD. A hydride does not travel: the donor and acceptor atoms
must be in van der Waals contact, roughly 3-4 A apart, with the two ring systems
stacked face to face. A design that binds NADH tightly but parks its C4 nine
Angstroms from where the flavin sits cannot catalyse the reaction, whatever its
docking score says.

This replaces the DFT tier, which computed the HOMO-LUMO gap of a ~200-atom
protein cluster at 76 core-hours per candidate. That quantity is dominated by
whichever side chain is easiest to oxidise and has no term in the rate equation
for this reaction; see TIER7_REBUILD.md section 4. The geometry below costs
seconds per candidate and every rejection has a mechanistic reason.

Method
------
1. Locate the candidate's cofactor site by mapping the reference anchors
   (binding_site.py) and superposing them onto the candidate.
2. Apply that transform to the reference FAD, placing the flavin where it would
   sit in this candidate.
3. Rebuild the docked NADH pose from its Tier 6 template so bond orders are
   right, and identify the nicotinamide C4 - the sp3 ring carbon bearing two
   hydrogens, which is the atom the hydride leaves from.
4. Report the C4...N5 distance, the angle between the two ring planes, and
   whether the docked NADH overlaps the flavin's own position.

The overlap check matters: NADH was docked into a box centred on the flavin site
with no FAD present, so a pose can occupy the cofactor's place. In the real
enzyme FAD is permanently bound, so such a pose is not physical.
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
import warnings
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

warnings.filterwarnings("ignore")

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_HERE, "..", "tier6_docking"))
sys.path.insert(0, os.path.join(_HERE, "..", "tier7_dft"))

from binding_site import (DEFAULT_ANCHOR_RADIUS_A, DEFAULT_REFERENCE_PDB,  # noqa: E402
                          SiteError, _align, load_reference)
from qm_region import load_ligand_pose  # noqa: E402

# Hydride transfer needs van der Waals contact between donor and acceptor.
MAX_HYDRIDE_DISTANCE_A = 4.5
IDEAL_HYDRIDE_DISTANCE_A = 3.5
# Face-to-face stacking; beyond this the orbitals do not overlap productively.
MAX_RING_ANGLE_DEG = 40.0
# A docked atom closer than this to a flavin atom is occupying its space.
CLASH_DISTANCE_A = 2.0

ISOALLOXAZINE_ATOMS = {
    "N1", "C2", "O2", "N3", "C4", "O4", "C4X", "N5", "C5X", "C6", "C7",
    "C7M", "C8", "C8M", "C9", "C9A", "N10", "C10",
}

GEOMETRY_COLUMNS = [
    "sequence_id", "status", "passed", "c4_n5_distance_A", "ring_angle_deg",
    "flavin_clash_atoms", "flavin_min_distance_A", "anchors_mapped",
    "site_rmsd_A", "notes",
]


@dataclass
class GeometryResult:
    sequence_id: str
    status: str = "ok"
    c4_n5_distance_A: Optional[float] = None
    ring_angle_deg: Optional[float] = None
    flavin_clash_atoms: Optional[int] = None
    flavin_min_distance_A: Optional[float] = None
    anchors_mapped: Optional[int] = None
    site_rmsd_A: Optional[float] = None
    passed: bool = False
    notes: str = ""

    def as_row(self) -> Dict:
        def r(v, n=2):
            return "" if v is None else (round(v, n) if isinstance(v, float) else v)
        return {
            "sequence_id": self.sequence_id, "status": self.status,
            "passed": self.passed, "c4_n5_distance_A": r(self.c4_n5_distance_A),
            "ring_angle_deg": r(self.ring_angle_deg, 1),
            "flavin_clash_atoms": r(self.flavin_clash_atoms),
            "flavin_min_distance_A": r(self.flavin_min_distance_A),
            "anchors_mapped": r(self.anchors_mapped),
            "site_rmsd_A": r(self.site_rmsd_A), "notes": self.notes,
        }


def _ring_normal(coords: np.ndarray) -> np.ndarray:
    """Best-fit plane normal for a set of ring atoms, via SVD."""
    centred = coords - coords.mean(axis=0)
    _, _, vh = np.linalg.svd(centred)
    return vh[2] / np.linalg.norm(vh[2])


def find_nicotinamide_c4(mol) -> Optional[int]:
    """
    Index of the nicotinamide C4 in a reconstructed NADH molecule.

    In the reduced 1,4-dihydronicotinamide ring, C4 is the single sp3 carbon
    carrying two hydrogens - it is exactly the position that gained the hydride
    and the one that will give it up. If NADH has been mis-perceived as
    oxidised NAD+, no such atom exists and this returns None, which is the
    correct outcome: an oxidised cofactor has no hydride to donate.
    """
    from rdkit import Chem

    pattern = Chem.MolFromSmarts("[#6]1~[#6]~[#6]~[#7]~[#6]~[#6]1")
    for match in mol.GetSubstructMatches(pattern):
        ring = set(match)
        # The ring must carry a carboxamide, which distinguishes nicotinamide
        # from the adenine's six-membered ring.
        has_amide = False
        for index in ring:
            for nb in mol.GetAtomWithIdx(index).GetNeighbors():
                if nb.GetIdx() in ring or nb.GetSymbol() != "C":
                    continue
                syms = {x.GetSymbol() for x in nb.GetNeighbors()}
                if "O" in syms and "N" in syms:
                    has_amide = True
        if not has_amide:
            continue
        for index in ring:
            atom = mol.GetAtomWithIdx(index)
            if atom.GetSymbol() != "C":
                continue
            n_h = sum(1 for nb in atom.GetNeighbors() if nb.GetAtomicNum() == 1)
            if n_h == 2 and atom.GetHybridization() == Chem.HybridizationType.SP3:
                return index
    return None


def nicotinamide_ring_atoms(mol, c4_index: int) -> List[int]:
    from rdkit import Chem
    pattern = Chem.MolFromSmarts("[#6]1~[#6]~[#6]~[#7]~[#6]~[#6]1")
    for match in mol.GetSubstructMatches(pattern):
        if c4_index in match:
            return list(match)
    return []


def superpose_reference(reference, candidate_pdb: str, candidate_seq: str):
    """
    Superpose the reference anchors onto the candidate and return the transform.

    Returns (rotation, translation, n_matched, rmsd) such that
    `reference_coords @ rotation + translation` lands in the candidate's frame.
    """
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
            fixed.append(cand_res["CA"])     # target frame
            moving.append(ref_res["CA"])     # moved onto it
    if len(fixed) < 3:
        raise SiteError(f"only {len(fixed)} anchor CA pairs; cannot superpose")

    sup = Superimposer()
    sup.set_atoms(fixed, moving)
    rotation, translation = sup.rotran
    return rotation, translation, len(fixed), float(sup.rms)


def evaluate(
    reference,
    reference_flavin: Dict[str, np.ndarray],
    seq_id: str,
    candidate_pdb: str,
    candidate_seq: str,
    nadh_pose: str,
    nadh_template: str,
    max_distance: float = MAX_HYDRIDE_DISTANCE_A,
    max_angle: float = MAX_RING_ANGLE_DEG,
) -> GeometryResult:
    result = GeometryResult(sequence_id=seq_id)

    try:
        rotation, translation, n_matched, rmsd = superpose_reference(
            reference, candidate_pdb, candidate_seq)
    except SiteError as exc:
        result.status, result.notes = "site_error", str(exc)
        return result
    result.anchors_mapped, result.site_rmsd_A = n_matched, rmsd

    # Place the reference flavin in this candidate's frame.
    n5 = reference_flavin["N5"] @ rotation + translation
    ring_ref = reference_flavin["ring"] @ rotation + translation
    fad_all = reference_flavin["all"] @ rotation + translation

    try:
        mol, _ = load_ligand_pose(nadh_pose, nadh_template, model=1)
    except Exception as exc:                       # noqa: BLE001
        result.status, result.notes = "pose_error", str(exc)[:150]
        return result

    c4 = find_nicotinamide_c4(mol)
    if c4 is None:
        result.status = "no_c4"
        result.notes = "no sp3 CH2 in the nicotinamide ring; cofactor not reduced?"
        return result

    conformer = mol.GetConformer()
    c4_xyz = np.asarray(list(conformer.GetAtomPosition(c4)))
    result.c4_n5_distance_A = float(np.linalg.norm(c4_xyz - n5))

    ring_indices = nicotinamide_ring_atoms(mol, c4)
    if len(ring_indices) >= 5:
        ring_xyz = np.asarray([list(conformer.GetAtomPosition(i)) for i in ring_indices])
        angle = np.degrees(np.arccos(np.clip(
            abs(float(np.dot(_ring_normal(ring_xyz), _ring_normal(ring_ref)))), 0, 1)))
        result.ring_angle_deg = float(angle)

    # Does the docked pose sit where the flavin belongs?
    ligand_xyz = np.asarray([list(conformer.GetAtomPosition(a.GetIdx()))
                             for a in mol.GetAtoms() if a.GetAtomicNum() > 1])
    distances = np.linalg.norm(ligand_xyz[:, None, :] - fad_all[None, :, :], axis=-1)
    result.flavin_min_distance_A = float(distances.min())
    result.flavin_clash_atoms = int((distances.min(axis=1) < CLASH_DISTANCE_A).sum())

    reasons = []
    if result.c4_n5_distance_A > max_distance:
        reasons.append(f"C4-N5 {result.c4_n5_distance_A:.1f} A > {max_distance} A")
    if result.ring_angle_deg is not None and result.ring_angle_deg > max_angle:
        reasons.append(f"ring angle {result.ring_angle_deg:.0f} deg > {max_angle} deg")
    if result.flavin_clash_atoms and result.flavin_clash_atoms > 0:
        reasons.append(f"{result.flavin_clash_atoms} atoms overlap the flavin site")

    result.passed = not reasons
    result.notes = "; ".join(reasons)
    return result


def main():
    parser = argparse.ArgumentParser(
        description="Filter candidates by hydride-transfer geometry.")
    parser.add_argument("--input", required=True, help="Candidate FASTA")
    parser.add_argument("--structures_dir", required=True)
    parser.add_argument("--docking_dir", required=True,
                        help="Tier 6 work dir (chunk_* subdirectories are searched)")
    parser.add_argument("--output", required=True, help="FASTA of candidates that pass")
    parser.add_argument("--scores_file", required=True)
    parser.add_argument("--reference_pdb", default=DEFAULT_REFERENCE_PDB)
    parser.add_argument("--anchor_radius", type=float, default=DEFAULT_ANCHOR_RADIUS_A)
    parser.add_argument("--nadh_template", default=None,
                        help="nadh.sdf from Tier 6 (searched under --docking_dir)")
    parser.add_argument("--max_distance", type=float, default=MAX_HYDRIDE_DISTANCE_A)
    parser.add_argument("--max_angle", type=float, default=MAX_RING_ANGLE_DEG)
    args = parser.parse_args()

    from Bio import SeqIO
    from Bio.PDB import PDBParser
    from pathlib import Path

    reference = load_reference(args.reference_pdb, args.anchor_radius)
    chain = list(PDBParser(QUIET=True).get_structure(
        "ref", args.reference_pdb)[0])[0]
    fad = [r for r in chain if r.get_resname().strip() == "FAD"][0]
    flavin = {
        "N5": np.asarray(fad["N5"].coord, dtype=float),
        "ring": np.asarray([a.coord for a in fad
                            if a.get_name().strip() in ISOALLOXAZINE_ATOMS], dtype=float),
        "all": np.asarray([a.coord for a in fad], dtype=float),
    }
    print(f"Reference flavin N5 at {np.round(flavin['N5'], 2)} "
          f"({len(flavin['ring'])} isoalloxazine atoms)")

    template = args.nadh_template
    if not template:
        hits = list(Path(args.docking_dir).rglob("nadh.sdf"))
        template = str(hits[0]) if hits else None
    if not template or not os.path.exists(template):
        raise SystemExit("Could not find nadh.sdf; pass --nadh_template")
    print(f"NADH template: {template}")

    records = list(SeqIO.parse(args.input, "fasta"))
    rows, passed = [], []
    for i, record in enumerate(records, start=1):
        pdb = os.path.join(args.structures_dir, f"{record.id}.pdb")
        poses = list(Path(args.docking_dir).rglob(f"{record.id}_nadh_out.pdbqt"))
        if not os.path.exists(pdb) or not poses:
            rows.append(GeometryResult(record.id, status="missing_input",
                                       notes="structure or NADH pose not found").as_row())
            continue
        res = evaluate(reference, flavin, record.id, pdb, str(record.seq),
                       str(poses[0]), template, args.max_distance, args.max_angle)
        rows.append(res.as_row())
        if res.passed:
            passed.append(record)
        if i % 50 == 0 or i == len(records):
            print(f"  {i}/{len(records)} evaluated", flush=True)

    SeqIO.write(passed, args.output, "fasta")
    os.makedirs(os.path.dirname(os.path.abspath(args.scores_file)) or ".", exist_ok=True)
    with open(args.scores_file, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=GEOMETRY_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)

    from collections import Counter
    counts = Counter(r["status"] for r in rows)
    print(f"\nHydride geometry filter (C4-N5 <= {args.max_distance} A, "
          f"ring angle <= {args.max_angle} deg, no flavin overlap):")
    print(f"  Input:  {len(records)}")
    print(f"  Passed: {len(passed)}")
    for status, n in sorted(counts.items()):
        print(f"    {status:18s} {n}")
    print(f"  Scores: {args.scores_file}")


if __name__ == "__main__":
    main()
