"""
Binding-site location for Tier 6 docking.

Replaces the previous box definition, which centred a 25 A cube on the
geometric centre of the whole protein. For NDH-2 that point is not the active
site: in the parent holo structure the flavin sits 16.5 A from the protein
centroid, so a +-12.5 A box centred there cannot contain it. Docking was
therefore blind, and 16 of 128 candidates returned positive (clashing)
energies that were nonetheless recorded as scores.

The site is instead located from a reference structure in which FAD is
present, by mapping the reference's cofactor-binding residues onto each
candidate through a pairwise sequence alignment. Those residues are the two
dinucleotide-binding (Rossmann) motifs and their surroundings; their centroid
in the reference coincides with the isoalloxazine ring to within 0.8 A, so the
same centroid computed on a candidate marks that candidate's flavin site.

The quality of the mapping is reported alongside the centre, so a candidate
whose site is not recognisable can be excluded rather than silently docked
against an arbitrary point.
"""
from __future__ import annotations

import json
import os
import warnings
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

warnings.filterwarnings("ignore")

# Isoalloxazine (flavin) ring atom names in a standard FAD residue.
ISOALLOXAZINE_ATOMS = {
    "N1", "C2", "O2", "N3", "C4", "O4", "C4X", "N5", "C5X", "C6", "C7",
    "C7M", "C8", "C8M", "C9", "C9A", "N10", "C10",
}

DEFAULT_REFERENCE_PDB = "parent_info/holo_ndh2_s_aureus_insp.pdb"

# Radius around the isoalloxazine used to pick reference anchor residues.
DEFAULT_ANCHOR_RADIUS_A = 10.0

# Docking box edge per ligand. FAD and NADH are extended dinucleotides that
# reach ~17 A from the flavin centre; DHNA is a small bicyclic.
DEFAULT_BOX_SIZE_A: Dict[str, float] = {"nadh": 30.0, "dhna": 24.0, "fad": 34.0}


class SiteError(RuntimeError):
    pass


@dataclass
class SiteResult:
    """Located site plus the evidence for trusting it."""
    center: Tuple[float, float, float]
    n_anchors_mapped: int
    n_anchors_total: int
    anchor_rog_A: float
    superposition_rmsd_A: Optional[float]
    identity_to_reference: float
    status: str = "ok"
    notes: str = ""

    @property
    def fraction_mapped(self) -> float:
        return self.n_anchors_mapped / self.n_anchors_total if self.n_anchors_total else 0.0

    def as_row(self) -> Dict:
        return {
            "site_x": round(self.center[0], 3),
            "site_y": round(self.center[1], 3),
            "site_z": round(self.center[2], 3),
            "site_status": self.status,
            "anchors_mapped": self.n_anchors_mapped,
            "anchors_total": self.n_anchors_total,
            "anchor_fraction": round(self.fraction_mapped, 3),
            "anchor_rog_A": round(self.anchor_rog_A, 2),
            "site_rmsd_A": ("" if self.superposition_rmsd_A is None
                            else round(self.superposition_rmsd_A, 2)),
            "identity_to_reference": round(self.identity_to_reference, 3),
            "site_notes": self.notes,
        }


@dataclass
class SiteReference:
    """Reference structure with FAD bound, from which the site is defined."""
    residues: List = field(repr=False)
    sequence: str = field(repr=False)
    anchor_indices: List[int] = field(repr=False)
    flavin_center: np.ndarray = field(repr=False)
    anchor_centroid: np.ndarray = field(repr=False)
    path: str = ""

    @property
    def n_anchors(self) -> int:
        return len(self.anchor_indices)


def _three_to_one(resname: str) -> str:
    from Bio.PDB.Polypeptide import three_to_one
    try:
        return three_to_one(resname)
    except Exception:
        return "X"


def load_reference(pdb_path: str = DEFAULT_REFERENCE_PDB,
                   anchor_radius: float = DEFAULT_ANCHOR_RADIUS_A,
                   ligand_resname: str = "FAD") -> SiteReference:
    """
    Build the site reference from a holo structure containing FAD.

    Anchors are the protein residues within `anchor_radius` of the
    isoalloxazine ring, i.e. the redox-active end of the cofactor.
    """
    from Bio.PDB import PDBParser

    if not os.path.exists(pdb_path):
        raise SiteError(f"Reference structure not found: {pdb_path}")

    chain = list(PDBParser(QUIET=True).get_structure("ref", pdb_path)[0])[0]
    residues = [r for r in chain if r.id[0] == " "]
    ligands = [r for r in chain if r.get_resname().strip() == ligand_resname]
    if not residues:
        raise SiteError(f"No protein residues in {pdb_path}")
    if not ligands:
        raise SiteError(f"No {ligand_resname} found in {pdb_path}; "
                        "the reference must have the cofactor bound")

    ligand = ligands[0]
    ring = np.asarray([a.coord for a in ligand
                       if a.get_name().strip() in ISOALLOXAZINE_ATOMS], dtype=float)
    if len(ring) < 10:
        # Fall back to the whole cofactor if ring atom naming is unusual.
        ring = np.asarray([a.coord for a in ligand], dtype=float)
    flavin_center = ring.mean(axis=0)

    anchor_indices = []
    for index, residue in enumerate(residues):
        coords = np.asarray([a.coord for a in residue], dtype=float)
        if coords.size and float(np.linalg.norm(coords - flavin_center, axis=1).min()) <= anchor_radius:
            anchor_indices.append(index)
    if len(anchor_indices) < 8:
        raise SiteError(
            f"Only {len(anchor_indices)} anchor residues within {anchor_radius} A "
            "of the flavin; check the reference structure")

    anchor_xyz = np.asarray([a.coord for i in anchor_indices for a in residues[i]], dtype=float)
    sequence = "".join(_three_to_one(r.get_resname()) for r in residues)

    return SiteReference(
        residues=residues, sequence=sequence, anchor_indices=anchor_indices,
        flavin_center=flavin_center, anchor_centroid=anchor_xyz.mean(axis=0),
        path=pdb_path)


def _align(reference_seq: str, candidate_seq: str) -> Tuple[Dict[int, int], float]:
    """Global pairwise alignment; returns reference->candidate index map and identity."""
    from Bio import Align
    from Bio.Align import substitution_matrices

    aligner = Align.PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -11
    aligner.extend_gap_score = -1
    aligner.mode = "global"

    alignment = aligner.align(reference_seq, candidate_seq)[0]
    mapping: Dict[int, int] = {}
    for (ref_start, ref_end), (cand_start, _) in zip(alignment.aligned[0], alignment.aligned[1]):
        for offset in range(ref_end - ref_start):
            mapping[ref_start + offset] = cand_start + offset

    if not mapping:
        return {}, 0.0
    identical = sum(1 for i, j in mapping.items()
                    if reference_seq[i] == candidate_seq[j])
    return mapping, identical / len(mapping)


def locate_site(
    reference: SiteReference,
    candidate_pdb: str,
    candidate_seq: str,
    min_anchor_fraction: float = 0.6,
    max_anchor_rog: float = 18.0,
    compute_rmsd: bool = True,
) -> SiteResult:
    """
    Locate the flavin site in a candidate structure.

    The centre is the centroid of the candidate residues that align to the
    reference's anchor residues. Two independent checks are reported:

      * `anchor_rog_A` - how tightly those residues cluster in the candidate.
        In the reference this is ~9 A; a large value means the residues that
        should line one pocket are scattered, so there is no single site.
      * `site_rmsd_A` - CA RMSD after superposing the reference anchors onto
        their candidate counterparts. This measures whether the site has the
        right three-dimensional arrangement, not merely the right residues.

    A candidate failing `min_anchor_fraction` or `max_anchor_rog` is returned
    with a non-"ok" status and must not be docked against the returned centre.
    """
    from Bio.PDB import PDBParser, Superimposer

    if not os.path.exists(candidate_pdb):
        raise SiteError(f"Candidate structure not found: {candidate_pdb}")

    chain = list(PDBParser(QUIET=True).get_structure("cand", candidate_pdb)[0])[0]
    candidate_residues = [r for r in chain if r.id[0] == " "]
    if not candidate_residues:
        raise SiteError(f"No protein residues in {candidate_pdb}")

    mapping, identity = _align(reference.sequence, candidate_seq)

    matched: List[Tuple[object, object]] = []
    for index in reference.anchor_indices:
        target = mapping.get(index)
        if target is None or target >= len(candidate_residues):
            continue
        matched.append((reference.residues[index], candidate_residues[target]))

    if not matched:
        return SiteResult(center=(0.0, 0.0, 0.0), n_anchors_mapped=0,
                          n_anchors_total=reference.n_anchors, anchor_rog_A=float("nan"),
                          superposition_rmsd_A=None, identity_to_reference=identity,
                          status="site_not_found",
                          notes="no anchor residue aligned to the candidate")

    anchor_xyz = np.asarray([a.coord for _, cand in matched for a in cand], dtype=float)
    center = anchor_xyz.mean(axis=0)
    rog = float(np.sqrt(((anchor_xyz - center) ** 2).sum(axis=1).mean()))

    rmsd: Optional[float] = None
    if compute_rmsd:
        fixed = [ref["CA"] for ref, cand in matched if "CA" in ref and "CA" in cand]
        moving = [cand["CA"] for ref, cand in matched if "CA" in ref and "CA" in cand]
        if len(fixed) >= 3:
            superimposer = Superimposer()
            superimposer.set_atoms(moving, fixed)
            rmsd = float(superimposer.rms)

    result = SiteResult(
        center=tuple(float(v) for v in center),
        n_anchors_mapped=len(matched), n_anchors_total=reference.n_anchors,
        anchor_rog_A=rog, superposition_rmsd_A=rmsd,
        identity_to_reference=identity)

    problems = []
    if result.fraction_mapped < min_anchor_fraction:
        problems.append(
            f"only {result.fraction_mapped:.0%} of anchors aligned "
            f"(min {min_anchor_fraction:.0%})")
    if rog > max_anchor_rog:
        problems.append(f"anchor radius of gyration {rog:.1f} A exceeds {max_anchor_rog:.1f} A")
    if problems:
        result.status = "site_unreliable"
        result.notes = "; ".join(problems)

    return result


def box_size_for(ligand: str, override: Optional[float] = None) -> Tuple[float, float, float]:
    """Docking box edge for a ligand, as a cube."""
    if override is not None:
        return (override, override, override)
    edge = DEFAULT_BOX_SIZE_A.get(ligand.lower(), 30.0)
    return (edge, edge, edge)


def save_reference_summary(reference: SiteReference, path: str) -> None:
    """Record how the site was defined, for provenance."""
    payload = {
        "reference_pdb": reference.path,
        "n_anchor_residues": reference.n_anchors,
        "anchor_resseq": [reference.residues[i].id[1] for i in reference.anchor_indices],
        "anchor_resnames": [reference.residues[i].get_resname()
                            for i in reference.anchor_indices],
        "flavin_center": [round(float(v), 3) for v in reference.flavin_center],
        "anchor_centroid": [round(float(v), 3) for v in reference.anchor_centroid],
        "flavin_to_anchor_centroid_A": round(
            float(np.linalg.norm(reference.flavin_center - reference.anchor_centroid)), 3),
    }
    os.makedirs(os.path.dirname(os.path.abspath(path)) or ".", exist_ok=True)
    with open(path, "w") as handle:
        json.dump(payload, handle, indent=2)
