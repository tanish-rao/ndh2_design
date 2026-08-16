"""
QM region construction for Tier 7 DFT.

Replaces the previous atom-level "sphere of dangling atoms" approach with a
chemically well-defined cluster:

  1. Protonate the whole receptor once (PDBFixer / Open Babel), so hydrogens
     come from residue templates rather than from bond perception on a fragment.
  2. Select whole residues by *minimum atom-to-ligand-atom* distance (not
     distance to a pose centroid).
  3. Truncate cleanly and cap every severed bond with a hydrogen link atom.
  4. Include the ligand pose (MODEL 1 only) in the QM region.
  5. Derive the formal charge from residue templates and assert that the
     resulting electron count is even, so a closed-shell singlet is valid.

Everything here is geometry/bookkeeping only; no QM is run.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import warnings
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

warnings.filterwarnings("ignore")

# --------------------------------------------------------------------------
# Element data
# --------------------------------------------------------------------------
ATOMIC_NUMBER: Dict[str, int] = {
    "H": 1, "C": 6, "N": 7, "O": 8, "F": 9, "NA": 11, "MG": 12, "P": 15,
    "S": 16, "CL": 17, "K": 19, "CA": 20, "MN": 25, "FE": 26, "CO": 27,
    "NI": 28, "CU": 29, "ZN": 30, "SE": 34, "BR": 35, "I": 53,
}

# AutoDock atom type -> element. PDBQT column 78-79 holds the AD type, not the
# element, so "NA" means "N acceptor" and NOT sodium; mapping this wrong is how
# a docked ligand silently turns into a metal cluster.
AD4_TO_ELEMENT: Dict[str, str] = {
    "A": "C", "C": "C", "N": "N", "NA": "N", "NS": "N", "O": "O", "OA": "O",
    "OS": "O", "S": "S", "SA": "S", "H": "H", "HD": "H", "HS": "H", "P": "P",
    "F": "F", "Cl": "Cl", "CL": "Cl", "Br": "Br", "BR": "Br", "I": "I",
    "Fe": "Fe", "FE": "Fe", "Mg": "Mg", "MG": "Mg", "Zn": "Zn", "ZN": "Zn",
    "Mn": "Mn", "MN": "Mn", "Ca": "Ca", "CA": "Ca", "e": "H", "d": "H",
}

# Standard link-atom bond lengths (Angstrom).
BOND_LENGTH_X_H = {"N": 1.01, "C": 1.09, "O": 0.98, "S": 1.34}

# Maximum S-S distance treated as a disulfide bond (Angstrom).
DISULFIDE_MAX_A = 2.5

# Formal charge of each residue at pH 7.4 as built by PDBFixer's templates.
# HIS is neutral (HIE/HID); a doubly protonated HIS is detected from its
# hydrogen count at runtime and overrides this default.
RESIDUE_FORMAL_CHARGE: Dict[str, int] = {
    "ASP": -1, "GLU": -1, "LYS": 1, "ARG": 1, "HIS": 0,
}

BACKBONE_ATOMS = {"N", "CA", "C", "O", "OXT"}


class QMRegionError(RuntimeError):
    """Raised when a chemically valid QM region cannot be built."""


# --------------------------------------------------------------------------
# Ligand pose parsing
# --------------------------------------------------------------------------
def parse_pose(pose_file: str, model: int = 1) -> List[Tuple[str, float, float, float]]:
    """
    Read a single MODEL from a Vina PDBQT (or a plain PDB) pose file.

    The previous implementation averaged the coordinates of *every* model in the
    file, producing a centroid that corresponds to no actual pose. Here we take
    exactly one model, defaulting to MODEL 1 (Vina's best-scoring pose).
    """
    atoms: List[Tuple[str, float, float, float]] = []
    in_model = model == 1  # files without MODEL records hold a single pose
    seen_model_record = False

    with open(pose_file) as fh:
        for line in fh:
            if line.startswith("MODEL"):
                seen_model_record = True
                parts = line.split()
                try:
                    in_model = int(parts[1]) == model
                except (IndexError, ValueError):
                    in_model = False
                continue
            if line.startswith("ENDMDL"):
                if in_model and seen_model_record:
                    break
                in_model = False
                continue
            if not in_model:
                continue
            if line[:6] not in ("ATOM  ", "HETATM"):
                continue
            raw_type = line[77:79].strip()
            element = AD4_TO_ELEMENT.get(raw_type)
            if element is None:
                element = AD4_TO_ELEMENT.get(raw_type.upper())
            if element is None:
                element = (raw_type[:1] or line[12:16].strip()[:1]).upper()
            atoms.append((element,
                          float(line[30:38]), float(line[38:46]), float(line[46:54])))

    if not atoms:
        raise QMRegionError(f"No atoms found in MODEL {model} of {pose_file}")
    return atoms


# --------------------------------------------------------------------------
# Ligand truncation
# --------------------------------------------------------------------------
# Redox-active core of each docked ligand. Keeping the whole cofactor makes the
# protein shell enormous (NADH's ADP tail alone contacts dozens of residues)
# without adding anything to the frontier orbitals: the chemistry lives in the
# nicotinamide, the isoalloxazine and the naphthalenediol respectively.
#
# "smarts" rules are matched against connectivity only (bond orders are not
# perceived from coordinates), so they use generic '~' bonds.
LIGAND_CORE_RULES: Dict[str, Dict] = {
    # 1,4-dihydronicotinamide ring: the single six-membered ring holding one N.
    "nadh": {"kind": "smarts", "pattern": "[#6]1~[#6]~[#6]~[#7]~[#6]~[#6]1",
             "shell": 1, "charge": 0},
    # Whole molecule; DHNA is already small.
    "dhna": {"kind": "all", "charge": None},
    # Isoalloxazine: the fused ring system with >=3 N and >=2 exocyclic oxygens,
    # which distinguishes it from the adenine of the ADP moiety.
    "fad": {"kind": "fused_ring", "min_n": 3, "min_exocyclic_o": 2,
            "shell": 1, "charge": 0},
}


def load_ligand_pose(pose_file: str, template_sdf: str, model: int = 1):
    """
    Rebuild the docked ligand with correct topology and a full hydrogen set.

    A PDBQT pose carries heavy atoms plus polar hydrogens only, and its bond
    orders are not recorded. Perceiving bonds from the coordinates alone makes
    the missing hydrogens look like extra unsaturation -- NADH's
    1,4-dihydronicotinamide comes back as an NAD+-like pyridinium, i.e. the
    hydride that makes it a reductant silently disappears.

    So the topology is taken from the ligand template actually prepared for
    Tier 6 (`nadh.sdf`, `dhna.sdf`, `fad.sdf`), the pose coordinates are
    transferred onto it by substructure match, and hydrogens are regenerated
    from that correct topology.

    Returns (mol_with_hydrogens, formal_charge).
    """
    try:
        from rdkit import Chem
        from rdkit.Chem import rdDetermineBonds
        from rdkit.Geometry import Point3D
    except ImportError as exc:  # pragma: no cover
        raise QMRegionError(f"RDKit is required to rebuild the ligand ({exc})") from exc

    if not os.path.exists(template_sdf):
        raise QMRegionError(f"Ligand template not found: {template_sdf}")
    template = Chem.MolFromMolFile(template_sdf, removeHs=False)
    if template is None:
        raise QMRegionError(f"Could not read ligand template: {template_sdf}")
    core = Chem.RemoveHs(template)

    pose_atoms = [a for a in parse_pose(pose_file, model=model) if a[0].upper() != "H"]
    block = f"{len(pose_atoms)}\n\n" + "".join(
        f"{element} {x:.4f} {y:.4f} {z:.4f}\n" for element, x, y, z in pose_atoms)
    pose_mol = Chem.MolFromXYZBlock(block)
    if pose_mol is None:
        raise QMRegionError(f"Could not build a molecule from {pose_file}")
    rdDetermineBonds.DetermineConnectivity(pose_mol)

    match = ()
    for generic_atoms in (False, True):
        params = Chem.AdjustQueryParameters()
        params.makeBondsGeneric = True
        params.makeAtomsGeneric = generic_atoms
        query = Chem.AdjustQueryProperties(core, params)
        candidate = pose_mol.GetSubstructMatch(query)
        if candidate and all(
            core.GetAtomWithIdx(i).GetSymbol() == pose_mol.GetAtomWithIdx(j).GetSymbol()
            for i, j in enumerate(candidate)
        ):
            match = candidate
            break
    if not match:
        raise QMRegionError(
            f"Could not map {template_sdf} onto the pose in {pose_file}")

    conformer = core.GetConformer()
    pose_conformer = pose_mol.GetConformer()
    for template_index, pose_index in enumerate(match):
        position = pose_conformer.GetAtomPosition(pose_index)
        conformer.SetAtomPosition(
            template_index, Point3D(position.x, position.y, position.z))

    mol = Chem.AddHs(core, addCoords=True)
    return mol, Chem.GetFormalCharge(mol)


def mol_to_atoms(mol) -> List[Tuple[str, float, float, float]]:
    """Flatten an RDKit molecule to the (element, x, y, z) tuples used here."""
    conformer = mol.GetConformer()
    atoms = []
    for atom in mol.GetAtoms():
        position = conformer.GetAtomPosition(atom.GetIdx())
        atoms.append((atom.GetSymbol(), float(position.x), float(position.y),
                      float(position.z)))
    return atoms


def _fused_ring_systems(mol) -> List[set]:
    """Merge rings that share atoms into fused ring systems."""
    systems: List[set] = []
    for ring in mol.GetRingInfo().AtomRings():
        ring_set = set(ring)
        overlapping = [s for s in systems if s & ring_set]
        for system in overlapping:
            systems.remove(system)
        systems.append(set().union(ring_set, *overlapping))
    return systems


def truncate_ligand(
    mol,
    mode: str = "none",
    ligand: str = "nadh",
    smarts: Optional[str] = None,
) -> Tuple[List[Tuple[str, float, float, float]], int, Dict]:
    """
    Reduce the ligand to its redox-active core, capping the bonds this severs.

    mode: "none"   - keep the whole docked ligand
          "auto"   - use the built-in rule for `ligand`
          "smarts" - use the caller-supplied SMARTS pattern

    Returns (atoms, core_charge, metadata). The charge is summed from the formal
    charges actually retained rather than assumed.
    """
    from rdkit import Chem

    all_atoms = mol_to_atoms(mol)
    full_charge = Chem.GetFormalCharge(mol)

    if mode == "none":
        return all_atoms, full_charge, {
            "ligand_core_mode": "none", "n_ligand_core": len(all_atoms),
            "n_ligand_caps": 0}

    rule = LIGAND_CORE_RULES.get(ligand.lower(), {})
    if mode == "smarts" and smarts:
        rule = {"kind": "smarts", "pattern": smarts, "shell": 1}
    if not rule:
        raise QMRegionError(f"No ligand core rule for '{ligand}'")
    if rule["kind"] == "all":
        return all_atoms, full_charge, {
            "ligand_core_mode": "all", "n_ligand_core": len(all_atoms),
            "n_ligand_caps": 0}

    core: set = set()
    if rule["kind"] == "smarts":
        pattern = Chem.MolFromSmarts(rule["pattern"])
        if pattern is None:
            raise QMRegionError(f"Invalid ligand core SMARTS: {rule['pattern']}")
        matches = mol.GetSubstructMatches(pattern)
        if not matches:
            raise QMRegionError(f"Ligand core SMARTS matched nothing for '{ligand}'")
        core = set(matches[0])
    elif rule["kind"] == "fused_ring":
        best = None
        for system in _fused_ring_systems(mol):
            n_nitrogen = sum(1 for i in system
                             if mol.GetAtomWithIdx(i).GetSymbol() == "N")
            n_oxygen = sum(1 for i in system
                           for nb in mol.GetAtomWithIdx(i).GetNeighbors()
                           if nb.GetSymbol() == "O" and nb.GetIdx() not in system)
            if n_nitrogen >= rule["min_n"] and n_oxygen >= rule["min_exocyclic_o"]:
                if best is None or len(system) > len(best):
                    best = system
        if best is None:
            raise QMRegionError(f"No ring system matched the core rule for '{ligand}'")
        core = set(best)
    else:
        raise QMRegionError(f"Unknown ligand core rule kind: {rule['kind']}")

    # Grow by `shell` bonds so ring substituents (carboxamide, methyls) come along.
    for _ in range(int(rule.get("shell", 0))):
        for index in list(core):
            for neighbor in mol.GetAtomWithIdx(index).GetNeighbors():
                core.add(neighbor.GetIdx())

    # A hydrogen link atom can only replace a single bond. Absorb anything
    # attached by a multiple or aromatic bond, plus terminal heteroatoms, so the
    # cut never runs through a double bond: capping one half of a C=O with a
    # single H leaves an unfilled valence, which is exactly the kind of radical
    # fragment this rewrite exists to eliminate.
    changed = True
    while changed:
        changed = False
        for index in list(core):
            atom = mol.GetAtomWithIdx(index)
            for neighbor in atom.GetNeighbors():
                neighbor_index = neighbor.GetIdx()
                if neighbor_index in core:
                    continue
                bond = mol.GetBondBetweenAtoms(index, neighbor_index)
                multiple = bond is not None and (
                    bond.GetBondTypeAsDouble() > 1.0 or bond.GetIsAromatic())
                terminal_heteroatom = (
                    neighbor.GetAtomicNum() in (7, 8, 16)
                    and sum(1 for nb in neighbor.GetNeighbors()
                            if nb.GetAtomicNum() > 1) == 1
                )
                if multiple or terminal_heteroatom:
                    core.add(neighbor_index)
                    changed = True

    # Hydrogens on retained heavy atoms belong to the core.
    for index in list(core):
        for neighbor in mol.GetAtomWithIdx(index).GetNeighbors():
            if neighbor.GetAtomicNum() == 1:
                core.add(neighbor.GetIdx())

    kept = sorted(core)
    result = [all_atoms[i] for i in kept]
    core_charge = sum(mol.GetAtomWithIdx(i).GetFormalCharge() for i in kept)

    n_caps = 0
    for index in kept:
        for neighbor in mol.GetAtomWithIdx(index).GetNeighbors():
            if neighbor.GetIdx() in core:
                continue
            result.append(_link_hydrogen(
                np.asarray(all_atoms[index][1:], dtype=float),
                np.asarray(all_atoms[neighbor.GetIdx()][1:], dtype=float),
                all_atoms[index][0]))
            n_caps += 1

    return result, core_charge, {
        "ligand_core_mode": mode, "n_ligand_core": len(kept),
        "n_ligand_caps": n_caps}


# --------------------------------------------------------------------------
# Protonation
# --------------------------------------------------------------------------
def protonate_receptor(pdb_in: str, pdb_out: str, ph: float = 7.4,
                       backend: str = "pdbfixer") -> str:
    """
    Add hydrogens to the *whole* receptor before any truncation.

    ESMFold PDBs are heavy-atom only. Protonating the intact protein means every
    hydrogen comes from a residue template with the correct geometry and
    protonation state; protonating a chopped fragment instead relies on bond
    perception and reliably produces wrong valences.
    """
    if os.path.exists(pdb_out) and os.path.getsize(pdb_out) > 0:
        return pdb_out

    if backend == "none":
        shutil.copyfile(pdb_in, pdb_out)
        return pdb_out

    if backend == "pdbfixer":
        try:
            from pdbfixer import PDBFixer
            try:
                from openmm.app import PDBFile
            except ImportError:
                from simtk.openmm.app import PDBFile
        except ImportError as exc:  # pragma: no cover - environment dependent
            raise QMRegionError(
                f"PDBFixer/OpenMM unavailable ({exc}); use --protonate_backend obabel"
            ) from exc

        fixer = PDBFixer(filename=pdb_in)
        fixer.findMissingResidues()
        fixer.missingResidues = {}          # never build in unresolved loops
        fixer.findNonstandardResidues()
        fixer.replaceNonstandardResidues()
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        fixer.addMissingHydrogens(ph)
        with open(pdb_out, "w") as fh:
            PDBFile.writeFile(fixer.topology, fixer.positions, fh)
        return pdb_out

    if backend == "obabel":
        obabel = shutil.which("obabel")
        if not obabel:
            raise QMRegionError("obabel not found on PATH")
        result = subprocess.run(
            [obabel, "-ipdb", pdb_in, "-opdb", "-O", pdb_out, "-h", "-p", str(ph)],
            capture_output=True, text=True)
        if result.returncode != 0 or not os.path.exists(pdb_out):
            raise QMRegionError(f"obabel protonation failed: {result.stderr}")
        return pdb_out

    raise QMRegionError(f"Unknown protonation backend: {backend}")


# --------------------------------------------------------------------------
# Residue selection and truncation
# --------------------------------------------------------------------------
def _element_of(atom) -> str:
    element = (atom.element or "").strip()
    if not element or element == "X":
        name = atom.get_name().strip()
        element = name[0] if name and not name[0].isdigit() else (name[1:2] or "C")
    return element.upper()


def _residue_charge(residue) -> int:
    """
    Formal charge of a protonated residue.

    HIS is resolved from its actual hydrogen count: a doubly protonated
    imidazolium carries two ring NH hydrogens and a +1 charge.
    """
    resname = residue.get_resname().strip().upper()
    if resname == "HIS":
        ring_h = sum(
            1 for atom in residue
            if _element_of(atom) == "H" and atom.get_name().strip() in ("HD1", "HE2")
        )
        return 1 if ring_h >= 2 else 0
    return RESIDUE_FORMAL_CHARGE.get(resname, 0)


def _terminus_charge(residue, has_prev: bool, has_next: bool) -> int:
    """Charge contributed by a genuine chain terminus retained in the region."""
    charge = 0
    if not has_prev:
        n_hydrogens = sum(
            1 for atom in residue
            if _element_of(atom) == "H" and atom.get_name().strip().startswith("H")
            and atom.get_name().strip() in ("H", "H1", "H2", "H3", "HN")
        )
        if n_hydrogens >= 3:
            charge += 1          # -NH3+
    if not has_next:
        if any(atom.get_name().strip() == "OXT" for atom in residue):
            charge -= 1          # -COO-
    return charge


def _bonded(res_a, res_b) -> bool:
    """True if res_a's C is bonded to res_b's N (peptide bond)."""
    try:
        c_atom = res_a["C"]
        n_atom = res_b["N"]
    except KeyError:
        return False
    return float(np.linalg.norm(np.asarray(c_atom.coord) - np.asarray(n_atom.coord))) < 2.0


def _link_hydrogen(keep_coord: np.ndarray, drop_coord: np.ndarray,
                   keep_element: str) -> Tuple[str, float, float, float]:
    """
    Place a hydrogen link atom along a severed bond.

    The H sits on the original bond vector at a standard X-H distance, so the
    retained atom keeps a filled valence and a neutral, closed-shell character
    instead of being left as a radical.
    """
    vector = np.asarray(drop_coord, dtype=float) - np.asarray(keep_coord, dtype=float)
    norm = float(np.linalg.norm(vector))
    if norm < 1e-6:
        raise QMRegionError("Degenerate bond vector while placing link atom")
    length = BOND_LENGTH_X_H.get(keep_element.upper(), 1.09)
    position = np.asarray(keep_coord, dtype=float) + vector / norm * length
    return ("H", float(position[0]), float(position[1]), float(position[2]))


def build_qm_region(
    protonated_pdb: str,
    ligand_atoms: Sequence[Tuple[str, float, float, float]],
    cutoff: float = 4.0,
    region_mode: str = "sidechain",
    include_ligand: bool = True,
    ligand_charge: int = 0,
    chain_id: Optional[str] = None,
) -> Tuple[List[Tuple[str, float, float, float]], Dict]:
    """
    Build the QM cluster.

    region_mode:
      "residue"   - whole residues; severed peptide bonds capped with H.
      "sidechain" - side chains only (CB outward), with CA replaced by a link H.
                    Glycine contributes nothing and is dropped.

    Returns (atoms, metadata). Raises QMRegionError if the region cannot be made
    into a valid closed-shell system.
    """
    from Bio.PDB import PDBParser

    if region_mode not in ("residue", "sidechain"):
        raise QMRegionError(f"Unknown region_mode: {region_mode}")

    structure = PDBParser(QUIET=True).get_structure("receptor", protonated_pdb)
    model = next(iter(structure))
    chains = [model[chain_id]] if chain_id else list(model)

    ligand_xyz = np.asarray([[x, y, z] for _, x, y, z in ligand_atoms], dtype=float)

    selected: List[Tuple[object, object, int]] = []   # (chain, residue, index)
    for chain in chains:
        residues = [r for r in chain if r.id[0] == " "]   # standard residues only
        for index, residue in enumerate(residues):
            coords = np.asarray([a.coord for a in residue], dtype=float)
            if coords.size == 0:
                continue
            distances = np.linalg.norm(coords[:, None, :] - ligand_xyz[None, :, :], axis=-1)
            if float(distances.min()) <= cutoff:
                selected.append((chain, residue, index))

    if not selected:
        raise QMRegionError(f"No residues within {cutoff} A of the ligand pose")

    # ------------------------------------------------------------------
    # Decide which atoms are retained, then cap every bond that truncation
    # severs: peptide bonds, the CB-CA cut, proline's CD-N ring closure and
    # disulfides reaching outside the region. Missing any of these leaves an
    # unfilled valence, which is what made the previous regions radical clusters.
    # ------------------------------------------------------------------
    kept_atoms: List = []
    all_caps: List[Tuple[str, float, float, float]] = []
    residue_records: List[Dict] = []
    total_charge = ligand_charge if include_ligand else 0
    selected_keys = {(id(chain), residue.id) for chain, residue, _ in selected}
    all_residues = [r for chain in chains for r in chain if r.id[0] == " "]

    for chain, residue, index in selected:
        residues = [r for r in chain if r.id[0] == " "]
        prev_res = residues[index - 1] if index > 0 else None
        next_res = residues[index + 1] if index + 1 < len(residues) else None
        has_prev = prev_res is not None and _bonded(prev_res, residue)
        has_next = next_res is not None and _bonded(residue, next_res)
        prev_kept = has_prev and (id(chain), prev_res.id) in selected_keys
        next_kept = has_next and (id(chain), next_res.id) in selected_keys

        resname = residue.get_resname().strip().upper()
        charge = _residue_charge(residue)
        partner = _find_disulfide_partner(residue, all_residues)
        partner_kept = partner is not None and any(
            partner is r for _, r, _ in selected)

        if region_mode == "sidechain":
            if resname == "GLY":
                continue
            side_chain = [a for a in residue
                          if a.get_name().strip() not in BACKBONE_ATOMS
                          and not _is_backbone_hydrogen(a)]
            if not side_chain or "CB" not in residue:
                continue
            kept_atoms.extend(side_chain)
            residue_records.append({"resname": resname, "resseq": residue.id[1],
                                    "charge": charge, "mode": "sidechain"})
            total_charge += charge
        else:
            kept_atoms.extend(list(residue))
            residue_records.append({"resname": resname, "resseq": residue.id[1],
                                    "charge": charge, "mode": "residue"})
            total_charge += charge + _terminus_charge(residue, has_prev, has_next)

        # prev_res/next_res are passed even when not bonded: at a chain break
        # they still give the direction in which the missing partner lay.
        all_caps.extend(_caps_for_residue(
            residue, region_mode, prev_res, next_res,
            prev_kept, next_kept, partner, partner_kept))

    if not kept_atoms:
        raise QMRegionError("Region selection retained no atoms")

    atoms = [(_element_of(a), *[float(v) for v in a.coord]) for a in kept_atoms]
    atoms.extend(all_caps)
    n_link_atoms = len(all_caps)

    if include_ligand:
        atoms.extend((element, float(x), float(y), float(z))
                     for element, x, y, z in ligand_atoms)

    electrons = sum(ATOMIC_NUMBER.get(element.upper(), 0) for element, _, _, _ in atoms)
    unknown = sorted({element.upper() for element, _, _, _ in atoms
                      if element.upper() not in ATOMIC_NUMBER})
    if unknown:
        raise QMRegionError(f"Unknown elements in QM region: {unknown}")

    n_electrons = electrons - total_charge
    if n_electrons <= 0:
        raise QMRegionError(f"Non-physical electron count: {n_electrons}")
    if n_electrons % 2 != 0:
        # Previously this silently became a doublet, producing spin-contaminated
        # open-shell wavefunctions. An odd count now means the region is wrong.
        raise QMRegionError(
            f"Odd electron count ({n_electrons}) for charge {total_charge:+d}: "
            "protonation or charge assignment is inconsistent"
        )

    metadata = {
        "n_atoms": len(atoms),
        "n_residues": len(residue_records),
        "n_link_atoms": n_link_atoms,
        "n_ligand_atoms": len(ligand_atoms) if include_ligand else 0,
        "charge": total_charge,
        "multiplicity": 1,
        "n_electrons": n_electrons,
        "cutoff": cutoff,
        "region_mode": region_mode,
        "residues": residue_records,
    }
    return atoms, metadata


def _find_disulfide_partner(residue, all_residues) -> Optional[object]:
    """Return the CYS residue disulfide-bonded to this one, if any."""
    if residue.get_resname().strip().upper() != "CYS" or "SG" not in residue:
        return None
    sg = np.asarray(residue["SG"].coord, dtype=float)
    for other in all_residues:
        if other is residue or other.get_resname().strip().upper() != "CYS":
            continue
        if "SG" not in other:
            continue
        if float(np.linalg.norm(sg - np.asarray(other["SG"].coord))) < DISULFIDE_MAX_A:
            return other
    return None


def _outward_direction(atom, residue) -> np.ndarray:
    """
    Unit vector pointing away from an atom's existing bonds.

    Used to place a link atom when the partner that would define the bond
    direction is absent from the model entirely.
    """
    origin = np.asarray(atom.coord, dtype=float)
    vectors = []
    for other in residue:
        if other is atom:
            continue
        offset = np.asarray(other.coord, dtype=float) - origin
        norm = float(np.linalg.norm(offset))
        if 0.5 < norm < 1.9:
            vectors.append(offset / norm)
    if not vectors:
        return np.array([1.0, 0.0, 0.0])
    total = -np.sum(vectors, axis=0)
    norm = float(np.linalg.norm(total))
    return total / norm if norm > 1e-6 else np.array([1.0, 0.0, 0.0])


def _count_named_hydrogens(residue, names) -> int:
    return sum(1 for atom in residue
               if _element_of(atom) == "H" and atom.get_name().strip() in names)


def _backbone_caps(residue, prev_res, next_res, prev_in_region: bool,
                   next_in_region: bool) -> List[Tuple[str, float, float, float]]:
    """
    Cap dangling backbone valences in `residue` mode.

    The decision is made from valence, not from sequence adjacency, because
    ESMFold models contain genuine chain breaks: consecutive residues whose
    C and N are too far apart to be bonded. Treating such a break as a chain
    terminus leaves the backbone N or C under-coordinated, which is exactly the
    radical-fragment failure this rewrite exists to prevent.
    """
    caps: List[Tuple[str, float, float, float]] = []

    if "N" in residue and not prev_in_region:
        # A real N-terminus already carries -NH2/-NH3+; a break carries one amide H.
        if _count_named_hydrogens(residue, ("H1", "H2", "H3")) < 2:
            nitrogen = residue["N"]
            if prev_res is not None and "C" in prev_res:
                caps.append(_link_hydrogen(np.asarray(nitrogen.coord),
                                           np.asarray(prev_res["C"].coord), "N"))
            else:
                direction = _outward_direction(nitrogen, residue)
                origin = np.asarray(nitrogen.coord, dtype=float)
                caps.append(_link_hydrogen(origin, origin + direction, "N"))

    if "C" in residue and not next_in_region:
        # A real C-terminus carries OXT; a break does not.
        if "OXT" not in residue:
            carbon = residue["C"]
            if next_res is not None and "N" in next_res:
                caps.append(_link_hydrogen(np.asarray(carbon.coord),
                                           np.asarray(next_res["N"].coord), "C"))
            else:
                direction = _outward_direction(carbon, residue)
                origin = np.asarray(carbon.coord, dtype=float)
                caps.append(_link_hydrogen(origin, origin + direction, "C"))

    return caps


def _caps_for_residue(residue, region_mode: str, prev_res, next_res,
                      prev_kept: bool, next_kept: bool,
                      disulfide_partner, disulfide_kept: bool
                      ) -> List[Tuple[str, float, float, float]]:
    """
    Hydrogen link atoms for the bonds this residue's truncation severs.

    Only a small, known set of bonds can cross a region boundary, so they are
    identified from topology rather than from interatomic distance. ESMFold
    models contain sub-2 A steric clashes that a purely geometric bond
    criterion misreads as covalent bonds, which would scatter spurious
    hydrogens through the region.
    """
    caps: List[Tuple[str, float, float, float]] = []
    resname = residue.get_resname().strip().upper()

    if region_mode == "sidechain":
        # The side chain detaches at CB-CA; proline's ring also closes on N.
        if "CB" in residue and "CA" in residue:
            caps.append(_link_hydrogen(np.asarray(residue["CB"].coord),
                                       np.asarray(residue["CA"].coord), "C"))
        if resname == "PRO" and "CD" in residue and "N" in residue:
            caps.append(_link_hydrogen(np.asarray(residue["CD"].coord),
                                       np.asarray(residue["N"].coord), "C"))
    else:
        caps.extend(_backbone_caps(residue, prev_res, next_res, prev_kept, next_kept))

    if disulfide_partner is not None and not disulfide_kept and "SG" in residue:
        caps.append(_link_hydrogen(np.asarray(residue["SG"].coord),
                                   np.asarray(disulfide_partner["SG"].coord), "S"))
    return caps


def _is_backbone_hydrogen(atom) -> bool:
    """Hydrogens attached to backbone N/CA, which leave with the backbone."""
    return atom.get_name().strip() in ("H", "H1", "H2", "H3", "HN", "HA", "HA2", "HA3")


def write_region_pdb(atoms: Sequence[Tuple[str, float, float, float]], path: str) -> None:
    """Write the QM region for visual inspection (not used by ORCA)."""
    with open(path, "w") as fh:
        for i, (element, x, y, z) in enumerate(atoms, start=1):
            fh.write(
                "HETATM%5d %-4s QMR A   1    %8.3f%8.3f%8.3f  1.00  0.00          %2s\n"
                % (i, element[:4], x, y, z, element[:2])
            )
        fh.write("END\n")
