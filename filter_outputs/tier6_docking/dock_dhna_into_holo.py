"""
Dock DHNA into Boltz co-folded holo structures.

Why this is worth doing when NADH docking was abandoned
-------------------------------------------------------
Two separate failures killed NADH docking:

  D4  Vina placed NAD(H) REVERSED - adenine 1.49 A from where the nicotinamide
      belongs. That was pseudo-symmetry: NAD(H) is two nucleotides joined by a
      pyrophosphate and the scoring function cannot tell the ends apart. DHNA is
      a small rigid naphthoate with no such ambiguity, so this does not recur.

  D5  Scores were dominated by side-chain rotamer error, because ESMFold
      predicts APO structures whose side chains relax into the empty pocket.
      Ablating them collapsed a 37 kcal/mol spread to 3.25. This applies to any
      ligand - but it is a property of the RECEPTOR, not the ligand.

Boltz co-folded complexes fix the second problem: correct fold, FAD bound, side
chains in ligand-competent conformations. So docking DHNA into those avoids both
failures. Vina's scoring function is also physics-based, and therefore does not
carry the drug-likeness bias that inverted Boltz's affinity head for DHNA
(shuffled decoys scored as better binders than crystal enzymes, tracking contact
count at r = -0.57).

Receptor construction
---------------------
Quinone binds only after NAD+ leaves, on the opposite face of the isoalloxazine.
The receptor is therefore protein + FAD with NADH REMOVED, taken from the
Boltz protein/FAD/NADH complex. The box is centred on the flavin.

Cross-check
-----------
Boltz has independently predicted DHNA placement for the same sequences. Where
both are available, the distance between the two placements is reported: two
independent methods agreeing is evidence neither provides alone.
"""
from __future__ import annotations

import argparse
import csv
import glob
import os
import subprocess
import warnings
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

warnings.filterwarnings("ignore")

DHNA_SMILES = "C1=CC=C2C(=C1)C(=CC(=C2O)C(=O)[O-])O"
ISO = {"N1", "C2", "O2", "N3", "C4", "O4", "C4X", "N5", "C5X", "C6", "C7",
       "C7M", "C8", "C8M", "C9", "C9A", "N10", "C10"}
BOX_EDGE_A = 22.0

COLUMNS = ["sequence_id", "group", "status", "dhna_energy", "dhna_flavin_min_A",
           "flavin_face", "boltz_agreement_A", "n_contacts", "notes"]


def split_complex(pdb: str) -> Tuple[List[str], Dict[str, np.ndarray], Optional[np.ndarray]]:
    """Return (protein+FAD PDB lines, FAD atom dict, NADH coords if present)."""
    from Bio.PDB import PDBParser
    model = PDBParser(QUIET=True).get_structure("c", pdb)[0]
    fad: Dict[str, np.ndarray] = {}
    fad_chain = None
    for chain in model:
        if chain.id == "A":
            continue
        residues = [r for r in chain]
        if not residues:
            continue
        atoms = {a.get_name().strip(): np.asarray(a.coord, dtype=float) for a in residues[0]}
        if "N5" in atoms and "C8M" in atoms:
            fad, fad_chain = atoms, chain.id
    if not fad:
        raise RuntimeError("no FAD in complex")

    keep: List[str] = []
    for line in open(pdb):
        if line[:6] not in ("ATOM  ", "HETATM"):
            continue
        if line[21] == "A" or line[21] == fad_chain:
            keep.append(line)          # protein + FAD only; NADH/other dropped
    return keep, fad, None


def prepare_ligand(work: Path) -> str:
    sdf, pdbqt = str(work / "dhna.sdf"), str(work / "dhna.pdbqt")
    if os.path.exists(pdbqt) and os.path.getsize(pdbqt) > 0:
        return pdbqt
    subprocess.run(["obabel", f"-:{DHNA_SMILES}", "-O", sdf, "--gen3d", "--best", "-h"],
                   capture_output=True, text=True)
    subprocess.run(["obabel", sdf, "-O", pdbqt], capture_output=True, text=True)
    if not os.path.exists(pdbqt) or os.path.getsize(pdbqt) == 0:
        raise RuntimeError("DHNA ligand preparation failed")
    return pdbqt


def boltz_dhna_coords(seq_id: str) -> Optional[np.ndarray]:
    """DHNA placement from the independent Boltz protein/FAD/DHNA run."""
    from Bio.PDB import PDBParser
    hits = glob.glob(f"boltz_dhna/out_chunk_*/**/{seq_id}_model_0.pdb", recursive=True)
    if not hits:
        return None
    model = PDBParser(QUIET=True).get_structure("d", hits[0])[0]
    for chain in model:
        if chain.id == "A":
            continue
        residues = [r for r in chain]
        if not residues:
            continue
        atoms = {a.get_name().strip(): np.asarray(a.coord, dtype=float) for a in residues[0]}
        if len(atoms) <= 20 and "N5" not in atoms:
            return np.asarray(list(atoms.values()))
    return None


def main():
    ap = argparse.ArgumentParser(description="Dock DHNA into Boltz holo complexes.")
    ap.add_argument("--complexes", required=True,
                    help="Glob for Boltz protein/FAD/NADH model PDBs")
    ap.add_argument("--out_dir", required=True)
    ap.add_argument("--scores_file", required=True)
    ap.add_argument("--exhaustiveness", type=int, default=32)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--limit", type=int, default=None)
    args = ap.parse_args()

    from vina import Vina

    out = Path(args.out_dir)
    (out / "receptors").mkdir(parents=True, exist_ok=True)
    (out / "poses").mkdir(parents=True, exist_ok=True)
    ligand = prepare_ligand(out)

    pdbs = sorted(glob.glob(args.complexes, recursive=True))
    if args.limit:
        pdbs = pdbs[:args.limit]
    print(f"docking DHNA into {len(pdbs)} holo complexes")

    rows: List[Dict] = []
    for i, pdb in enumerate(pdbs, start=1):
        seq_id = os.path.basename(pdb).replace("_model_0.pdb", "")
        group = ("shuffled" if seq_id.startswith("ctrl_neg") else
                 "design" if seq_id.startswith("cand_") else "reference")
        row = {c: "" for c in COLUMNS}
        row.update(sequence_id=seq_id, group=group, status="ok")
        try:
            lines, fad, _ = split_complex(pdb)
            receptor_pdb = str(out / "receptors" / f"{seq_id}.pdb")
            open(receptor_pdb, "w").writelines(lines + ["END\n"])
            receptor_q = receptor_pdb.replace(".pdb", ".pdbqt")
            r = subprocess.run(["obabel", receptor_pdb, "-O", receptor_q, "-xr"],
                               capture_output=True, text=True)
            if not os.path.exists(receptor_q) or os.path.getsize(receptor_q) == 0:
                raise RuntimeError(f"receptor prep failed: {r.stderr[:100]}")

            ring = np.asarray([fad[k] for k in ISO if k in fad])
            centre = ring.mean(axis=0)
            normal = np.linalg.svd(ring - centre)[2][2]

            v = Vina(sf_name="vina", seed=args.seed, verbosity=0)
            v.set_receptor(receptor_q)
            v.set_ligand_from_file(ligand)
            v.compute_vina_maps(center=list(centre), box_size=[BOX_EDGE_A] * 3)
            v.dock(exhaustiveness=args.exhaustiveness, n_poses=5)
            energies = v.energies()
            if energies is None or len(energies) == 0:
                raise RuntimeError("no pose")
            energy = float(energies[0][0])
            pose = str(out / "poses" / f"{seq_id}_dhna.pdbqt")
            v.write_poses(pose, n_poses=1, overwrite=True)

            xyz = np.asarray([[float(l[30:38]), float(l[38:46]), float(l[46:54])]
                              for l in open(pose)
                              if l[:6] in ("ATOM  ", "HETATM") and l[77:79].strip() != "HD"])
            dmin = float(np.min(np.linalg.norm(xyz[:, None, :] - ring[None, :, :], axis=-1)))
            face = float(np.dot(xyz.mean(axis=0) - centre, normal))
            prot = np.asarray([[float(l[30:38]), float(l[38:46]), float(l[46:54])]
                               for l in lines if l[21] == "A"])
            contacts = int((np.linalg.norm(xyz[:, None, :] - prot[None, :, :], axis=-1) < 4.5).sum())

            agree = ""
            bz = boltz_dhna_coords(seq_id)
            if bz is not None and len(bz):
                agree = round(float(np.linalg.norm(xyz.mean(axis=0) - bz.mean(axis=0))), 2)

            row.update(dhna_energy=round(energy, 2), dhna_flavin_min_A=round(dmin, 2),
                       flavin_face=round(face, 1), boltz_agreement_A=agree,
                       n_contacts=contacts)
        except Exception as exc:                      # noqa: BLE001
            row.update(status="failed", notes=str(exc)[:140])
        rows.append(row)
        if i % 20 == 0 or i == len(pdbs):
            print(f"  {i}/{len(pdbs)}", flush=True)

    os.makedirs(os.path.dirname(os.path.abspath(args.scores_file)) or ".", exist_ok=True)
    with open(args.scores_file, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS)
        w.writeheader()
        w.writerows(rows)
    print(f"-> {args.scores_file}")


if __name__ == "__main__":
    main()
