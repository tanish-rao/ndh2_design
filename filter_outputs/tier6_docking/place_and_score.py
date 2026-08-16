"""
Place NADH in the catalytic orientation, relax it locally, and score it.

Why not dock
------------
AutoDock Vina cannot orient NAD(H) reliably. Tested against 5KMR - a 3.0 A
crystal structure of C. thermarum NDH-2 with both FAD and NAD+ resolved - we
removed the NAD, kept the FAD, and re-docked with the production protocol. Vina
placed the ligand REVERSED: its adenine landed 1.49 A from where the
nicotinamide belongs, and the reactive C4 ended up 12.8 A from its true
position. NAD(H) is a pseudo-symmetric dinucleotide (two nucleotides joined by a
pyrophosphate, each with a ribose, a phosphate and a nitrogenous ring), and the
scoring function cannot tell the ends apart. Box placement and receptor
preparation do not fix this: the failure occurred on a real crystal structure
with the cofactor correctly in place.

What this does instead
----------------------
Vina's *search* is what fails; its *scoring function* is fine. So:

  1. Transfer the crystallographic FAD+NAD pair from 5KMR into the candidate
     frame as a rigid unit, via the validated anchor superposition. Their
     relative geometry is preserved exactly (C4N...N5 = 3.18 A), so the
     catalytic arrangement is correct by construction.
  2. Write a holo receptor: candidate protein + placed FAD.
  3. Rebuild NADH at the placed NAD coordinates using the Tier 6 template, so
     the reduced 1,4-dihydronicotinamide topology is right.
  4. Run Vina in local-minimisation mode only (`optimize`), which relieves
     transplant strain but cannot flip the ligand, then `score` the result.

The question this answers is the design question: can this candidate
accommodate NADH in the orientation the chemistry requires, and how favourably?
Reported as a binding energy, the strain relieved by minimisation, how far the
ligand moved, and whether the catalytic distance survived relaxation.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys
import warnings
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

warnings.filterwarnings("ignore")
_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
sys.path.insert(0, os.path.join(_HERE, "..", "tier7_dft"))
sys.path.insert(0, os.path.join(_HERE, "..", "tier7_geometry"))

from binding_site import (DEFAULT_ANCHOR_RADIUS_A, DEFAULT_REFERENCE_PDB,  # noqa: E402
                          SiteError, load_reference)
from build_holo_receptors import superpose_reference_onto_candidate, write_holo_pdb  # noqa: E402

DEFAULT_PAIR_JSON = "parent_info/binding_sites/cofactor_substrate_reference.json"
CLASH_A = 2.2
BOX_EDGE_A = 24.0
# Vina's default local-optimisation budget, (25 + n_movable)/3, is far too small
# for a transplanted pose: on strained starts it takes no downhill step at all
# (77/659 runs returned the input pose byte-identical, all with positive scores).
OPT_MAX_STEPS = 2000

COLUMNS = [
    "sequence_id", "status", "passed",
    "score_placed", "score_relaxed", "strain_relieved", "ligand_shift_A",
    "c4_n5_placed_A", "c4_n5_relaxed_A",
    "nadh_protein_clashes", "nadh_fad_clashes", "fad_protein_clashes",
    "anchors_mapped", "site_rmsd_A", "notes",
]


def load_pair(path: str):
    data = json.load(open(path))
    fad = ([a["name"] for a in data["fad"]], [a["element"] for a in data["fad"]],
           np.asarray([a["xyz"] for a in data["fad"]], dtype=float))
    nad = ([a["name"] for a in data["nad"]], [a["element"] for a in data["nad"]],
           np.asarray([a["xyz"] for a in data["nad"]], dtype=float))
    return fad, nad, data


def build_nadh_at(coords: np.ndarray, elements: List[str], template_sdf: str):
    """
    Rebuild NADH with correct topology at the given heavy-atom coordinates.

    The crystallographic ligand is NAD+; the substrate is NADH. They share the
    same heavy-atom graph, so the reduced template is matched onto the placed
    coordinates and its hydrogens regenerated - which restores the sp3 C4 that
    carries the transferable hydride.
    """
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds
    from rdkit.Geometry import Point3D

    template = Chem.MolFromMolFile(template_sdf, removeHs=False)
    if template is None:
        raise SiteError(f"cannot read NADH template {template_sdf}")
    core = Chem.RemoveHs(template)

    block = f"{len(coords)}\n\n" + "".join(
        f"{elements[i]} {c[0]:.4f} {c[1]:.4f} {c[2]:.4f}\n" for i, c in enumerate(coords))
    placed = Chem.MolFromXYZBlock(block)
    if placed is None:
        raise SiteError("could not build a molecule from the placed NAD coordinates")
    rdDetermineBonds.DetermineConnectivity(placed)

    match = ()
    for generic_atoms in (False, True):
        params = Chem.AdjustQueryParameters()
        params.makeBondsGeneric = True
        params.makeAtomsGeneric = generic_atoms
        query = Chem.AdjustQueryProperties(core, params)
        cand = placed.GetSubstructMatch(query)
        if cand and all(core.GetAtomWithIdx(i).GetSymbol() == placed.GetAtomWithIdx(j).GetSymbol()
                        for i, j in enumerate(cand)):
            match = cand
            break
    if not match:
        raise SiteError("NADH template could not be mapped onto the placed NAD")

    conf = core.GetConformer()
    pconf = placed.GetConformer()
    for t_idx, p_idx in enumerate(match):
        p = pconf.GetAtomPosition(p_idx)
        conf.SetAtomPosition(t_idx, Point3D(p.x, p.y, p.z))
    return Chem.AddHs(core, addCoords=True)


def mol_to_pdbqt(mol, out_pdbqt: str) -> str:
    from rdkit import Chem
    sdf = out_pdbqt.replace(".pdbqt", ".sdf")
    Chem.MolToMolFile(mol, sdf)
    result = subprocess.run(["obabel", sdf, "-O", out_pdbqt],
                            capture_output=True, text=True)
    if not os.path.exists(out_pdbqt) or os.path.getsize(out_pdbqt) == 0:
        raise SiteError(f"obabel failed to write {out_pdbqt}: {result.stderr[:150]}")
    return out_pdbqt


def receptor_to_pdbqt(pdb: str, out_pdbqt: str) -> str:
    result = subprocess.run(["obabel", pdb, "-O", out_pdbqt, "-xr"],
                            capture_output=True, text=True)
    if not os.path.exists(out_pdbqt) or os.path.getsize(out_pdbqt) == 0:
        raise SiteError(f"obabel failed on receptor: {result.stderr[:150]}")
    return out_pdbqt


def heavy_coords(mol) -> np.ndarray:
    conf = mol.GetConformer()
    return np.asarray([list(conf.GetAtomPosition(a.GetIdx()))
                       for a in mol.GetAtoms() if a.GetAtomicNum() > 1])


def main():
    ap = argparse.ArgumentParser(
        description="Place NADH in the catalytic pose, relax locally, and score.")
    ap.add_argument("--input", required=True)
    ap.add_argument("--structures_dir", required=True, help="Apo candidate PDBs")
    ap.add_argument("--out_dir", required=True)
    ap.add_argument("--scores_file", required=True)
    ap.add_argument("--nadh_template", required=True, help="nadh.sdf from Tier 6")
    ap.add_argument("--pair_json", default=DEFAULT_PAIR_JSON)
    ap.add_argument("--reference_pdb", default=DEFAULT_REFERENCE_PDB)
    ap.add_argument("--anchor_radius", type=float, default=DEFAULT_ANCHOR_RADIUS_A)
    ap.add_argument("--max_c4_n5", type=float, default=4.5)
    ap.add_argument("--opt_steps", type=int, default=OPT_MAX_STEPS,
                    help="Local minimisation steps (Vina default is far too few)")
    ap.add_argument("--chunk_index", type=int, default=None)
    ap.add_argument("--num_chunks", type=int, default=None)
    args = ap.parse_args()

    from Bio import SeqIO
    from vina import Vina

    reference = load_reference(args.reference_pdb, args.anchor_radius)
    (fad_names, fad_el, fad_xyz), (nad_names, nad_el, nad_xyz), meta = load_pair(args.pair_json)
    n5_i = fad_names.index("N5")
    c4_i = nad_names.index("C4N")
    print(f"Reference pair: {meta['source']}  (C4N..N5 = {meta['c4n_to_n5_A']} A)")

    out = Path(args.out_dir)
    (out / "receptors").mkdir(parents=True, exist_ok=True)
    (out / "ligands").mkdir(parents=True, exist_ok=True)
    (out / "poses").mkdir(parents=True, exist_ok=True)

    records = list(SeqIO.parse(args.input, "fasta"))
    if args.chunk_index is not None and args.num_chunks:
        import math
        per = int(math.ceil(len(records) / float(args.num_chunks)))
        s, e = args.chunk_index * per, min((args.chunk_index + 1) * per, len(records))
        records = records[s:e]
        print(f"chunk {args.chunk_index}/{args.num_chunks}: [{s}:{e})")

    rows: List[Dict] = []
    for i, rec in enumerate(records, start=1):
        row = {c: "" for c in COLUMNS}
        row.update(sequence_id=rec.id, passed=False, status="ok")
        apo = os.path.join(args.structures_dir, f"{rec.id}.pdb")
        if not os.path.exists(apo):
            row.update(status="missing_structure"); rows.append(row); continue
        try:
            R, T, n_anchor, rmsd, residues = superpose_reference_onto_candidate(
                reference, apo, str(rec.seq))
        except SiteError as exc:
            row.update(status="superpose_failed", notes=str(exc)); rows.append(row); continue
        row.update(anchors_mapped=n_anchor, site_rmsd_A=round(rmsd, 2))

        fad_p = fad_xyz @ R + T
        nad_p = nad_xyz @ R + T
        prot = np.asarray([a.coord for r in residues for a in r], dtype=float)
        row["fad_protein_clashes"] = int(
            (np.linalg.norm(fad_p[:, None, :] - prot[None, :, :], axis=-1).min(axis=1) < CLASH_A).sum())

        holo = str(out / "receptors" / f"{rec.id}.pdb")
        write_holo_pdb(apo, list(zip(fad_names, fad_el, fad_p)), holo,
                       max((r.id[1] for r in residues), default=0) + 1)
        try:
            mol = build_nadh_at(nad_p, nad_el, args.nadh_template)
        except SiteError as exc:
            row.update(status="ligand_build_failed", notes=str(exc)); rows.append(row); continue

        placed_heavy = heavy_coords(mol)
        # Identify C4 in the rebuilt molecule as the heavy atom nearest the
        # crystallographic C4N it was built onto.
        d = np.linalg.norm(placed_heavy - nad_p[c4_i], axis=1)
        c4_pos = placed_heavy[int(d.argmin())]
        row["c4_n5_placed_A"] = round(float(np.linalg.norm(c4_pos - fad_p[n5_i])), 2)
        row["nadh_protein_clashes"] = int(
            (np.linalg.norm(placed_heavy[:, None, :] - prot[None, :, :], axis=-1).min(axis=1) < CLASH_A).sum())
        row["nadh_fad_clashes"] = int(
            (np.linalg.norm(placed_heavy[:, None, :] - fad_p[None, :, :], axis=-1).min(axis=1) < CLASH_A).sum())

        try:
            rec_q = receptor_to_pdbqt(holo, str(out / "receptors" / f"{rec.id}.pdbqt"))
            lig_q = mol_to_pdbqt(mol, str(out / "ligands" / f"{rec.id}_nadh.pdbqt"))
            v = Vina(sf_name="vina", seed=42, verbosity=0)
            v.set_receptor(rec_q)
            v.set_ligand_from_file(lig_q)
            v.compute_vina_maps(center=list(nad_p.mean(axis=0)),
                                box_size=[BOX_EDGE_A] * 3)
            e_placed = float(v.score()[0])
            v.optimize(max_steps=args.opt_steps)
            pose_out = str(out / "poses" / f"{rec.id}_nadh_relaxed.pdbqt")
            v.write_pose(pose_out, overwrite=True)
            e_relaxed = float(v.score()[0])
        except Exception as exc:                     # noqa: BLE001
            row.update(status="vina_failed", notes=str(exc)[:150]); rows.append(row); continue

        relaxed = []
        for line in open(pose_out):
            if line[:6] in ("ATOM  ", "HETATM") and line[77:79].strip() not in ("H", "HD"):
                relaxed.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        relaxed = np.asarray(relaxed) if relaxed else placed_heavy
        shift = float(np.linalg.norm(relaxed.mean(axis=0) - placed_heavy.mean(axis=0)))
        d2 = np.linalg.norm(relaxed - c4_pos, axis=1)
        c4_relaxed = relaxed[int(d2.argmin())]

        row.update(score_placed=round(e_placed, 2), score_relaxed=round(e_relaxed, 2),
                   strain_relieved=round(e_placed - e_relaxed, 2),
                   ligand_shift_A=round(shift, 2),
                   c4_n5_relaxed_A=round(float(np.linalg.norm(c4_relaxed - fad_p[n5_i])), 2))
        row["passed"] = (row["c4_n5_relaxed_A"] <= args.max_c4_n5
                         and row["nadh_protein_clashes"] < 10)
        rows.append(row)
        if i % 25 == 0 or i == len(records):
            print(f"  {i}/{len(records)}", flush=True)

    os.makedirs(os.path.dirname(os.path.abspath(args.scores_file)) or ".", exist_ok=True)
    with open(args.scores_file, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS); w.writeheader(); w.writerows(rows)
    from collections import Counter
    print(f"\nplaced-and-scored {len(rows)}; passed {sum(1 for r in rows if r['passed'])}")
    for s, n in sorted(Counter(r["status"] for r in rows).items()):
        print(f"    {s:22s} {n}")
    print(f"  -> {args.scores_file}")


if __name__ == "__main__":
    main()
