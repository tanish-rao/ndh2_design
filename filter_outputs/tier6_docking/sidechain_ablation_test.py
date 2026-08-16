"""
Diagnostic: is the NADH score dominated by side-chain rotamer prediction error?

The parent enzyme scores +12.09 against a median of -7.47 for the designs, and
its three worst contacts are all with Phe170 - a residue of the GSGFTG
NAD-binding motif whose side chain ESMFold placed into the nicotinamide's space
because it predicted an apo structure. If that is the dominant term, then
truncating pocket side chains to alanine (keeping backbone and CB) should make
the parent look normal, because the backbone - the reliable part of a predicted
structure - is unobstructed.

This is a diagnostic, not a production scorer. It answers one question: are we
ranking designs on rotamer luck? If yes, flexible-side-chain docking is worth
building. If the parent stays anomalous even with the side chains gone, the
problem is backbone-level and no amount of rotamer relief will fix it.

Both the intact and the ablated receptor are scored for every input, so each
candidate is its own control.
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
from typing import List

import numpy as np

warnings.filterwarnings("ignore")
_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
sys.path.insert(0, os.path.join(_HERE, "..", "tier7_dft"))

from binding_site import DEFAULT_ANCHOR_RADIUS_A, DEFAULT_REFERENCE_PDB, load_reference  # noqa: E402
from build_holo_receptors import superpose_reference_onto_candidate, write_holo_pdb  # noqa: E402
from place_and_score import (BOX_EDGE_A, DEFAULT_PAIR_JSON, build_nadh_at,  # noqa: E402
                             heavy_coords, load_pair, mol_to_pdbqt,
                             receptor_to_pdbqt)

KEEP = {"N", "CA", "C", "O", "OXT", "CB"}      # backbone + CB survive ablation
COLUMNS = ["sequence_id", "score_intact", "score_ablated", "improvement",
           "n_ablated_residues", "c4_n5_intact_A", "c4_n5_ablated_A", "notes"]


def ablate(holo_pdb: str, nadh_xyz: np.ndarray, out_pdb: str, radius: float = 5.0) -> int:
    """Truncate to alanine every protein residue with an atom within `radius` of NADH."""
    from Bio.PDB import PDBParser

    chain = list(PDBParser(QUIET=True).get_structure("h", holo_pdb)[0])[0]
    targets = set()
    for residue in chain:
        if residue.id[0] != " ":
            continue
        coords = np.asarray([a.coord for a in residue], dtype=float)
        if coords.size and np.linalg.norm(
                coords[:, None, :] - nadh_xyz[None, :, :], axis=-1).min() <= radius:
            targets.add(residue.id[1])

    with open(holo_pdb) as src, open(out_pdb, "w") as dst:
        for line in src:
            if line.startswith("ATOM"):
                try:
                    resseq = int(line[22:26])
                except ValueError:
                    dst.write(line); continue
                if resseq in targets and line[12:16].strip() not in KEEP:
                    continue
            dst.write(line)
    return len(targets)


def score_pose(receptor_pdbqt: str, ligand_pdbqt: str, center, opt_steps: int):
    from vina import Vina
    v = Vina(sf_name="vina", seed=42, verbosity=0)
    v.set_receptor(receptor_pdbqt)
    v.set_ligand_from_file(ligand_pdbqt)
    v.compute_vina_maps(center=list(center), box_size=[BOX_EDGE_A] * 3)
    v.optimize(max_steps=opt_steps)
    return float(v.score()[0])


def main():
    ap = argparse.ArgumentParser(description="Side-chain ablation diagnostic.")
    ap.add_argument("--input", required=True)
    ap.add_argument("--structures_dir", required=True)
    ap.add_argument("--out_dir", required=True)
    ap.add_argument("--scores_file", required=True)
    ap.add_argument("--nadh_template", required=True)
    ap.add_argument("--pair_json", default=DEFAULT_PAIR_JSON)
    ap.add_argument("--reference_pdb", default=DEFAULT_REFERENCE_PDB)
    ap.add_argument("--opt_steps", type=int, default=2000)
    ap.add_argument("--radius", type=float, default=5.0)
    args = ap.parse_args()

    from Bio import SeqIO

    reference = load_reference(args.reference_pdb, DEFAULT_ANCHOR_RADIUS_A)
    (fad_names, fad_el, fad_xyz), (nad_names, nad_el, nad_xyz), meta = load_pair(args.pair_json)
    n5_i, c4_i = fad_names.index("N5"), nad_names.index("C4N")

    out = Path(args.out_dir)
    for sub in ("intact", "ablated", "ligands"):
        (out / sub).mkdir(parents=True, exist_ok=True)

    rows: List[dict] = []
    for record in SeqIO.parse(args.input, "fasta"):
        row = {c: "" for c in COLUMNS}
        row["sequence_id"] = record.id
        apo = os.path.join(args.structures_dir, f"{record.id}.pdb")
        if not os.path.exists(apo):
            row["notes"] = "missing structure"; rows.append(row); continue
        try:
            R, T, _, _, residues = superpose_reference_onto_candidate(
                reference, apo, str(record.seq))
            fad_p, nad_p = fad_xyz @ R + T, nad_xyz @ R + T
            holo = str(out / "intact" / f"{record.id}.pdb")
            write_holo_pdb(apo, list(zip(fad_names, fad_el, fad_p)), holo,
                           max((r.id[1] for r in residues), default=0) + 1)
            mol = build_nadh_at(nad_p, nad_el, args.nadh_template)
            lig = mol_to_pdbqt(mol, str(out / "ligands" / f"{record.id}.pdbqt"))
            heavy = heavy_coords(mol)

            abl = str(out / "ablated" / f"{record.id}.pdb")
            n_abl = ablate(holo, heavy, abl, args.radius)

            centre = nad_p.mean(axis=0)
            e_intact = score_pose(receptor_to_pdbqt(holo, holo.replace(".pdb", ".pdbqt")),
                                  lig, centre, args.opt_steps)
            e_abl = score_pose(receptor_to_pdbqt(abl, abl.replace(".pdb", ".pdbqt")),
                               lig, centre, args.opt_steps)
            row.update(score_intact=round(e_intact, 2), score_ablated=round(e_abl, 2),
                       improvement=round(e_intact - e_abl, 2), n_ablated_residues=n_abl)
        except Exception as exc:                    # noqa: BLE001
            row["notes"] = str(exc)[:150]
        rows.append(row)
        print(f"  {row['sequence_id']:28s} intact {row['score_intact']:>7} "
              f"-> ablated {row['score_ablated']:>7}  ({row['n_ablated_residues']} residues)",
              flush=True)

    os.makedirs(os.path.dirname(os.path.abspath(args.scores_file)) or ".", exist_ok=True)
    with open(args.scores_file, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS); w.writeheader(); w.writerows(rows)
    print(f"\n-> {args.scores_file}")


if __name__ == "__main__":
    main()
