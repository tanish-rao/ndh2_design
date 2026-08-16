"""
Tier 6 Filter: Molecular Docking with NADH and DHNA (+ optional FAD as Step 6.1)

Rebuilt 2026-08-04. The previous version centred a 25 A docking box on the
geometric centre of the whole protein. For NDH-2 that is not the active site:
in the parent holo structure the flavin lies 16.5 A from the protein centroid,
so a +-12.5 A box centred there cannot contain it. Docking was effectively
blind, and 16 of 128 candidates returned positive (clashing) binding energies
which were nonetheless written to the scores file and compared as if they were
affinities.

What this version does instead:
  * locates the flavin site in each candidate by mapping the cofactor-binding
    residues of a reference holo structure onto it (see binding_site.py), and
    reports the evidence for that location;
  * refuses to dock a candidate whose site cannot be located reliably, rather
    than falling back to an arbitrary point;
  * sizes the box per ligand, since FAD and NADH are extended dinucleotides
    that reach ~17 A from the flavin while DHNA is a small bicyclic;
  * treats a non-negative Vina score as a docking failure rather than a result;
  * ships a correct FAD structure. The previous hard-coded FAD SMILES parsed to
    C24H27N13O15P2 - a chimera of a cytosine-like ring, a pteridine and two
    ribofuranoses - not FAD (C27H33N9O15P2). Runs that passed --fad_smiles
    explicitly were unaffected; anything relying on the default was not
    docking FAD at all.

Substrates: NADH (electron donor), DHNA (quinone-analogue acceptor),
optionally FAD (cofactor pocket profiling, not gating by default).

Prerequisites:
  - ESMFold PDB structures (Tier 3 / Tier 5)
  - AutoDock Vina Python bindings, Open Babel
  - A reference holo structure with FAD bound (parent_info/)
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import subprocess
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from Bio import SeqIO

try:
    from binding_site import (DEFAULT_ANCHOR_RADIUS_A, DEFAULT_REFERENCE_PDB,
                              SiteError, box_size_for, load_reference,
                              locate_site, save_reference_summary)
except ImportError:  # pragma: no cover
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from binding_site import (DEFAULT_ANCHOR_RADIUS_A, DEFAULT_REFERENCE_PDB,
                              SiteError, box_size_for, load_reference,
                              locate_site, save_reference_summary)


NADH_SMILES = ("C1C=CN(C=C1C(=O)N)[C@H]2[C@@H]([C@@H]([C@H](O2)COP(=O)(O)OP(=O)(O)"
               "OC[C@@H]3[C@H]([C@H]([C@@H](O3)N4C=NC5=C(N=CN=C54)N)O)O)O)O")

# 1,4-dihydroxy-2-naphthoate at pH 7.4: the carboxylic acid (pKa ~3) is
# ionised and the phenols (pKa ~9) are not. The previous run inverted this,
# passing --dhna_smiles with a phenolate and a neutral COOH.
DHNA_SMILES = "C1=CC=C2C(=C1)C(=CC(=C2O)C(=O)[O-])O"

# Genuine FAD: isoalloxazine + ribityl + ADP (C27H33N9O15P2).
FAD_SMILES = ("CC1=CC2=C(C=C1C)N(C3=NC(=O)NC(=O)C3=N2)C[C@@H]([C@@H]([C@@H]"
              "(COP(=O)(O)OP(=O)(O)OC[C@@H]4[C@H]([C@H]([C@@H](O4)N5C=NC6=C"
              "(N=CN=C65)N)O)O)O)O)O")

LIGAND_SMILES = {"nadh": NADH_SMILES, "dhna": DHNA_SMILES, "fad": FAD_SMILES}

SCORE_COLUMNS = [
    "sequence_id", "status", "passed",
    "nadh_energy", "dhna_energy", "fad_energy",
    "nadh_status", "dhna_status", "fad_status",
    "site_x", "site_y", "site_z", "site_status", "anchors_mapped", "anchors_total",
    "anchor_fraction", "anchor_rog_A", "site_rmsd_A", "identity_to_reference",
    "site_notes", "notes",
]


def prepare_ligand(smiles: str, output_pdbqt: str, ligand_name: str = "LIG") -> str:
    """Convert SMILES to PDBQT using Open Babel."""
    sdf_file = output_pdbqt.replace(".pdbqt", ".sdf")
    pdb_file = output_pdbqt.replace(".pdbqt", ".pdb")

    result = subprocess.run(
        ["obabel", f"-:{smiles}", "-O", sdf_file, "--gen3d", "--best", "-h"],
        capture_output=True, text=True)
    if result.returncode != 0:
        print(f"  Warning: obabel 3D generation for {ligand_name}: {result.stderr.strip()[:200]}")

    subprocess.run(["obabel", sdf_file, "-O", pdb_file, "-h"],
                   capture_output=True, text=True)
    subprocess.run(["obabel", pdb_file, "-O", output_pdbqt, "-xh"],
                   capture_output=True, text=True)

    if not os.path.exists(output_pdbqt) or os.path.getsize(output_pdbqt) == 0:
        raise RuntimeError(f"Ligand preparation produced no PDBQT for {ligand_name}")
    return output_pdbqt


def prepare_receptor(pdb_file: str, output_pdbqt: str) -> str:
    """Prepare receptor PDBQT using Open Babel."""
    result = subprocess.run(["obabel", pdb_file, "-O", output_pdbqt, "-xr"],
                            capture_output=True, text=True)
    if result.returncode != 0 or not os.path.exists(output_pdbqt):
        raise RuntimeError(f"Receptor preparation failed: {result.stderr.strip()[:200]}")
    return output_pdbqt


def run_vina(receptor_pdbqt: str, ligand_pdbqt: str, output_pdbqt: str,
             center: Sequence[float], box_size: Sequence[float],
             exhaustiveness: int = 16, n_poses: int = 5,
             seed: int = 42) -> Tuple[Optional[float], str]:
    """
    Dock one ligand and return (best_energy, status).

    A non-negative best score means the ligand could not be placed without
    clashing - usually because the box does not enclose a real pocket. That is
    a failed docking, not a weak affinity, so it is reported as such instead of
    being passed on as a number to compare.
    """
    from vina import Vina

    try:
        v = Vina(sf_name="vina", seed=seed, verbosity=0)
        v.set_receptor(receptor_pdbqt)
        v.set_ligand_from_file(ligand_pdbqt)
        v.compute_vina_maps(center=list(center), box_size=list(box_size))
        v.dock(exhaustiveness=exhaustiveness, n_poses=n_poses)
        energies = v.energies()
    except Exception as exc:                      # noqa: BLE001 - Vina raises broadly
        return None, f"vina_error: {str(exc)[:120]}"

    if energies is None or len(energies) == 0:
        return None, "no_pose"

    best = float(energies[0][0])
    if not math.isfinite(best):
        return None, "non_finite"
    if best >= 0.0:
        return best, "clash"

    try:
        v.write_poses(output_pdbqt, n_poses=n_poses, overwrite=True)
    except Exception as exc:                      # noqa: BLE001
        return best, f"pose_write_failed: {str(exc)[:80]}"
    return best, "ok"


def filter_by_docking(
    input_fasta: str,
    output_fasta: str,
    structures_dir: str,
    min_nadh_energy: float = -7.0,
    min_dhna_energy: float = -7.0,
    scores_file: Optional[str] = None,
    work_dir: str = "docking_work",
    *,
    include_fad: bool = False,
    fad_smiles: Optional[str] = None,
    fad_pdbqt_path: Optional[str] = None,
    dhna_smiles_override: Optional[str] = None,
    nadh_smiles_override: Optional[str] = None,
    reference_pdb: str = DEFAULT_REFERENCE_PDB,
    anchor_radius: float = DEFAULT_ANCHOR_RADIUS_A,
    box_size: Optional[float] = None,
    min_anchor_fraction: float = 0.6,
    max_anchor_rog: float = 18.0,
    exhaustiveness: int = 16,
    seed: int = 42,
    decoy_ligands: Optional[List[str]] = None,
    dry_run: bool = False,
    chunk_index: Optional[int] = None,
    num_chunks: Optional[int] = None,
) -> List:
    """
    Filter sequences by docking scores at the located flavin site.

    A candidate passes only when both NADH and DHNA dock successfully and both
    energies meet their thresholds. Candidates whose site cannot be located, or
    whose docking clashes, are recorded with an explanatory status and excluded.
    """
    work = Path(work_dir)
    work.mkdir(parents=True, exist_ok=True)

    reference = load_reference(reference_pdb, anchor_radius)
    print(f"Site reference: {reference.path}")
    print(f"  {reference.n_anchors} anchor residues within {anchor_radius} A of the flavin")
    print(f"  flavin centre to anchor centroid: "
          f"{float(((reference.flavin_center - reference.anchor_centroid) ** 2).sum() ** 0.5):.2f} A")
    save_reference_summary(reference, str(work / "site_reference.json"))

    records = [(r.id, r) for r in SeqIO.parse(input_fasta, "fasta")]
    total_all = len(records)
    if chunk_index is not None and num_chunks is not None and num_chunks > 0:
        per = int(math.ceil(total_all / float(num_chunks))) if total_all else 0
        start, end = chunk_index * per, min((chunk_index + 1) * per, total_all)
        records = records[start:end]
        print(f"Processing chunk {chunk_index}/{num_chunks}: [{start}:{end}) of {total_all}")

    ligands: Dict[str, str] = {}
    if not dry_run:
        print("Preparing ligands...")
        ligands["nadh"] = prepare_ligand(
            nadh_smiles_override or NADH_SMILES, str(work / "nadh.pdbqt"), "NADH")
        ligands["dhna"] = prepare_ligand(
            dhna_smiles_override or DHNA_SMILES, str(work / "dhna.pdbqt"), "DHNA")
        if include_fad:
            ligands["fad"] = (fad_pdbqt_path if fad_pdbqt_path else prepare_ligand(
                fad_smiles or FAD_SMILES, str(work / "fad.pdbqt"), "FAD"))
        for spec in (decoy_ligands or []):
            name, _, smiles = spec.partition("=")
            name = name.strip().lower()
            if not smiles:
                raise ValueError(f"--decoy_ligand needs NAME=SMILES, got: {spec}")
            ligands[name] = prepare_ligand(smiles, str(work / f"{name}.pdbqt"), name.upper())

    gating = ["nadh", "dhna"]
    thresholds = {"nadh": min_nadh_energy, "dhna": min_dhna_energy}
    passed, rows = [], []

    for i, (seq_id, record) in enumerate(records, start=1):
        row = {column: "" for column in SCORE_COLUMNS}
        row.update({"sequence_id": seq_id, "passed": False, "status": "ok"})
        pdb_file = os.path.join(structures_dir, f"{seq_id}.pdb")

        if not os.path.exists(pdb_file):
            row.update({"status": "missing_structure", "notes": f"no {pdb_file}"})
            rows.append(row)
            print(f"  [{i}/{len(records)}] {seq_id}: structure missing, skipping")
            continue

        try:
            site = locate_site(reference, pdb_file, str(record.seq),
                               min_anchor_fraction=min_anchor_fraction,
                               max_anchor_rog=max_anchor_rog)
        except SiteError as exc:
            row.update({"status": "site_error", "notes": str(exc)})
            rows.append(row)
            print(f"  [{i}/{len(records)}] {seq_id}: {exc}")
            continue

        row.update(site.as_row())
        if site.status != "ok":
            row.update({"status": site.status,
                        "notes": "not docked: " + site.notes})
            rows.append(row)
            print(f"  [{i}/{len(records)}] {seq_id}: site unreliable ({site.notes}), skipping")
            continue

        print(f"  [{i}/{len(records)}] {seq_id}: site at "
              f"({site.center[0]:.1f}, {site.center[1]:.1f}, {site.center[2]:.1f}) "
              f"anchors {site.n_anchors_mapped}/{site.n_anchors_total} "
              f"RoG {site.anchor_rog_A:.1f} A")

        if dry_run:
            row["status"] = "site_located"
            rows.append(row)
            continue

        seq_work = work / seq_id
        seq_work.mkdir(parents=True, exist_ok=True)
        try:
            receptor = prepare_receptor(pdb_file, str(seq_work / f"{seq_id}_receptor.pdbqt"))
        except RuntimeError as exc:
            row.update({"status": "receptor_failed", "notes": str(exc)})
            rows.append(row)
            continue

        for ligand_name, ligand_pdbqt in ligands.items():
            energy, status = run_vina(
                receptor, ligand_pdbqt,
                str(seq_work / f"{seq_id}_{ligand_name}_out.pdbqt"),
                site.center, box_size_for(ligand_name, box_size),
                exhaustiveness=exhaustiveness, seed=seed)
            row[f"{ligand_name}_energy"] = "" if energy is None else round(energy, 2)
            row[f"{ligand_name}_status"] = status

        failed = [name for name in gating if row[f"{name}_status"] != "ok"]
        if failed:
            row.update({"status": "docking_failed",
                        "notes": "; ".join(f"{n}: {row[f'{n}_status']}" for n in failed)})
        else:
            meets = all(float(row[f"{name}_energy"]) <= thresholds[name] for name in gating)
            row["status"] = "ok"
            row["passed"] = meets
            if meets:
                passed.append(record)

        summary = "  ".join(
            f"{n.upper()}={row[f'{n}_energy'] if row[f'{n}_energy'] != '' else 'NA'}"
            f"({row[f'{n}_status']})" for n in ligands)
        print(f"      {summary}  passed={row['passed']}")
        rows.append(row)

    if not dry_run:
        SeqIO.write(passed, output_fasta, "fasta")

    if scores_file:
        os.makedirs(os.path.dirname(os.path.abspath(scores_file)) or ".", exist_ok=True)
        with open(scores_file, "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=SCORE_COLUMNS)
            writer.writeheader()
            writer.writerows(rows)
        print(f"  Docking scores saved to {scores_file}")

    counts: Dict[str, int] = {}
    for row in rows:
        counts[row["status"]] = counts.get(row["status"], 0) + 1

    print(f"\nDocking filter (NADH <= {min_nadh_energy}, DHNA <= {min_dhna_energy} kcal/mol):")
    print(f"  Input:  {len(records)} sequences")
    print(f"  Passed: {len(passed)}")
    for status in sorted(counts):
        print(f"    {status:22s} {counts[status]}")
    if not dry_run:
        print(f"  Output: {output_fasta}")
    return passed


def main():
    parser = argparse.ArgumentParser(
        description="Filter sequences by docking at the located NDH-2 flavin site.")
    parser.add_argument("--input", required=True, help="Input FASTA file")
    parser.add_argument("--output", required=True, help="Output FASTA file")
    parser.add_argument("--structures_dir", required=True, help="Directory with ESMFold PDBs")
    parser.add_argument("--min_nadh_energy", type=float, default=-7.0)
    parser.add_argument("--min_dhna_energy", type=float, default=-7.0)
    parser.add_argument("--scores_file", default=None)
    parser.add_argument("--work_dir", default="docking_work")

    site = parser.add_argument_group("binding site")
    site.add_argument("--reference_pdb", default=DEFAULT_REFERENCE_PDB,
                      help="Holo structure with FAD bound that defines the site")
    site.add_argument("--anchor_radius", type=float, default=DEFAULT_ANCHOR_RADIUS_A,
                      help="Radius around the flavin for reference anchors (default 10 A)")
    site.add_argument("--box_size", type=float, default=None,
                      help="Override the per-ligand box edge in A")
    site.add_argument("--min_anchor_fraction", type=float, default=0.6,
                      help="Minimum fraction of anchors that must align (default 0.6)")
    site.add_argument("--max_anchor_rog", type=float, default=18.0,
                      help="Max anchor radius of gyration in the candidate (default 18 A)")
    site.add_argument("--dry_run", action="store_true",
                      help="Locate sites and report QC without docking")

    ligand = parser.add_argument_group("ligands")
    ligand.add_argument("--include_fad", action="store_true",
                        help="Also dock FAD (Step 6.1); recorded, not gating")
    ligand.add_argument("--fad_smiles", default=None)
    ligand.add_argument("--fad_pdbqt", dest="fad_pdbqt", default=None)
    ligand.add_argument("--dhna_smiles", dest="dhna_smiles", default=None)
    ligand.add_argument("--nadh_smiles", dest="nadh_smiles", default=None)
    ligand.add_argument("--exhaustiveness", type=int, default=16)
    ligand.add_argument("--seed", type=int, default=42,
                        help="Vina RNG seed; vary across replicates to measure run-to-run noise")
    ligand.add_argument("--decoy_ligand", action="append", default=None,
                        metavar="NAME=SMILES",
                        help="Extra non-substrate ligand to dock as a specificity control; repeatable")

    parser.add_argument("--chunk_index", type=int, default=None)
    parser.add_argument("--num_chunks", type=int, default=None)
    args = parser.parse_args()

    filter_by_docking(
        args.input, args.output, args.structures_dir,
        args.min_nadh_energy, args.min_dhna_energy, args.scores_file, args.work_dir,
        include_fad=args.include_fad, fad_smiles=args.fad_smiles,
        fad_pdbqt_path=args.fad_pdbqt, dhna_smiles_override=args.dhna_smiles,
        nadh_smiles_override=args.nadh_smiles, reference_pdb=args.reference_pdb,
        anchor_radius=args.anchor_radius, box_size=args.box_size,
        min_anchor_fraction=args.min_anchor_fraction, max_anchor_rog=args.max_anchor_rog,
        exhaustiveness=args.exhaustiveness, seed=args.seed,
        decoy_ligands=args.decoy_ligand, dry_run=args.dry_run,
        chunk_index=args.chunk_index, num_chunks=args.num_chunks,
    )


if __name__ == "__main__":
    main()
