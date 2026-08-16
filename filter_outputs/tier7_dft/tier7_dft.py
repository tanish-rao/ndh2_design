"""
Tier 7 Filter: Density Functional Theory (DFT) on the ligand-binding site.

Rebuilt 2026-08-03. The previous implementation built its QM region by
collecting individual PDB ATOM lines within 6 A of the centroid of *all* docked
poses. That produced a cloud of disconnected heavy atoms with severed bonds and
no hydrogens, run at a hard-coded charge of 0 with a multiplicity guessed from
a partial element table. The resulting SCFs were spin-contaminated and had no
real gap, so ORCA reported occupied/virtual pairs separated by exactly its
0.1 Eh level shift (2.7211 eV) in 31 of 58 runs -- above the 2.0 eV threshold,
so every one of those failures was scored as a pass.

What this version does instead:
  * protonates the whole receptor once with residue templates (PDBFixer);
  * selects whole residues by minimum atom-to-ligand distance, from MODEL 1 of
    the docking pose only;
  * truncates cleanly and caps every severed bond with a hydrogen link atom;
  * includes the ligand in the QM region, so the calculation actually describes
    the binding site rather than bare protein fragments;
  * derives the formal charge from residue templates and refuses to run when
    the electron count is odd, instead of silently becoming a radical;
  * validates the ORCA run (exit code, SCF convergence, normal termination) and
    marks level-shift artifacts invalid rather than passing them.

See TIER7_REBUILD.md for the full rationale and for how to re-run.

Prerequisites:
  - ORCA 6.x
  - PDBFixer + OpenMM (protonation), or Open Babel as a fallback backend
  - Biopython, NumPy
  - ESMFold PDB structures (Tier 3 / Tier 5) and Vina poses (Tier 6)
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
from pathlib import Path
from typing import Dict, List, Optional

from Bio import SeqIO

try:  # allow both "python tier7_dft.py" and "from tier7_dft import ..."
    from qm_region import (QMRegionError, build_qm_region, load_ligand_pose,
                           protonate_receptor, truncate_ligand, write_region_pdb)
    from orca_io import DEFAULT_ORCA, OrcaError, parse_orca_output, run_orca, write_orca_input
except ImportError:  # pragma: no cover
    from .qm_region import (QMRegionError, build_qm_region, load_ligand_pose,
                            protonate_receptor, truncate_ligand, write_region_pdb)
    from .orca_io import (DEFAULT_ORCA, OrcaError, parse_orca_output, run_orca,
                          write_orca_input)


LIGANDS = ("nadh", "dhna", "fad")

SCORE_COLUMNS = [
    "sequence_id", "status", "passed", "homo_eV", "lumo_eV", "gap_eV", "gap_Eh",
    "homo_spin", "lumo_spin", "charge", "multiplicity", "n_atoms", "n_residues",
    "n_link_atoms", "n_ligand_atoms", "ligand_core_mode", "scf_converged",
    "terminated_normally", "s2_deviation", "negative_gap_warnings", "returncode",
    "notes",
]


def _find_pose(docking_dir: str, seq_id: str, ligand: str,
               pose_suffix: Optional[str]) -> Optional[str]:
    """Locate a docking pose, searching chunk_* subdirectories if needed."""
    suffix = pose_suffix or f"_{ligand}_out.pdbqt"
    direct = os.path.join(docking_dir, f"{seq_id}{suffix}")
    if os.path.exists(direct):
        return direct
    for path in Path(docking_dir).glob(f"*/{seq_id}{suffix}"):
        return str(path)
    return None


def _find_ligand_template(docking_dir: str, ligand: str,
                          explicit: Optional[str]) -> Optional[str]:
    """
    Locate the ligand SDF that Tier 6 prepared.

    This file carries the bond orders and the full hydrogen set; the PDBQT pose
    carries neither, and cannot be used on its own to reconstruct them.
    """
    if explicit:
        return explicit if os.path.exists(explicit) else None
    direct = os.path.join(docking_dir, f"{ligand}.sdf")
    if os.path.exists(direct):
        return direct
    for path in Path(docking_dir).glob(f"*/{ligand}.sdf"):
        return str(path)
    return None


def filter_by_dft(
    input_fasta: str,
    output_fasta: str,
    structures_dir: str,
    docking_dir: str,
    min_homo_lumo_gap: float = 2.0,
    scores_file: Optional[str] = None,
    work_dir: str = "dft_work",
    *,
    ligand: str = "nadh",
    pose_suffix: Optional[str] = None,
    ligand_template: Optional[str] = None,
    ligand_core: str = "auto",
    ligand_core_smarts: Optional[str] = None,
    cutoff: float = 4.0,
    region_mode: str = "sidechain",
    protonate_backend: str = "pdbfixer",
    ph: float = 7.4,
    ligand_charge: Optional[int] = None,
    include_ligand: bool = True,
    max_qm_atoms: int = 300,
    nprocs: int = 1,
    maxcore_mb: int = 4000,
    functional: str = "B3LYP",
    basis: str = "def2-SVP",
    solvent: Optional[str] = "water",
    orca_exe: str = DEFAULT_ORCA,
    timeout: Optional[int] = None,
    dry_run: bool = False,
) -> List:
    """
    Filter sequences by the HOMO-LUMO gap of their ligand-binding site.

    Only results with status "ok" are eligible to pass. Level-shift artifacts,
    unconverged SCFs and unbuildable regions are recorded and excluded, never
    passed through on the strength of an imposed gap value.
    """
    work = Path(work_dir)
    work.mkdir(parents=True, exist_ok=True)
    protonated_dir = work / "protonated"
    regions_dir = work / "regions"
    calc_dir = work / "calc"
    for directory in (protonated_dir, regions_dir, calc_dir):
        directory.mkdir(parents=True, exist_ok=True)

    template = _find_ligand_template(docking_dir, ligand, ligand_template)
    if template is None:
        raise FileNotFoundError(
            f"Could not find the Tier 6 ligand template '{ligand}.sdf' under "
            f"{docking_dir}. It defines the ligand's bond orders and hydrogens, "
            "which the PDBQT pose does not record. Pass --ligand_template."
        )
    print(f"Ligand template: {template}")

    records = list(SeqIO.parse(input_fasta, "fasta"))
    passed, rows, region_meta = [], [], {}

    for i, record in enumerate(records, start=1):
        seq_id = record.id
        row = {column: "" for column in SCORE_COLUMNS}
        row["sequence_id"] = seq_id
        row["passed"] = False

        pdb_file = os.path.join(structures_dir, f"{seq_id}.pdb")
        pose_file = _find_pose(docking_dir, seq_id, ligand, pose_suffix)

        if not os.path.exists(pdb_file) or pose_file is None:
            row["status"] = "missing_input"
            row["notes"] = ("structure missing" if not os.path.exists(pdb_file)
                            else f"no {ligand} pose found")
            rows.append(row)
            print(f"  [{i}/{len(records)}] {seq_id}: {row['notes']}, skipping")
            continue

        print(f"  [{i}/{len(records)}] {seq_id}: building QM region...")
        try:
            protonated = protonate_receptor(
                pdb_file, str(protonated_dir / f"{seq_id}.pdb"), ph, protonate_backend)
            ligand_mol, _ = load_ligand_pose(pose_file, template, model=1)
            ligand_atoms, core_charge, ligand_meta = truncate_ligand(
                ligand_mol, ligand_core, ligand, ligand_core_smarts)
            charge = core_charge if ligand_charge is None else ligand_charge
            atoms, meta = build_qm_region(
                protonated, ligand_atoms, cutoff=cutoff, region_mode=region_mode,
                include_ligand=include_ligand, ligand_charge=charge)
            meta.update(ligand_meta)
        except (QMRegionError, OSError) as exc:
            row["status"] = "region_failed"
            row["notes"] = str(exc)
            rows.append(row)
            print(f"      region failed: {exc}")
            continue

        region_meta[seq_id] = meta
        row.update({
            "charge": meta["charge"], "multiplicity": meta["multiplicity"],
            "n_atoms": meta["n_atoms"], "n_residues": meta["n_residues"],
            "n_link_atoms": meta["n_link_atoms"],
            "n_ligand_atoms": meta["n_ligand_atoms"],
            "ligand_core_mode": meta.get("ligand_core_mode", ""),
        })
        write_region_pdb(atoms, str(regions_dir / f"{seq_id}_region.pdb"))

        if meta["n_atoms"] > max_qm_atoms:
            row["status"] = "region_too_large"
            row["notes"] = f"{meta['n_atoms']} atoms exceeds --max_qm_atoms {max_qm_atoms}"
            rows.append(row)
            print(f"      {row['notes']}, skipping")
            continue

        seq_calc_dir = calc_dir / seq_id
        seq_calc_dir.mkdir(parents=True, exist_ok=True)
        orca_input = str(seq_calc_dir / f"{seq_id}.inp")
        orca_output = str(seq_calc_dir / f"{seq_id}.out")
        write_orca_input(
            atoms, orca_input, charge=meta["charge"],
            multiplicity=meta["multiplicity"], functional=functional, basis=basis,
            solvent=solvent, nprocs=nprocs, maxcore_mb=maxcore_mb)

        if dry_run:
            row["status"] = "region_built"
            row["notes"] = "dry run: ORCA not executed"
            rows.append(row)
            print(f"      region: {meta['n_atoms']} atoms, {meta['n_residues']} residues, "
                  f"charge {meta['charge']:+d} (dry run)")
            continue

        print(f"      running ORCA on {meta['n_atoms']} atoms "
              f"(charge {meta['charge']:+d}, mult {meta['multiplicity']})...")
        try:
            returncode = run_orca(orca_input, orca_output, orca_exe=orca_exe, timeout=timeout)
        except (OrcaError, subprocess.TimeoutExpired) as exc:
            row["status"] = "orca_failed"
            row["notes"] = str(exc)
            rows.append(row)
            print(f"      ORCA failed: {exc}")
            continue

        result = parse_orca_output(orca_output, returncode=returncode)
        for key in ("homo_eV", "lumo_eV", "gap_eV", "gap_Eh", "homo_spin", "lumo_spin",
                    "scf_converged", "terminated_normally", "s2_deviation",
                    "negative_gap_warnings", "returncode", "notes"):
            row[key] = result[key]
        row["status"] = result["status"]

        if result["status"] == "ok" and result["gap_eV"] >= min_homo_lumo_gap:
            row["passed"] = True
            passed.append(record)
        rows.append(row)
        gap_text = "n/a" if result["gap_eV"] is None else f"{result['gap_eV']:.4f} eV"
        print(f"      status={result['status']} gap={gap_text} passed={row['passed']}")

    SeqIO.write(passed, output_fasta, "fasta")

    if scores_file:
        os.makedirs(os.path.dirname(os.path.abspath(scores_file)) or ".", exist_ok=True)
        with open(scores_file, "w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=SCORE_COLUMNS)
            writer.writeheader()
            for row in rows:
                writer.writerow(row)
        print(f"  DFT scores saved to {scores_file}")

    meta_path = work / "region_metadata.json"
    with open(meta_path, "w") as fh:
        json.dump(region_meta, fh, indent=2)

    counts: Dict[str, int] = {}
    for row in rows:
        counts[row["status"]] = counts.get(row["status"], 0) + 1

    print(f"\nDFT filter (HOMO-LUMO gap >= {min_homo_lumo_gap} eV, ligand={ligand}):")
    print(f"  Input:   {len(records)} sequences")
    print(f"  Passed:  {len(passed)}")
    for status in sorted(counts):
        print(f"    {status:22s} {counts[status]}")
    print(f"  Region metadata: {meta_path}")
    print(f"  Output:  {output_fasta}")
    return passed


def main():
    parser = argparse.ArgumentParser(
        description="Filter sequences by DFT electronic properties of the binding site.")
    parser.add_argument("--input", required=True, help="Input FASTA file")
    parser.add_argument("--output", required=True, help="Output FASTA file")
    parser.add_argument("--structures_dir", required=True, help="Directory with ESMFold PDB structures")
    parser.add_argument("--docking_dir", required=True,
                        help="Directory with Tier 6 poses (chunk_* subdirectories are searched)")
    parser.add_argument("--min_gap", type=float, default=2.0, help="Min HOMO-LUMO gap in eV (default: 2.0)")
    parser.add_argument("--scores_file", default=None, help="Save DFT scores to CSV")
    parser.add_argument("--work_dir", default="dft_work", help="Working directory")

    region = parser.add_argument_group("QM region")
    region.add_argument("--ligand", default="nadh", choices=LIGANDS,
                        help="Which Tier 6 pose defines the site (default: nadh)")
    region.add_argument("--pose_suffix", default=None,
                        help="Override pose filename suffix (default: _<ligand>_out.pdbqt)")
    region.add_argument("--ligand_template", default=None,
                        help="Ligand SDF from Tier 6 (default: <docking_dir>/**/<ligand>.sdf)")
    region.add_argument("--ligand_core", default="auto", choices=("auto", "none", "smarts"),
                        help="Truncate the ligand to its redox-active core (default: auto). "
                             "'none' keeps the whole cofactor and roughly triples region size.")
    region.add_argument("--ligand_core_smarts", default=None,
                        help="Custom core SMARTS, used with --ligand_core smarts")
    region.add_argument("--cutoff", type=float, default=4.0,
                        help="Residue selection cutoff in A from any ligand atom (default: 4.0)")
    region.add_argument("--region_mode", default="sidechain", choices=("sidechain", "residue"),
                        help="Truncation scheme (default: sidechain)")
    region.add_argument("--protonate_backend", default="pdbfixer",
                        choices=("pdbfixer", "obabel", "none"))
    region.add_argument("--ph", type=float, default=7.4, help="Protonation pH (default: 7.4)")
    region.add_argument("--ligand_charge", type=int, default=None,
                        help="Override ligand formal charge (default: per-ligand table)")
    region.add_argument("--exclude_ligand", action="store_true",
                        help="Build the region without the ligand (diagnostic only)")
    region.add_argument("--max_qm_atoms", type=int, default=300,
                        help="Skip regions larger than this (default: 300)")

    qm = parser.add_argument_group("QM settings")
    qm.add_argument("--functional", default="B3LYP")
    qm.add_argument("--basis", default="def2-SVP")
    qm.add_argument("--solvent", default="water", help="CPCM solvent, or 'none'")
    qm.add_argument("--nprocs", type=int, default=1)
    qm.add_argument("--maxcore_mb", type=int, default=4000)
    qm.add_argument("--orca_exe", default=DEFAULT_ORCA)
    qm.add_argument("--timeout", type=int, default=None, help="Per-calculation timeout in seconds")
    qm.add_argument("--dry_run", action="store_true",
                    help="Build regions and write ORCA inputs without running ORCA")

    args = parser.parse_args()

    filter_by_dft(
        args.input, args.output, args.structures_dir, args.docking_dir,
        args.min_gap, args.scores_file, args.work_dir,
        ligand=args.ligand, pose_suffix=args.pose_suffix,
        ligand_template=args.ligand_template, ligand_core=args.ligand_core,
        ligand_core_smarts=args.ligand_core_smarts, cutoff=args.cutoff,
        region_mode=args.region_mode, protonate_backend=args.protonate_backend,
        ph=args.ph, ligand_charge=args.ligand_charge,
        include_ligand=not args.exclude_ligand, max_qm_atoms=args.max_qm_atoms,
        nprocs=args.nprocs, maxcore_mb=args.maxcore_mb, functional=args.functional,
        basis=args.basis, solvent=None if args.solvent == "none" else args.solvent,
        orca_exe=args.orca_exe, timeout=args.timeout, dry_run=args.dry_run,
    )


if __name__ == "__main__":
    main()
