"""
Re-audit Tier 7 ORCA outputs produced by the pre-2026-08-03 implementation.

The old driver wrote a scores CSV with no validity information, so a run whose
SCF collapsed onto ORCA's 0.1 Eh level shift is indistinguishable from a real
result. This script re-parses the raw .out files with the corrected parser and
emits a QC table marking which rows are usable.

It does not delete or rewrite anything; it produces an audit CSV alongside a
printed summary so the legacy numbers can be annotated rather than silently
trusted or silently discarded.

Usage:
  python filter_outputs/tier7_dft/audit_legacy_dft.py \
      --work_dir filter_outputs/pipeline_results/tier7/work \
      --scores_csv filter_outputs/pipeline_results/tier7/tier7_dft_scores.csv \
      --output filter_outputs/pipeline_results/tier7/tier7_dft_audit.csv
"""
from __future__ import annotations

import argparse
import csv
import os
from collections import Counter
from pathlib import Path
from typing import Dict, Optional

try:
    from orca_io import parse_orca_output
except ImportError:  # pragma: no cover
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from orca_io import parse_orca_output

COLUMNS = [
    "sequence_id", "out_file", "status", "parse_ok", "usable_for_ranking",
    "invalidated_by", "gap_eV_recomputed", "gap_Eh_recomputed",
    "gap_eV_reported", "gap_matches_reported", "homo_eV", "lumo_eV",
    "homo_spin", "lumo_spin", "n_qm_atoms", "charge", "multiplicity",
    "spin_contaminated", "scf_converged", "terminated_normally",
    "s2_deviation", "negative_gap_warnings", "notes",
]

# Every legacy calculation used the atom-sphere QM region: individual atoms
# within 6 A of a multi-pose centroid, no hydrogens, no bond capping, charge
# fixed at 0, multiplicity guessed from a partial element table, ligand absent.
# A clean parse cannot rescue that, so no legacy row is usable for ranking.
LEGACY_REGION_DEFECT = "atom_sphere_region"

# <S**2> deviation above this indicates a badly spin-contaminated UKS solution.
S2_DEVIATION_LIMIT = 0.1


def _read_reported(scores_csv: Optional[str]) -> Dict[str, float]:
    if not scores_csv or not os.path.exists(scores_csv):
        return {}
    reported: Dict[str, float] = {}
    with open(scores_csv) as fh:
        for row in csv.DictReader(fh):
            try:
                reported[row["sequence_id"]] = float(row["gap_eV"])
            except (KeyError, TypeError, ValueError):
                continue
    return reported


def _read_input_geometry(inp_file: str):
    """Recover atom count, charge and multiplicity from the legacy ORCA input."""
    n_atoms, charge, multiplicity = None, None, None
    if not os.path.exists(inp_file):
        return n_atoms, charge, multiplicity
    n_atoms = 0
    with open(inp_file, errors="ignore") as fh:
        for line in fh:
            if line.startswith("* xyz"):
                parts = line.split()
                if len(parts) >= 4:
                    charge, multiplicity = int(parts[2]), int(parts[3])
                continue
            stripped = line.strip()
            if stripped and stripped != "*" and not stripped.startswith(("!", "%", "#")):
                if len(stripped.split()) == 4:
                    n_atoms += 1
    return n_atoms, charge, multiplicity


def audit(work_dir: str, scores_csv: Optional[str], output_csv: str) -> None:
    reported = _read_reported(scores_csv)
    out_files = sorted(Path(work_dir).rglob("*.out"))
    if not out_files:
        raise SystemExit(f"No ORCA .out files found under {work_dir}")

    rows = []
    for out_file in out_files:
        seq_id = out_file.stem
        result = parse_orca_output(str(out_file))
        n_atoms, charge, multiplicity = _read_input_geometry(
            str(out_file.with_suffix(".inp")))
        gap_reported = reported.get(seq_id)
        gap_new = result["gap_eV"]
        matches = ("" if gap_reported is None or gap_new is None
                   else abs(gap_reported - gap_new) < 0.01)

        s2 = result["s2_deviation"]
        spin_contaminated = s2 is not None and s2 > S2_DEVIATION_LIMIT
        invalidated_by = [LEGACY_REGION_DEFECT]
        if result["status"] == "levelshift_artifact":
            invalidated_by.append("levelshift_artifact")
        if result["status"] in ("not_converged", "parse_failed"):
            invalidated_by.append(result["status"])
        if multiplicity not in (None, 1):
            invalidated_by.append("open_shell_guess")
        if spin_contaminated:
            invalidated_by.append("spin_contamination")

        rows.append({
            "sequence_id": seq_id,
            "out_file": str(out_file),
            "status": result["status"],
            "parse_ok": result["status"] == "ok",
            # Always False: the region itself was invalid, however the run ended.
            "usable_for_ranking": False,
            "invalidated_by": ";".join(invalidated_by),
            "spin_contaminated": spin_contaminated,
            "gap_eV_recomputed": "" if gap_new is None else round(gap_new, 4),
            "gap_Eh_recomputed": "" if result["gap_Eh"] is None else round(result["gap_Eh"], 6),
            "gap_eV_reported": "" if gap_reported is None else gap_reported,
            "gap_matches_reported": matches,
            "homo_eV": result["homo_eV"], "lumo_eV": result["lumo_eV"],
            "homo_spin": result["homo_spin"], "lumo_spin": result["lumo_spin"],
            "n_qm_atoms": n_atoms, "charge": charge, "multiplicity": multiplicity,
            "scf_converged": result["scf_converged"],
            "terminated_normally": result["terminated_normally"],
            "s2_deviation": result["s2_deviation"],
            "negative_gap_warnings": result["negative_gap_warnings"],
            "notes": result["notes"],
        })

    os.makedirs(os.path.dirname(os.path.abspath(output_csv)) or ".", exist_ok=True)
    with open(output_csv, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)

    status_counts = Counter(row["status"] for row in rows)
    disagreements = [r for r in rows if r["gap_matches_reported"] is False]
    open_shell = [r for r in rows if r["multiplicity"] not in (None, 1)]
    contaminated = [r for r in rows if r["spin_contaminated"]]
    tiny = [r for r in rows if isinstance(r["n_qm_atoms"], int) and r["n_qm_atoms"] < 20]

    print(f"Audited {len(rows)} ORCA outputs under {work_dir}\n")
    print("Parse status (corrected parser, both spin manifolds):")
    for status, count in status_counts.most_common():
        print(f"  {status:22s} {count:4d}")
    print(f"\n  parsed cleanly:                 {status_counts.get('ok', 0)}")
    print(f"  level-shift artifacts (0.1 Eh): {status_counts.get('levelshift_artifact', 0)}")
    print(f"  gap differs from legacy value:  {len(disagreements)}"
          "   (legacy parser ignored the beta manifold)")
    print("\nQM region defects (apply to every row regardless of parse status):")
    print(f"  open-shell multiplicity guess:  {len(open_shell)}")
    print(f"  spin-contaminated wavefunction: {len(contaminated)}")
    print(f"  fewer than 20 atoms in region:  {len(tiny)}")
    print(f"\nusable_for_ranking = False for all {len(rows)} rows: the QM region was "
          "built by\nthe atom-sphere method, which no parser correction can repair. "
          "Re-run Tier 7\nwith the rebuilt driver to obtain rankable gaps.")
    print(f"\nAudit table written to {output_csv}")


def main():
    parser = argparse.ArgumentParser(description="Audit legacy Tier 7 ORCA outputs.")
    parser.add_argument("--work_dir", required=True, help="Directory tree containing ORCA .out files")
    parser.add_argument("--scores_csv", default=None, help="Legacy scores CSV to compare against")
    parser.add_argument("--output", required=True, help="Path for the audit CSV")
    args = parser.parse_args()
    audit(args.work_dir, args.scores_csv, args.output)


if __name__ == "__main__":
    main()
