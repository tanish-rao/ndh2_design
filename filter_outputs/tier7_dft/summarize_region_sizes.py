"""
Summarise Tier 7 dry-run region sizes.

Reads the sizes_<mode>_<cutoff>.csv files written by dryrun_size_sweep.sh and
reports the atom-count and charge distributions per setting, so the cost of a
real run can be judged before committing CPU time.
"""
from __future__ import annotations

import csv
import glob
import os
import statistics as stats
import sys
from typing import Dict, List


def load(path: str) -> List[Dict]:
    with open(path) as fh:
        return [row for row in csv.DictReader(fh)]


def main() -> None:
    out_dir = sys.argv[1] if len(sys.argv) > 1 else "."
    files = sorted(glob.glob(os.path.join(out_dir, "sizes_*.csv")))
    if not files:
        raise SystemExit(f"No sizes_*.csv found in {out_dir}")

    print(f"{'setting':24s} {'n':>3s} {'atoms: min':>10s} {'median':>7s} "
          f"{'max':>5s}  {'residues':>8s}  {'charge range':>12s}  failures")
    print("-" * 92)

    summary_rows = []
    for path in files:
        label = os.path.basename(path)[len("sizes_"):-len(".csv")]
        rows = load(path)
        built = [r for r in rows
                 if r.get("n_atoms") not in ("", None) and r.get("status") != "missing_input"]
        atoms = [int(r["n_atoms"]) for r in built if r["n_atoms"]]
        residues = [int(r["n_residues"]) for r in built if r["n_residues"]]
        charges = [int(r["charge"]) for r in built if r["charge"] != ""]
        failed = [r for r in rows if r["status"] in
                  ("region_failed", "missing_input", "region_too_large")]

        if not atoms:
            print(f"{label:24s} {len(rows):3d}  no regions built "
                  f"({'; '.join(sorted({r['status'] for r in rows}))})")
            continue

        print(f"{label:24s} {len(atoms):3d} {min(atoms):10d} "
              f"{int(stats.median(atoms)):7d} {max(atoms):5d}  "
              f"{int(stats.median(residues)):8d}  "
              f"{min(charges):+d} .. {max(charges):+d}".ljust(88)
              + f"  {len(failed)}")
        summary_rows.append({
            "setting": label, "n": len(atoms), "min_atoms": min(atoms),
            "median_atoms": int(stats.median(atoms)), "max_atoms": max(atoms),
            "median_residues": int(stats.median(residues)),
            "min_charge": min(charges), "max_charge": max(charges),
            "failures": len(failed),
        })

    if summary_rows:
        summary_path = os.path.join(out_dir, "region_size_summary.csv")
        with open(summary_path, "w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(summary_rows[0]))
            writer.writeheader()
            writer.writerows(summary_rows)
        print(f"\nWritten to {summary_path}")

    failures: Dict[str, int] = {}
    for path in files:
        for row in load(path):
            if row["status"] not in ("region_built", "ok"):
                failures[row["status"]] = failures.get(row["status"], 0) + 1
    if failures:
        print("\nNon-built statuses across all settings:")
        for status, count in sorted(failures.items()):
            print(f"  {status:20s} {count}")


if __name__ == "__main__":
    main()
