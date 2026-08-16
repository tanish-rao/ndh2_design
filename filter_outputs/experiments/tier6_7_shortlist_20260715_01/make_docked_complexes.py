#!/usr/bin/env python3
import sys
import re
from pathlib import Path

EXP_DIR = Path(__file__).resolve().parent
STRUCT_DIR = EXP_DIR / 'structures'
T6_WORK_DIRS = [EXP_DIR / 'tier6' / 'work', EXP_DIR / 'tier6' / 'work' / 'chunk_0']
OUT_DIR = EXP_DIR / 'complexes'
OUT_DIR.mkdir(parents=True, exist_ok=True)

LIGS = {
    'fad': 'FAD',
    'nadh': 'NAD',
    'dhna': 'DHN',
}


def find_ligand_file(sid: str, lig: str) -> Path | None:
    candidates = [
        f"{sid}_{lig}_out.pdbqt",
        f"{sid}_{lig.lower()}_out.pdbqt",
    ]
    for d in T6_WORK_DIRS:
        for name in candidates:
            p = d / name
            if p.exists():
                return p
    return None


def parse_pdbqt_to_pdb_hetatm(pdbqt_path: Path, resname: str, chain_id: str = 'X', resseq: int = 900) -> list[str]:
    het_lines: list[str] = []
    serial = 1
    for raw in pdbqt_path.read_text(errors='ignore').splitlines():
        if not (raw.startswith('ATOM') or raw.startswith('HETATM')):
            continue
        # PDBQT columns are PDB-like; get atom name and coordinates by position if possible
        # Fallback: split fields
        line = raw
        try:
            name = line[12:16]
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
        except Exception:
            parts = raw.split()
            if len(parts) < 8:
                continue
            # ATOM serial name resname chain resseq x y z ...
            try:
                name = parts[2][:4].ljust(4)
                x = float(parts[-4])
                y = float(parts[-3])
                z = float(parts[-2])
            except Exception:
                continue
        element = (name.strip()[0] if name.strip() else 'C').rjust(2)
        het = (
            f"HETATM{serial:5d} {name:4s} {resname:>3s} {chain_id}{resseq:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2s}"
        )
        het_lines.append(het)
        serial += 1
    return het_lines


def read_receptor_lines(pdb_path: Path) -> list[str]:
    out: list[str] = []
    for ln in pdb_path.read_text(errors='ignore').splitlines():
        if ln.startswith('END'):
            continue
        out.append(ln)
    return out


def write_complex(receptor_pdb: Path, ligand_pdbqt: Path, resname: str, out_path: Path) -> bool:
    rec_lines = read_receptor_lines(receptor_pdb)
    lig_lines = parse_pdbqt_to_pdb_hetatm(ligand_pdbqt, resname)
    if not lig_lines:
        return False
    with out_path.open('w') as f:
        for ln in rec_lines:
            f.write(ln + '\n')
        f.write('TER\n')
        for ln in lig_lines:
            f.write(ln + '\n')
        f.write('END\n')
    return True


def main():
    # Collect mutant receptor pdbs
    receptors = sorted(STRUCT_DIR.glob('parent_*.pdb'))
    if not receptors:
        print(f"No receptor PDBs found in {STRUCT_DIR}", file=sys.stderr)
        sys.exit(1)

    total = 0
    made = 0
    for rec in receptors:
        sid = rec.stem  # e.g., parent_46MK
        for lig_key, resn in LIGS.items():
            total += 1
            lig_pdbqt = find_ligand_file(sid, lig_key)
            if not lig_pdbqt:
                print(f"[WARN] Missing docking pose for {sid} {lig_key}")
                continue
            outp = OUT_DIR / f"{sid}_{resn}_complex.pdb"
            ok = write_complex(rec, lig_pdbqt, resn, outp)
            if ok:
                made += 1
                print(f"[OK] Wrote {outp}")
            else:
                print(f"[WARN] Failed to build complex for {sid} {lig_key}")
    print(f"Done. Built {made}/{total} complexes into {OUT_DIR}")


if __name__ == '__main__':
    main()
