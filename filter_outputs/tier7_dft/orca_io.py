"""
ORCA input generation, execution and output parsing for Tier 7.

The previous parser had three defects that this module fixes:

  * it stopped at "SPIN DOWN ORBITALS", so for unrestricted calculations the
    beta manifold was ignored even when it held the true HOMO or LUMO;
  * it never reset its section flag, so with more than one ORBITAL ENERGIES
    block the HOMO came from the last block and the LUMO from the first;
  * it never checked that the SCF converged or that ORCA exited normally, so a
    failed run was scored as if it were a result.

It also detects the level-shift artifact that dominated the previous run: when
ORCA cannot find a real gap it reports occupied and virtual orbitals separated
by exactly the level-shift value (0.1 Eh = 2.7211 eV). That is an imposed
floor, not a computed property, and such results are marked invalid.
"""
from __future__ import annotations

import os
import re
import subprocess
from typing import Dict, List, Optional, Sequence, Tuple

EH_TO_EV = 27.211386245988

# ORCA falls back to a fixed level shift when the SCF has no usable gap; the
# printed HOMO/LUMO then differ by exactly this value in Hartree.
LEVELSHIFT_ARTIFACT_EH = 0.1
LEVELSHIFT_TOLERANCE_EH = 2.0e-4

DEFAULT_ORCA = (
    "/central/software9/external/orca/"
    "orca_6_1_0_linux_x86-64_shared_openmpi418_avx2/orca"
)

_ORBITAL_LINE = re.compile(
    r"^\s+(\d+)\s+(\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$"
)


class OrcaError(RuntimeError):
    pass


# --------------------------------------------------------------------------
# Input
# --------------------------------------------------------------------------
def write_orca_input(
    atoms: Sequence[Tuple[str, float, float, float]],
    path: str,
    charge: int,
    multiplicity: int = 1,
    functional: str = "B3LYP",
    basis: str = "def2-SVP",
    dispersion: str = "D3BJ",
    solvent: Optional[str] = "water",
    nprocs: int = 1,
    maxcore_mb: int = 4000,
    max_scf_iter: int = 500,
) -> str:
    """
    Write an ORCA single-point input for the QM region.

    Differences from the previous template:
      * charge and multiplicity are passed in from the region builder rather
        than hard-coded to 0 and guessed from a partial element table;
      * the basis is a def2 set, which is what the RIJCOSX "def2/J" auxiliary
        basis is built for (the old input paired def2/J with 6-31G*);
      * dispersion correction and an implicit solvent model are applied, both
        of which matter for a solvated protein pocket;
      * TightSCF plus a raised iteration limit, so convergence is achieved
        properly instead of being rescued by a level shift.
    """
    keywords = [functional]
    if dispersion:
        keywords.append(dispersion)
    keywords.append(basis)
    keywords.extend(["RIJCOSX", "def2/J", "TightSCF"])
    if solvent:
        keywords.append(f"CPCM({solvent})")

    os.makedirs(os.path.dirname(os.path.abspath(path)) or ".", exist_ok=True)
    with open(path, "w") as fh:
        fh.write("! " + " ".join(keywords) + "\n\n")
        fh.write(f"%maxcore {maxcore_mb}\n")
        fh.write(f"%pal nprocs {nprocs} end\n")
        fh.write(f"%scf MaxIter {max_scf_iter} end\n\n")
        fh.write(f"* xyz {charge} {multiplicity}\n")
        for element, x, y, z in atoms:
            fh.write(f"  {element:<2s}  {x:12.6f}  {y:12.6f}  {z:12.6f}\n")
        fh.write("*\n")
    return path


def run_orca(input_file: str, output_file: str, orca_exe: str = DEFAULT_ORCA,
             timeout: Optional[int] = None) -> int:
    """Run ORCA and return its exit code (previously discarded)."""
    if not os.path.exists(orca_exe):
        raise OrcaError(f"ORCA executable not found: {orca_exe}")
    with open(output_file, "w") as out_fh:
        proc = subprocess.run([orca_exe, os.path.abspath(input_file)],
                              stdout=out_fh, stderr=subprocess.STDOUT,
                              cwd=os.path.dirname(os.path.abspath(input_file)) or ".",
                              timeout=timeout)
    return proc.returncode


# --------------------------------------------------------------------------
# Output parsing
# --------------------------------------------------------------------------
def _parse_orbital_blocks(text: str) -> Dict[str, List[Tuple[int, float, float]]]:
    """
    Return the orbital tables of the LAST 'ORBITAL ENERGIES' section.

    Keys are "alpha" and (for unrestricted runs) "beta". Values are
    (index, occupancy, energy_eV) tuples.
    """
    marker = "ORBITAL ENERGIES"
    if marker not in text:
        return {}
    section = text.rsplit(marker, 1)[1]

    # Stop at whatever section follows the orbital table.
    for terminator in ("MULLIKEN", "LOEWDIN", "MAYER POPULATION",
                       "TOTAL ENERGY", "ORBITAL ENERGIES"):
        index = section.find(terminator)
        if index > 0:
            section = section[:index]

    blocks: Dict[str, List[Tuple[int, float, float]]] = {}
    current = "alpha"
    for line in section.split("\n"):
        if "SPIN UP ORBITALS" in line:
            current = "alpha"
            continue
        if "SPIN DOWN ORBITALS" in line:
            current = "beta"
            continue
        match = _ORBITAL_LINE.match(line)
        if match:
            blocks.setdefault(current, []).append(
                (int(match.group(1)), float(match.group(2)), float(match.group(4)))
            )
    return blocks


def parse_orca_output(output_file: str, returncode: Optional[int] = None) -> Dict:
    """
    Parse an ORCA output into a validated result dictionary.

    Always returns a dict with a "status" key:
      "ok"                  - converged, gap is a genuine computed value
      "levelshift_artifact" - gap equals the imposed level shift; not usable
      "not_converged"       - SCF did not converge / ORCA did not finish
      "parse_failed"        - no orbital table found
    """
    result: Dict = {
        "status": "parse_failed", "homo_eV": None, "lumo_eV": None,
        "gap_eV": None, "gap_Eh": None, "homo_spin": None, "lumo_spin": None,
        "scf_converged": False, "terminated_normally": False,
        "s2_deviation": None, "negative_gap_warnings": 0,
        "returncode": returncode, "notes": "",
    }

    if not os.path.exists(output_file):
        result["notes"] = "output file missing"
        return result

    with open(output_file, errors="ignore") as fh:
        text = fh.read()

    result["scf_converged"] = "SCF CONVERGED" in text
    result["terminated_normally"] = "ORCA TERMINATED NORMALLY" in text
    result["negative_gap_warnings"] = text.count("negative HOMO - LUMO gap")

    match = re.search(r"Deviation\s+:\s+(-?\d+\.\d+)", text)
    if match:
        result["s2_deviation"] = float(match.group(1))

    blocks = _parse_orbital_blocks(text)
    if not blocks:
        result["notes"] = "no ORBITAL ENERGIES table"
        return result

    homo: Optional[Tuple[float, str]] = None
    lumo: Optional[Tuple[float, str]] = None
    for spin, orbitals in blocks.items():
        occupied = [energy for _, occ, energy in orbitals if occ > 0.5]
        virtual = [energy for _, occ, energy in orbitals if occ <= 0.5]
        if not occupied or not virtual:
            continue
        # Highest occupied and lowest virtual within this spin manifold.
        spin_homo, spin_lumo = max(occupied), min(virtual)
        if homo is None or spin_homo > homo[0]:
            homo = (spin_homo, spin)
        if lumo is None or spin_lumo < lumo[0]:
            lumo = (spin_lumo, spin)

    if homo is None or lumo is None:
        result["notes"] = "orbital table lacked occupied or virtual entries"
        return result

    gap_ev = lumo[0] - homo[0]
    result.update({
        "homo_eV": homo[0], "lumo_eV": lumo[0], "gap_eV": gap_ev,
        "gap_Eh": gap_ev / EH_TO_EV, "homo_spin": homo[1], "lumo_spin": lumo[1],
    })

    if not (result["scf_converged"] and result["terminated_normally"]):
        result["status"] = "not_converged"
        result["notes"] = "SCF did not converge or ORCA did not terminate normally"
        return result

    if abs(result["gap_Eh"] - LEVELSHIFT_ARTIFACT_EH) < LEVELSHIFT_TOLERANCE_EH:
        result["status"] = "levelshift_artifact"
        result["notes"] = (
            f"gap equals the {LEVELSHIFT_ARTIFACT_EH} Eh level shift "
            "(imposed floor, not a computed gap)"
        )
        return result

    result["status"] = "ok"
    return result
