# Tier 7 (DFT) Rebuild — 2026-08-03

Tier 7 was rebuilt because its results were not measuring what they claimed to
measure. This document records the diagnosis, the changes, and how to re-run.

**Bottom line: every Tier 7 number produced before this date should be treated
as void.** They are not merely noisy — the quantity being computed was not the
electronic structure of a binding site.

---

## 1. Diagnosis

### 1.1 The symptom

In `filter_outputs/pipeline_results/tier7/tier7_dft_scores.csv`, 30 of 59
sequences report a HOMO–LUMO gap of **exactly 2.7211 eV**, to four decimals.
Recomputed in Hartree that is exactly **0.100000 Eh** — ORCA's level-shift
value. The parent enzyme reports the same number, as do 7 of the 13
`pass_all_13` sequences and 8 of the 12 parent point mutants in
`filter_outputs/experiments/tier6_7_shortlist_20260715_01/`.

That value is a floor ORCA imposes when the SCF has no usable gap, not a
computed property. Because the pass threshold was 2.0 eV and the artifact sits
at 2.72 eV, **every one of those failures was scored as a pass**.

Evidence from a representative run (`tier7/work/batch_21/gen_6513.out`):

```
WARNING : negative HOMO - LUMO gap : (op = alpha) -4.497630
...
SCF CONVERGED AFTER 413 CYCLES          (via TRAH)
Ideal value S*(S+1) for S=0.5   :     0.750000
Deviation                       :     2.979481
```

An ⟨S²⟩ deviation of 2.98 on a nominal doublet means the wavefunction is
meaningless.

### 1.2 The root cause

`extract_binding_site()` collected individual PDB `ATOM` lines within 6 Å of a
point and passed them to ORCA as-is. The QM region was therefore:

| Defect | Consequence |
|---|---|
| Individual **atoms** selected, not residues | Bonds severed mid-molecule, dangling valences |
| No hydrogens (ESMFold PDBs are heavy-atom only) | Every carbon an effective radical centre |
| No bond capping | Region is a cloud of disconnected atomic fragments |
| Pose centre averaged over **all 5 Vina models** | Centre corresponds to no actual pose |
| Charge hard-coded to `0` | Asp/Glu/Lys/Arg truncated in with the wrong charge |
| Multiplicity guessed from a `{C,N,O,S,H}` electron count | Odd counts silently became doublets |
| Only `ATOM` records read — **ligand excluded** | "Binding-site electronics" computed with no substrate |

`gen_6513`'s input was six atoms — C, O, C, C, N, O — scattered up to ~10 Å
apart, run as a doublet. Fragment sizes across the run ranged from 5 to 147
atoms.

### 1.3 Parser defects (independent of the above)

* Parsing stopped at `SPIN DOWN ORBITALS`, so the beta manifold was ignored.
  In `gen_6513` the beta LUMO is −4.6655 eV, below the alpha LUMO of −4.0235 —
  the correct α/β gap is 2.08 eV, not the reported 2.72.
* The section flag was never reset, so with more than one `ORBITAL ENERGIES`
  block the HOMO came from the last block and the LUMO from the first.
* ORCA's exit code was discarded and `SCF CONVERGED` was never checked.

Re-parsing the raw outputs with the corrected parser changes the gap for
**30 of 64** runs.

---

## 2. What changed

| File | Status | Purpose |
|---|---|---|
| `qm_region.py` | new | Ligand reconstruction, residue selection, capping, charge |
| `orca_io.py` | new | Input generation, execution, validated parsing |
| `tier7_dft.py` | rewritten | Driver; CLI-compatible with the old positional signature |
| `audit_legacy_dft.py` | new | Re-audits pre-rebuild ORCA outputs |
| `dryrun_size_sweep.sh` | new | Builds regions at several cutoffs without running ORCA |
| `summarize_region_sizes.py` | new | Summarises the sweep into a cost table |
| `benchmark_tier7_orca.sbatch` | new | Times one real ORCA run and extrapolates core-hours |

> **Shell note.** None of these scripts use `set -u`. The `my_esmfold`
> environment's conda `activate.d` hooks reference `MKL_INTERFACE_LAYER`
> unbound, so `set -u` makes `conda activate` abort. That is the same error that
> killed the 2026-07-22 `t7_rerun_serial` job
> (`logs/t7_rerun_serial_65383286.err`).

### 2.1 QM region construction (`qm_region.py`)

1. **Protonate the whole receptor first** (PDBFixer, pH 7.4) so hydrogens come
   from residue templates. Protonating a chopped fragment instead relies on
   bond perception and reliably produces wrong valences. Costs ≈ 140 s per
   structure; cached under `<work_dir>/protonated/`.
2. **Select whole residues** by *minimum atom-to-ligand-atom* distance, using
   **MODEL 1 only** of the pose.
3. **Cap every severed bond** with a hydrogen link atom at a standard X–H
   distance. Boundary bonds are identified from topology (Cβ–Cα, the proline
   Cδ–N ring closure, peptide bonds, inter-residue disulfides) rather than from
   interatomic distance — ESMFold models contain sub-2 Å steric clashes that a
   geometric bond criterion misreads as covalent bonds.

   Backbone capping in `residue` mode is decided from **valence**, not sequence
   adjacency, because the ESMFold models contain genuine **chain breaks**:
   consecutive residues whose C and N are too far apart to be bonded. `gen_1928`
   has three inside a 4.0 Å shell alone (after Lys516, between Leu524 and
   Ser525). Treating a break as a chain terminus leaves the backbone N or C
   under-coordinated. A residue is now capped whenever its N lacks both a
   peptide partner in the region and a real terminal -NH2/-NH3+, or its C lacks
   both a partner and an OXT.
4. **Include the ligand**, reconstructed properly (see 2.2).
5. **Derive the formal charge** from residue templates, resolving His from its
   actual ring-hydrogen count, and adding terminal charges only for genuine
   chain termini.
6. **Assert an even electron count.** An odd count now raises `QMRegionError`
   instead of silently becoming a doublet. This check caught two real bugs
   during development (proline's second severed bond, and cutting through a
   C=O double bond).

### 2.2 Ligand reconstruction — the non-obvious part

A PDBQT pose carries heavy atoms plus polar hydrogens only, and records no bond
orders. Perceiving bonds from coordinates alone makes the missing hydrogens
look like extra unsaturation:

```
NADH pose -> perceived bonds -> NC(=O)C1=CN(...)      # NAD+-like pyridinium
NADH true                       NC(=O)C1=CN(...)C1    # 1,4-dihydronicotinamide
```

The hydride that makes NADH a reductant simply disappears. So the topology is
taken from the ligand SDF **that Tier 6 actually prepared and docked**
(`nadh.sdf`, `dhna.sdf`, `fad.sdf` in the Tier 6 work directory), pose
coordinates are transferred onto it by substructure match, and hydrogens are
regenerated from that correct topology. Reconstruction is verified against the
template formula:

| Ligand | Pose heavy atoms | Reconstructed | Formula |
|---|---|---|---|
| NADH | 44 | 73 atoms | C21H29N7O14P2 ✓ |
| DHNA | 15 | 22 atoms | C11H7O4⁻ ✓ |
| FAD  | 53 | 86 atoms | C27H33N9O15P2 ✓ |

### 2.3 Ligand core truncation (`--ligand_core auto`, default)

Keeping the whole cofactor makes the protein shell enormous — NADH's ADP tail
alone contacts dozens of residues — without contributing to the frontier
orbitals. The default truncates to the redox-active core:

| Ligand | Core | Atoms | Charge |
|---|---|---|---|
| NADH | 1,4-dihydronicotinamide (N-methyl capped) | 20 | 0 |
| FAD  | lumiflavin (isoalloxazine + methyls) | 31 | 0 |
| DHNA | whole molecule (already small) | 22 | −1 |

The core absorbs any neighbour bonded by a multiple or aromatic bond and any
terminal heteroatom, so a hydrogen link atom only ever replaces a single bond.

Measured region sizes over a 10-candidate sample from `tier7/topN.fasta`
(`dryrun_size_sweep.sh`, NADH core, all 10 built successfully in every setting):

| Setting | min | median | max | median residues | charge range |
|---|---|---|---|---|---|
| `sidechain` 4.0 Å (default) | 182 | **230** | 356 | 17 | −3 … +3 |
| `sidechain` 4.5 Å | 241 | 276 | 423 | 20 | −3 … +3 |
| `residue` 4.0 Å | 279 | 343 | 580 | 18 | −3 … +3 |
| `residue` 4.5 Å | 359 | 399 | 664 | 21 | −3 … +3 |

Full per-candidate numbers are in
`filter_outputs/pipeline_results/tier7/dryrun_v2/` (`sizes_*.csv`,
`region_size_summary.csv`, `region_metadata_*.json`).

With `--ligand_core none` these roughly triple, which is not tractable for a
screen.

Reproduce with:

```bash
bash filter_outputs/tier7_dft/dryrun_size_sweep.sh 10
```

### 2.4 ORCA settings (`orca_io.py`)

| Setting | Before | After | Why |
|---|---|---|---|
| Basis | `6-31G*` | `def2-SVP` | `RIJCOSX def2/J` is a def2 auxiliary basis; the old pairing was mismatched |
| Dispersion | none | `D3BJ` | Matters for a packed pocket |
| Solvent | none | `CPCM(water)` | The region is charged and solvent-exposed |
| SCF | default | `TightSCF`, `MaxIter 500` | Converge properly rather than be rescued by a level shift |
| Charge / multiplicity | `0` / guessed | from the region builder | See 2.1 |

### 2.5 Validation

`parse_orca_output` now returns an explicit `status`:

| Status | Meaning |
|---|---|
| `ok` | Converged, terminated normally, gap is a genuine computed value |
| `levelshift_artifact` | Gap equals the 0.1 Eh level shift — **not** a result |
| `not_converged` | SCF failed or ORCA did not finish |
| `parse_failed` | No orbital table found |

Only `ok` results are eligible to pass. The driver also records
`region_failed`, `region_too_large` and `missing_input`. The scores CSV gained
`status`, `passed`, `gap_Eh`, `homo_spin`, `lumo_spin`, `charge`,
`multiplicity`, `n_atoms`, `n_residues`, `n_link_atoms`, `n_ligand_atoms`,
`ligand_core_mode`, `scf_converged`, `terminated_normally`, `s2_deviation`,
`negative_gap_warnings`, `returncode` and `notes`.

---

## 3. How to run

```bash
python -u filter_outputs/tier7_dft/tier7_dft.py \
  --input filter_outputs/pipeline_results/tier7/topN.fasta \
  --output filter_outputs/pipeline_results/tier7/tier7_dft.fasta \
  --structures_dir filter_outputs/pipeline_results/tier5_structures \
  --docking_dir filter_outputs/pipeline_results/tier6/work \
  --scores_file filter_outputs/pipeline_results/tier7/tier7_dft_scores.csv \
  --work_dir filter_outputs/pipeline_results/tier7/work_v2 \
  --ligand nadh --cutoff 4.0 --region_mode sidechain \
  --nprocs 8 --min_gap 2.0
```

Add `--dry_run` to build regions and write ORCA inputs without running ORCA —
use this first to check region sizes and charges before committing CPU time.

`--docking_dir` may be the Tier 6 `work/` directory; `chunk_*` subdirectories
are searched automatically for both poses and the ligand SDF.

### Auditing the old results

```bash
python filter_outputs/tier7_dft/audit_legacy_dft.py \
  --work_dir filter_outputs/pipeline_results/tier7/work \
  --scores_csv filter_outputs/pipeline_results/tier7/tier7_dft_scores.csv \
  --output filter_outputs/pipeline_results/tier7/tier7_dft_audit.csv
```

Current result over 64 legacy outputs:

```
ok                       42
levelshift_artifact      18
parse_failed              4

open-shell multiplicity guess:  38
spin-contaminated wavefunction: 37
fewer than 20 atoms in region:  23
gap differs from legacy value:  30
```

`usable_for_ranking` is `False` for **all** rows: a clean parse cannot repair an
invalid region.

---

## 4. Caveats and open decisions

1. **Net charge of the pocket is large** (+4 to +5 with the NADH core at 4.0 Å).
   The pocket's Arg/Lys have no counter-ions because Tier 6 docked NADH in its
   neutral form, with the phosphates protonated. CPCM screening mitigates this
   but does not remove it. Options if it proves problematic: neutralise charged
   residues beyond a second shell, or re-dock NADH in its physiological
   (phosphate-deprotonated) state — the latter would change Tier 6 scores too.
2. **DHNA's protonation state is chemically backwards** in the Tier 6
   preparation: `--dhna_smiles` deprotonates the phenol (pKa ≈ 9) and leaves the
   carboxylic acid (pKa ≈ 3) neutral. Tier 7 faithfully inherits whatever Tier 6
   docked. This should be fixed in Tier 6.
3. **Structures come from `esmfold_structure_module_only_150M`**, not full
   ESMFold; mean pLDDT across Tier 3 was 50.9 with a maximum of 58.8. A DFT
   calculation cannot be more reliable than the geometry it is given.
4. **`--region_mode sidechain` discards the backbone.** Where backbone amides
   coordinate the ligand, `--region_mode residue` is more faithful at roughly
   1.4× the atom count.
5. **Cost is high and the descriptor may not discriminate.** Measured on
   `gen_10080` (218 atoms, charge +2, 1922 basis functions, B3LYP/def2-SVP
   RIJCOSX CPCM(water), 8 MPI ranks):

   | | |
   |---|---|
   | Wall clock | 9 h 30 m |
   | Cost | **76 core-hours for one candidate** |
   | Extrapolated, 20 candidates | ~1,520 core-hours |
   | Extrapolated, 104 candidates | ~7,900 core-hours |
   | Status | `ok` — converged, terminated normally, no artifact |
   | Gap | **0.372 eV** (HOMO −2.992, LUMO −2.620) |

   The machinery is now correct end to end: a valid closed-shell region, a
   converged SCF and a genuine computed gap. But that gap is 0.372 eV, far
   below the 2.0 eV threshold, and this is expected rather than anomalous. In a
   ~200-atom cluster of 17 residues the frontier orbitals localise on whichever
   residue is easiest to oxidise or reduce — typically Trp, Tyr or a carboxylate
   — not on the ligand. The measured quantity is therefore closer to "which
   redox-active residue happens to sit in this pocket" than to anything about
   catalysis, and it will vary weakly and unpredictably between candidates.

   Before spending 1,500–7,900 core-hours, Tier 7 needs a decision about what it
   is for. Options, cheapest first:

   1. **Drop Tier 7 as a filter.** Tiers 1–6 already reduce 10,743 to ~104.
   2. **Redefine the descriptor** around the actual chemistry — e.g. the
      ligand-only frontier orbitals in the field of the pocket, or the
      nicotinamide/flavin energy gap, both of which are small QM problems.
   3. **Screen with a cheaper method** (GFN2-xTB, or a GGA with RI-J) and
      reserve B3LYP for a handful of finalists.
   4. **Keep it as written but as a top-N confirmation step**, not a filter over
      the whole set, and re-set the threshold from an observed distribution
      rather than the inherited 2.0 eV.

   Reproduce the benchmark with:

   ```bash
   sbatch --export=ALL,INP=<path/to/seq.inp> \
     filter_outputs/tier7_dft/benchmark_tier7_orca.sbatch
   ```
