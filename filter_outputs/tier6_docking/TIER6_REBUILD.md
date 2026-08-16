# Tier 6 (Docking) Rebuild — 2026-08-04

Tier 6 was rebuilt because the docking box was not on the binding site.
Everything downstream — the Tier 6 pass list, the Tier 7 input, the parent-vs-
candidate comparisons and the mutational hotspots — derives from these scores.

---

## 1. Diagnosis

### 1.1 The box was centred on the whole protein

`get_binding_site_center()` returned the geometric centre of every atom in the
chain, and docking used a 25 Å cube there:

```python
cx = sum(c[0] for c in coords) / len(coords)   # centroid of the entire protein
...
v.compute_vina_maps(center=[cx, cy, cz], box_size=[25, 25, 25])
```

In the parent holo structure the flavin sits **16.5 Å from the protein
centroid**. A 25 Å cube reaches only ±12.5 Å, so the box could not contain the
active site at all. Docking was blind, and for an elongated membrane protein
the centroid frequently falls in solvent or in the membrane-spanning region.

### 1.2 The symptom in the data

In `tier6/tier6_docking_scores.csv`, **16 of 128 candidates have a positive
binding energy** for at least one ligand — `gen_3146` scores NADH **+29.61** and
FAD **+56.69**. A positive Vina score means the ligand could not be placed
without clashing. Those values were written to the scores file and carried into
downstream comparisons as if they were affinities.

The two worst cases are informative: `gen_61` and `gen_3146` both map their
cofactor site cleanly (34/34 and 31/34 anchors). They failed because the box was
in the wrong place, not because they lack a site.

### 1.3 The parent benchmark has the same defect

`parent_info/scripts/redock_parent_nadh_dhna.py` and
`run_parent_fad_docking_v2.sh` also use `coords.mean(axis=0)`. The parent
reference values (NADH −8.43, DHNA −6.59, FAD −10.77) are blind-docked too, so
`parent_info/binding_sites/*.csv` — derived from those poses — cannot be used to
define the site without circularity. They should be regenerated.

### 1.4 The default FAD was not FAD

The hard-coded `FAD_SMILES` parsed to **C24H27N13O15P2** — a chimera of a
cytosine-like ring, a pteridine and two ribofuranoses. Real FAD is
**C27H33N9O15P2**. The July run passed `--fad_smiles` explicitly with a correct
structure, so its numbers are unaffected, but anything relying on the default
was not docking FAD.

### 1.5 DHNA was ionised on the wrong group

The run used `--dhna_smiles "...C(=C2[O-])C(=O)O..."`: phenolate (pKa ≈ 9)
ionised, carboxylic acid (pKa ≈ 3) neutral. At pH 7.4 it is the other way round.

---

## 2. What changed

| File | Status | Purpose |
|---|---|---|
| `binding_site.py` | new | Locates the flavin site and scores the evidence |
| `tier6_docking.py` | rewritten | Site-directed docking, per-ligand boxes, failure handling |

### 2.1 Locating the site

`parent_info/holo_ndh2_s_aureus_insp.pdb` holds the **parent L. plantarum
sequence** (an exact 636-residue match to `parent_enzyme.fasta` — the
"s_aureus" in the filename refers to the template used to place the cofactor)
with **FAD bound**. That gives a real cofactor position in parent numbering.

1. Take the reference residues within 10 Å of the **isoalloxazine ring** — 34
   residues, comprising the two dinucleotide-binding motifs and their
   surroundings (`GAGFAG` at 11–16, `GSGFTG` at 169–175, plus 45–51, 317–323,
   355–358).
2. Align each candidate to the reference sequence and map those anchors.
3. The centroid of the mapped residues is the site centre.

This works because in the reference the anchor centroid lies **0.82 Å** from the
isoalloxazine centroid — the anchors *are* the flavin pocket, so no run-time
structural superposition is needed.

### 2.2 Reporting the evidence

Every candidate carries the basis for its box:

| Column | Meaning |
|---|---|
| `anchors_mapped` / `anchors_total` | How much of the reference site aligned |
| `anchor_rog_A` | Spread of those residues in the candidate (reference ≈ 9 Å) |
| `site_rmsd_A` | Cα RMSD after superposing reference anchors onto the candidate |
| `identity_to_reference` | Sequence identity over the alignment |
| `site_x/y/z`, `site_status` | The box centre and whether it is trustworthy |

`anchor_rog_A` catches a candidate whose site residues are scattered rather than
lining one pocket; `site_rmsd_A` catches one that has the right residues in the
wrong three-dimensional arrangement. Observed RMSD ranges from 3.9 Å to 12.2 Å
across candidates, so it discriminates.

A candidate failing `--min_anchor_fraction` (default 0.6) or exceeding
`--max_anchor_rog` (default 18 Å) is **not docked**. The old code had no such
concept: it always produced a centre.

### 2.3 Per-ligand box sizes

FAD and NADH are extended dinucleotides reaching ~17 Å from the flavin; DHNA is
a small bicyclic. A single 25 Å cube cannot hold FAD even when correctly centred.

| Ligand | Box edge |
|---|---|
| NADH | 30 Å |
| DHNA | 24 Å |
| FAD | 34 Å |

Override with `--box_size`.

### 2.4 Failed docking is no longer a score

`run_vina` returns `(energy, status)`. A non-negative best score is reported as
`clash`, a Vina exception as `vina_error`, no pose as `no_pose`. Only `ok`
results are eligible to pass, and per-ligand status columns are written so a
failure can never be read as a weak affinity.

### 2.5 Corrected ligands

| Ligand | Formula | Note |
|---|---|---|
| NADH | C21H29N7O14P2 | unchanged, verified |
| FAD | C27H33N9O15P2 | replaces the C24H27N13O15P2 chimera |
| DHNA | C11H7O4⁻ | carboxylate ionised, phenols neutral |

---

## 2.6 Validation

Site location succeeded on **126 of 128** Tier 5 candidates (2 rejected as
`site_unreliable`). Observed distributions:

| Metric | min | median | max |
|---|---|---|---|
| Fraction of anchors mapped | 0.62 | 0.91 | 1.00 |
| Anchor radius of gyration (Å) | 7.9 | 11.5 | 19.0 |
| Site Cα RMSD to reference (Å) | 2.3 | 6.7 | 13.4 |
| Sequence identity to reference | 0.51 | 0.54 | 0.62 |

`site_rmsd_A` exceeds 8 Å for 42 of 128 candidates and 10 Å for 20 — a
substantial fraction have the cofactor-binding residues in the wrong spatial
arrangement, consistent with their low pLDDT. This metric did not exist before.

A three-candidate docking test on the two worst positive-energy failures plus
one control confirms the diagnosis:

| Candidate | old NADH | old DHNA | old FAD | new NADH | new DHNA | new FAD |
|---|---|---|---|---|---|---|
| `gen_61` | **+29.89** | −8.61 | **+36.63** | −9.94 | −6.99 | −10.15 |
| `gen_3146` | **+29.61** | −11.34 | **+56.69** | −5.49 | −2.85 | −9.04 |
| `gen_248` | −13.34 | −12.52 | −13.43 | −9.56 | −11.61 | −9.67 |

Every positive (clashing) energy is gone. Note that `gen_248` — which docked
"successfully" under the old box — also moves substantially (NADH −13.34 →
−9.56), so the old scores were unreliable even when they looked plausible. The
ranking is not preserved: all Tier 6 numbers must be recomputed, not adjusted.

Timing: ~12 min per candidate for three ligands at `--exhaustiveness 16` on
8 CPUs; roughly double at 32.

> Vina warns that the 34 Å FAD box exceeds 27000 Å³, where its default search
> effort is calibrated. The production run therefore uses
> `--exhaustiveness 32`. FAD is recorded, not gating.

---

## 3. How to run

Locate sites and inspect the QC without docking — always do this first:

```bash
python -u filter_outputs/tier6_docking/tier6_docking.py \
  --input filter_outputs/pipeline_results/tier5_clustered.fasta \
  --output /dev/null \
  --structures_dir filter_outputs/pipeline_results/tier5_structures \
  --scores_file filter_outputs/pipeline_results/tier6/site_qc_v2.csv \
  --work_dir filter_outputs/pipeline_results/tier6/work_v2 \
  --dry_run
```

Then dock:

```bash
python -u filter_outputs/tier6_docking/tier6_docking.py \
  --input filter_outputs/pipeline_results/tier5_clustered.fasta \
  --output filter_outputs/pipeline_results/tier6/tier6_docking.fasta \
  --structures_dir filter_outputs/pipeline_results/tier5_structures \
  --scores_file filter_outputs/pipeline_results/tier6/tier6_docking_scores.csv \
  --work_dir filter_outputs/pipeline_results/tier6/work_v2 \
  --include_fad
```

`--chunk_index` / `--num_chunks` still work for Slurm array jobs. The ligand
SMILES defaults are now correct, so `--fad_smiles` and `--dhna_smiles` overrides
are no longer needed.

---

## 4. Caveats and follow-ups

1. **The parent benchmark must be re-docked** with the site-directed box before
   any candidate-versus-parent comparison is meaningful. The published
   comparisons mix blind-docked parent values with blind-docked candidates.
2. **`parent_info/binding_sites/*.csv` are derived from blind poses** and should
   be regenerated from the new poses.
3. **All Tier 6 scores predate this fix** and should be recomputed. Since Tier 6
   feeds Tier 7, the shortlist, and the mutational hotspots, the affected set is
   everything downstream.
4. **Geometry quality still limits everything.** Structures come from
   `esmfold_structure_module_only_150M`, whose models contain steric clashes and
   chain breaks (see `TIER7_REBUILD.md`). Correct box placement does not fix a
   poor receptor.
5. **The reference is a model, not a crystal structure.** The FAD position comes
   from template-based placement onto a predicted parent structure. It is a far
   better anchor than the protein centroid, but it is not experimental.
