# NDH-2 Pipeline — What Is Valid, What Is Not, and Where We Landed

**Last updated: 2026-08-13**

Read this before using any number from this project.

**One-line summary: every quantitative result produced before 2026-08-03 is
superseded, and Tiers 3, 6 and 7 have been replaced by AF3-class co-folding.**
The homolog acquisition, training set and generated sequences are unaffected;
the structures, docking scores and DFT gaps built on top of them were not
measuring what they claimed.

---

## 1. Where we landed — the short version

| Question | Answer | Evidence |
|---|---|---|
| Do the designs fold like NDH-2? | **Yes** | ESMFold v1 catalytic pLDDT 81 vs 89 natural, 23 shuffled |
| Do they bind FAD and NADH in catalytic geometry? | **Yes** | Boltz C4→N5 median **3.17 Å** vs crystal 3.18 Å; `ligand_iptm` 0.944 vs 0.32 shuffled |
| Do they position NADH on the correct flavin face? | **Yes, near-universally** | **655/656** designs match all 4 verified enzymes (+3.4 side) |
| Can we assess quinone (DHNA) binding? | **No** | 4 methods all fail the negative control — see D6 |
| Can we rank them against each other? | **No** | signal/noise ≈ 1.5 on every metric tried |
| Does any design beat the parent? | **Not established** | all differences sit inside method error |
| Is the training data usable? | **Yes, with caveats** | 54% confident/probable; output is cleaner than input |
| Can we predict mutation effects? | **No** | 4 of 5 known-lethal mutations are invisible (§11.4) |
| What is the bottleneck now? | **Experiment** | nothing has been synthesised or assayed |

You have **656 candidates that are computationally plausible by criteria that
each passed a negative control.** You do not have a defensible ordering of them.

---

## 2. The six defects found, and what each invalidated

### D1 — Structures had the wrong fold *(most serious)*

Tier 3 and the Tier 5 structure step called
`esm.pretrained.esmfold_structure_module_only_150M()` — the structure module
alone, not ESMFold.

| Comparison (parent, 636 aa) | Cα RMSD |
|---|---|
| ESMFold v1 vs template-built holo | **5.12 Å** |
| 150M module vs template-built holo | 30.58 Å |
| ESMFold v1 vs 150M module | 28.01 Å |

Two independent methods agree to 5.1 Å and both disagree with the 150M module by
~30 Å. Its models also contain steric clashes and outright chain breaks
(`gen_1928` has three inside a single 4 Å shell). Mean pLDDT across 1,443
sequences was 50.8, max 58.8; refolded with ESMFold v1 the same sequences average
68.7 with max 87.9 (parent 59.97 → **87.86**).

**Invalidated:** all structures, hence all docking, DFT, topology, and the Tier 3
selection itself.

### D2 — The docking box was not on the binding site

`get_binding_site_center()` returned the centroid of the whole protein and docked
in a 25 Å cube there. In the parent holo structure the flavin sits **16.5 Å from
the protein centroid**, so a ±12.5 Å box cannot contain it. 16 of 128 candidates
returned positive (clashing) energies recorded as scores; `gen_3146` scored NADH
**+29.61** and FAD **+56.69**.

The parent's own benchmark has the same defect —
`redock_parent_nadh_dhna.py` also uses `coords.mean(axis=0)`.

### D3 — Tier 7 measured an ORCA artifact

The QM region was individual atoms within 6 Å of a multi-pose centroid: no
hydrogens, no bond capping, charge fixed at 0, multiplicity guessed. The SCFs had
no real gap, so ORCA reported its 0.1 Eh level shift — **2.7211 eV** — in 31 of 58
runs. The threshold was 2.0 eV, so every one of those failures scored as a pass.
The parser also ignored the beta spin manifold; correcting that alone flips 7 of
59 candidates from pass to fail.

### D4 — NADH docked backwards

Tested against 5KMR (crystal with FAD **and** NAD⁺ resolved): we removed the NAD,
kept the FAD, re-docked with the production protocol. Vina placed the ligand
**reversed** — its adenine landed **1.49 Å** from where the nicotinamide belongs,
and the reactive C4 ended up **12.81 Å** from its true position. NAD(H) is a
pseudo-symmetric dinucleotide and the scoring function cannot tell the ends apart.
This is not fixable by box placement or receptor preparation.

### D5 — Docking scores were rotamer artifact

ESMFold predicts *apo* structures, so side chains relax into the empty pocket.
Placing NADH then collides with whatever points inward. Ablating pocket side
chains to alanine:

| | Spread across 13 structures |
|---|---|
| With predicted side chains | **37.45 kcal/mol** |
| Side chains removed | **3.25 kcal/mol** |

~91% of the score variance was side-chain clashes. The parent — a working enzyme
— scored **+12.09**, below **245 of 248** designs, because its Phe170 (part of the
`GSGFTG` NAD motif) was predicted rotated into the substrate site. Remove side
chains and it scores −6.69, mid-pack.

**This also rules out the expensive fix**: flexible side chains or OpenMM
minimisation would push every score toward its ablated value — the flat 3.25
kcal/mol band. Better physics on approximate backbones would not have helped.

### D6 — Quinone (DHNA) binding cannot be scored by any method tried

Four independent attempts, all failing the same negative control. DHNA is 204 Da
and binds by π-stacking on a **shallow, solvent-exposed** flavin face — the
hardest case for every scoring function available, and the one with no
experimental reference structure.

| Attempt | Result |
|---|---|
| Boltz-2 affinity head | **Inverted** — shuffled decoys +0.55 to +0.83 scored as *better* binders than crystal enzymes +1.59 to +2.08 |
| Vina docking into Boltz holo complexes | **Inverted** — shuffled −7.36 vs real enzymes −6.77 |
| Agreement between the two methods | **14.8 Å mean disagreement** on the same sequences (5.4–24.7 Å) |
| Two-face geometric criterion | designs 78% vs shuffled 33%, but driven entirely by DHNA uncertainty |

**Common cause:** both scoring functions reward contact density
(affinity vs contacts, r = −0.57). A misfolded shuffled protein buries a small
ligand in ~133 contacts; a real quinone site makes ~61–73 because it *has* to be
shallow for electron transfer and product release. Enclosure predicts affinity
for drug-like molecules; it is the wrong objective for a redox cofactor site.

This is why NADH worked and DHNA did not: NADH is 665 Da in a deep dinucleotide
cleft, much closer to the training distribution of both methods.

**What survives:** the *structural* signal from co-folding. `ligand_iptm` 0.98
for real enzymes vs 0.43 shuffled, with DHNA stacked 2.7–2.8 Å from the
isoalloxazine. That still separates real from junk — it just cannot rank.

---

## 3. The current pipeline

| Tier | Status | Method |
|---|---|---|
| Acquisition | valid, see §6 | `acquire_homologs/` |
| Training / generation | valid | GenSLM fine-tune, 10,743 cleaned codons |
| Tier 1 length | valid | 10,743 → 9,699 |
| Tier 2 BLAST | valid with caveat | 9,699 → 1,443 |
| **Tier 3 pLDDT** | **redone** | ESMFold v1, **catalytic-domain** pLDDT ≥ 80 → 774 |
| Tier 4 topology | not run | TMs sit in the appended linker |
| **Tier 5 clustering** | **redone** | CD-HIT 90% identity → **658** |
| **Tiers 6 + 7** | **replaced** | Boltz-2 co-folding, protein + FAD + NADH |

### Two thresholds that share the number 70 — do not confuse them

| Stage | Threshold | Measures |
|---|---|---|
| Tier 3 | pLDDT ≥ 80 (was 70) | confidence in the *structure* |
| Tier 5 | 90% sequence identity | similarity *between candidates* |

Tier 3 is a quality filter. **Tier 5 is not** — it removes near-duplicates. The
inherited 0.7 identity default collapsed 885 candidates to 20, merging genuinely
different designs; 0.9 keeps 769 and removes only duplicates.

### Why the catalytic domain only

Candidates are `[generated catalytic domain] + [parent linker, AA 423–636]`. That
linker is identical in every candidate, so it carries no discriminating
information, and it folds badly with no membrane present.

| | Full construct | Catalytic only |
|---|---|---|
| `ligand_iptm` | 0.877 | **0.952** |
| `complex_plddt` | 0.787 | **0.843** |
| C4→N5 | 3.11–3.19 Å | 3.09–3.13 Å |

Catalytic geometry is unaffected, so the linker is not load-bearing for the
active site. It also removed a construct-length confound that had made designs
appear to out-bind the parent.

---

## 4. Validation evidence

Every metric now in use passed a test against a known answer. This is the part
that was missing from the original pipeline.

### Blind ligand placement vs crystallography

Our superposition-based FAD transfer, tested by deleting FAD from experimental
structures and replacing it:

| Structure | Organism | Whole FAD | Isoalloxazine |
|---|---|---|---|
| 4NWZ | *C. thermarum* (**different organism**) | 0.50 Å | **0.31 Å** |
| 5KMR | *C. thermarum* | 0.82 Å | 0.59 Å |
| 5NA1 | *S. aureus* | 0.82 Å | 0.85 Å |

Placement error scales with anchor superposition RMSD (r = +0.85,
`error ≈ 0.34 × site_rmsd + 0.10`). At our candidates' median site RMSD of 3.36 Å,
expect ~1.3 Å — measured directly on 4NWZ chain D (site RMSD 3.10 → error 1.30 Å).

### Boltz-2 blind test on 5KMR

| | Boltz-2 | Vina docking |
|---|---|---|
| Protein Cα RMSD | 0.43 Å | — |
| FAD isoalloxazine | **0.21 Å** | 0.59 Å (transplant) |
| NAD nicotinamide | **0.48 Å** | **10.69 Å** (reversed) |
| C4N→N5 | **3.19 Å** | 15.30 Å |

Crystal truth 3.18 Å. **Caveat:** 5KMR and 4NWZ are pre-2024 PDB entries and are
almost certainly in Boltz's training data.

### The parent — a genuine prediction

*L. plantarum* NDH-2 has no experimental structure, so it cannot be memorised.

| | Predicted | Crystal (5KMR) |
|---|---|---|
| C4N → N5 | **3.19 Å** | 3.18 Å |
| Ring stacking angle | 14.2° | 16.3° |

**Phe170 moved.** In the ESMFold apo model it sat 1.89–2.16 Å from the
nicotinamide, blocking the site (the D5 artifact). Co-folded with substrate
present it sits at **3.25 Å** — accommodating rather than obstructing.

### Negative controls

| Group | n | `ligand_iptm` | C4→N5 | Affinity | P(bind) |
|---|---|---|---|---|---|
| Designs | 656 | 0.944 | **3.17 Å** | −1.902 | 0.921 |
| Parent | 1 | 0.958 | 3.06 Å | −2.262 | 0.970 |
| Crystal NDH-2 | 3 | 0.971 | 3.16 Å | −1.776 | 0.953 |
| **Shuffled** | 12 | **0.321** | 3.93 Å | **+0.220** | 0.474 |

Shuffled sequences have identical amino acid composition and cannot form a flavin
pocket. Complete separation on every axis.

### The noise floor — why ranking fails

Three seeds on 12 inputs:

| Metric | Across-seed noise | Across-design spread | **S/N** |
|---|---|---|---|
| `ligand_iptm` | 0.009 | sd 0.014 | **1.5** |
| Affinity | 0.166 | sd 0.273 | **1.6** |

Between-design variation is barely above run-to-run noise. **Single-prediction
ranking is not supportable.** Averaging over *k* seeds cuts noise by √k — 5 seeds
would give S/N ≈ 3.7, enough for coarse binning (top vs bottom decile). That is
the only credible route to a ranking, at 5× compute.

---

## 5. Files to use

| Purpose | Path |
|---|---|
| Structures (apo) | `filter_outputs/pipeline_results/tier3_structures_v1/*.pdb` |
| pLDDT, whole construct | `filter_outputs/pipeline_results/tier3_plddt_v1.csv` |
| pLDDT, catalytic domain | `filter_outputs/pipeline_results/tier3_plddt_catalytic.csv` |
| Tier 3 selection (≥80) | `filter_outputs/pipeline_results/tier3_cat80.fasta` (774) |
| Tier 5 representatives | `filter_outputs/pipeline_results/tier5_cat80_id90.fasta` (658) |
| **Co-folded complexes (NADH)** | `boltz_production/out_chunk_*/` (679, protein + FAD + NADH) |
| **Co-folded complexes (quinone)** | `boltz_dhna/out_chunk_*/` (681, protein + FAD + DHNA) |
| Two-face analysis | `boltz_dhna/two_face_analysis.csv` |
| Verified NDH-2 references | `acquire_homologs/verified_ndh2_references.fasta` |
| Experimental structures | `reference_structures/{4NWZ,5KMR,5NA1,5NA4}.pdb` |
| Cofactor/substrate reference | `parent_info/binding_sites/cofactor_substrate_reference.json` |
| Training data audit | `acquire_homologs/training_data_audit.csv` |
| Legacy DFT audit | `filter_outputs/pipeline_results/tier7/tier7_dft_audit.csv` |

### Current code

| File | Purpose |
|---|---|
| `filter_outputs/tier3_esmfold/refold_esmfold_v1.py` | full ESMFold v1 |
| `filter_outputs/tier3_esmfold/rescore_plddt_catalytic.py` | catalytic-domain pLDDT |
| `filter_outputs/tier3_esmfold/run_boltz.sbatch` | single Boltz run |
| `filter_outputs/tier3_esmfold/run_boltz_array.sbatch` | Boltz array |
| `acquire_homologs/audit_training_data.py` | training set quality audit |
| `filter_outputs/tier6_docking/binding_site.py` | site location (still used for analysis) |
| `filter_outputs/tier7_dft/*` | rebuilt but **not recommended** — see §7 |

---

## 6. Files NOT to use

Nothing is deleted; it is kept for reproducibility. None of it should inform a
decision.

**Structures (D1):** `filter_outputs/pipeline_results/tier5_structures/*.pdb`,
`parent_info/outputs/parent_ndh2_lactobacillus.pdb` (wrong fold),
`pipeline_results/tier5_structures/`, `pipeline_results/homolog_structures/`

**Docking (D1+D2+D4+D5):** `filter_outputs/pipeline_results/tier6/*`,
`parent_info/parent_results.json`, `parent_info/binding_sites/{nadh,dhna,fad}_site_residues.csv`
(derived from blind-docked poses), `pipeline_results/homolog_docking_scores.csv`

**DFT (D1+D2+D3):** `filter_outputs/pipeline_results/tier7/tier7_dft_scores.csv`,
`tier7_dft.fasta`, `filter_outputs/experiments/tier6_7_shortlist_20260715_01/` (all)

**Downstream analyses:** `analyze_passed_outputs/pass_all_13.fasta`,
`tier6_msa/`, `tier7_msa/` — including `recommendations_top_positions.txt`, the
source of the 46M/56R/25H/61H/48E/63Q hotspots

**Narrative documents:** `docs/archive/NDH2_PROJECT_META_SUMMARY.md`,
`docs/archive/TIER6_ANALYSIS_SUMMARY.md`, `docs/archive/TIER7_FINAL_RESULTS.md`,
`docs/archive/PARENT_VS_CANDIDATES_SUMMARY.md`, `docs/archive/HOMOLOG_*.md`

> The headline claim that `ndh2_10k_generated_1023` beats the parent and all
> natural homologs compares two blind-docked values computed on wrong folds, with
> a margin of 0.2 kcal/mol against a method error of ~2.5. It is not evidence
> either way.

**Kept as controls, not results:** `filter_outputs/pipeline_results/tier6_v2/`
(correct box, wrong structures), `tier6_parent_v2/`, `placescore_v2/`,
`ablation/` — these quantify what each defect cost.

---

## 7. Training data

Audit of all 2,271 sequences against criteria independent of the suspect HMM
(Rossmann motif position + identity/coverage to 5 verified NDH-2):

| Source | n | confident | probable | questionable | likely **not** NDH-2 |
|---|---|---|---|---|---|
| balanced | 1,081 | **591 (55%)** | 184 | 295 | 11 |
| strict_hmm | 1,190 | **300 (25%)** | 156 | **670 (56%)** | 64 |
| TOTAL | 2,271 | 891 | 340 | 965 | 75 |

60.3% carry both Rossmann motifs in position; median identity to a verified
NDH-2 is 0.314.

### Why `strict_hmm` is contaminated

`run_hmmer_screen.sh` has two defects:

1. **The HMM is circular** — built from `ndh2_proteins_expanded.fasta`, the same
   fetched set it screens. Contamination gets modelled, then confirmed.
2. **No score threshold** — the allowlist keeps *every* target appearing in
   `hits.tbl`, with no bit-score or E-value cutoff.

Independently corroborated: 6 of 7 `strict_hmm` sequences used as positive
controls failed to form an NDH-2 architecture when co-folded — FAD landed at the
protein centroid (4.4–4.7 Å) instead of a buried Rossmann pocket (12.6 Å in the
one that worked), leaving no adjacent substrate site.

### Is it worth retraining?

**Probably not.** The generated candidates are *cleaner than their training data*
(46/60 with both motifs vs 60.3%), and they co-fold with FAD and NADH at 3.17 Å
median C4→N5 — indistinguishable from real enzymes. The model learned the
dominant signal.

If you want to try, the cheap version needs no new data: **1,231 confident +
probable sequences** are already identified in the audit CSV. Fix the acquisition
(curated HMM seed + real score cutoff) only if expanding the set.

### If you do retrain, pre-register the mark

Composite plausibility rate over a **random sample of raw generations** (not
survivors — that conditions on the outcome):

- both Rossmann motifs, correctly positioned
- catalytic-domain pLDDT ≥ 80
- Boltz `ligand_iptm` ≥ 0.90
- C4→N5 in 2.8–4.0 Å

With N = 500 per model, a 7-point change in pass rate is significant at p < 0.01;
under ~5 points is not resolvable. **Report novelty (max identity to training set)
alongside** — a gain that comes with reduced novelty is memorisation, not
improvement.

---

## 8. Environment and cluster notes

- **Boltz requires sm_75+.** The cluster's **v100 (sm_70) and p100 (sm_60) nodes
  FAIL** with `no kernel image is available for execution on the device`. Use
  `nvidia_l40s`, `h100`, `h200` or `h20`. ESMFold (torch 1.10) runs fine on v100.
- **Do not use `set -u` in sbatch scripts.** The `my_esmfold` conda `activate.d`
  hooks reference `MKL_INTERFACE_LAYER` unbound, so activation aborts. This killed
  the 2026-07-22 `t7_rerun_serial` job.
- **ORCA counts Slurm *tasks* as MPI slots.** `--ntasks=1 --cpus-per-task=8` gives
  OpenMPI one slot and aborts in Startup; use `--ntasks=8 --cpus-per-task=1`.
  Vina is threaded, so the opposite applies there.
- Boltz env: `/resnick/groups/shapirolab/trao2/envs/boltz` (Python 3.11,
  boltz 2.2.1). `--no_kernels` avoids a `cuequivariance_torch` dependency.
- Throughput: ~1–3 min per co-folded complex on an L40S; 682 predictions across
  8 GPUs took ~2 h.

---

## 9. Known limitations

1. **No experimental validation.** Nothing has been synthesised or assayed.
2. **No usable ranking.** S/N ≈ 1.5 on all metrics; multi-seed averaging is the
   only credible route.
3. **Crystal validations may be memorised.** 4NWZ/5KMR/5NA1 predate Boltz's
   training cutoff. The parent prediction is the honest generalisation test.
4. **Affinity head is out of distribution** — trained largely on drug-like
   molecules, not cofactors against designed enzymes. Validated as discriminating
   real from shuffled; **not** validated for ranking.
5. **Tier 2 has no coverage requirement** — identity comes from the first HSP of
   the best hit, so a short high-identity match passes like a full-length one.
   This stage removed 85% of its input and has never been validated.
6. **Quinone binding is unassessable with current methods** (D6). Four
   approaches inverted or disagreed. *Correction (2026-12-03):* quinone-bound
   NDH-2 structures do exist: yeast Ndi1 4G73 (FAD + NADH + ubiquinone-5, 2.52 Å)
   and 4G74 (FAD + UQ5, 2.48 Å). They are a distant homolog (~26% identity to
   *L. plantarum*) and were not used here, so these methods were never tested
   against a real quinone pose. The structures we did use (4NWZ, 5KMR, 5NA1)
   have no quinone.
7. **Validation is per-metric AND per-ligand.** `ligand_iptm` and the Boltz
   affinity head come from the same model and were validated together on NADH,
   yet one transfers to DHNA and the other inverts. A metric that passed one
   control has not thereby passed others.

---

## 10. Open work

- ~~DHNA co-folding~~ — **done, and closed as unusable for ranking (D6).** All
  681 complexes computed (`boltz_dhna/`), two-face analysis in
  `boltz_dhna/two_face_analysis.csv`. The four verified NDH-2 enzymes behave
  exactly as the mechanism requires (NADH at +3.4, quinone negative), confirming
  the criterion is real — but no method places DHNA reliably enough to score
  designs by it. Do **not** use the 78% opposite-face rate as a filter.
- **Multi-seed averaging** — 5 seeds would give S/N ≈ 3.7 and permit coarse
  ranking.
- **Experimental testing** — the actual bottleneck. Suggest the parent as control
  plus 5–10 designs chosen for *diversity*, not a fabricated ranking.

---

## 11. Catalytic conservation, and the point-mutation strategy

### 11.1 A scoring error worth understanding

The first pass scored each design against **the parent's** residue at every
catalytic contact position. That was wrong, and it inverted the conclusion.

NDH-2 is a protein family. At many active-site positions, different organisms
use different residues and all of them work:

| Contact position | Parent (*L. plantarum*) | 4NWZ | 5KMR | 5NA1 |
|---|---|---|---|---|
| 13 | **F** | Y | Y | Y |
| 38 | **D** | N | N | N |
| 39 | **R** | K | K | K |
| 44 | **T** | Y | Y | Y |

A design with lysine at 39 — exactly what three real NDH-2 enzymes have — was
counted as a failure. That measures *"is this L. plantarum?"*, not *"is this
NDH-2?"*. **28 of the 57 contact positions vary like this.**

Scoring only the **29 positions identical across all four verified enzymes**
gives the opposite result:

| | Median |
|---|---|
| Conservation at truly conserved catalytic positions | **0.621** |
| Overall sequence identity to parent | 0.306 |
| **Enrichment** | **2.03×** |

The designs conserve genuinely constrained catalytic residues at **twice** the
background substitution rate. The model learned which positions matter.

Files: `filter_outputs/pipeline_results/catalytic_conservation.csv` (parent-based,
**superseded**) and `catalytic_conservation_strict.csv` (**use this one**).

The 29 constrained positions: G10, A11, G12, G15, T47, H50, V83, L109, G110,
F116, G167, G169, F170, T171, G172, E174, V202, E203, A204, A205, I237, W260,
G263, V264, G302, D303, P317, V356, K383.

### 11.2 Design convergence splits into two very different classes

279 positions have >50% of designs agreeing on a residue the parent lacks; 33 of
those contact the ligands. They are **not** equivalent:

| Class | n | Meaning |
|---|---|---|
| **A** — designs agree with **all** crystals against the parent | **4** | parent is the outlier; defensible hypothesis |
| **B** — designs differ from parent **and** all crystals | **21** | likely model bias, not discovery |
| mixed — crystals disagree among themselves | 8 | uninformative |

**Class A (defensible):** N210P (99%), V320A (95%), S235T (94%), R39K (89%) —
each matching all three crystal enzymes.

**Class B (suspicious):** F170P (98%), A204G (98%), I237V (98%), V202L (97%),
H50Y (97%), L109T (97%) — all at positions *conserved in every verified enzyme*.
F170 is the phenylalanine that stacks the nicotinamide; proline there would
likely destroy the site. When 97% of designs converge on something no real enzyme
has, model bias from the contaminated training set (§7) is the likelier
explanation than a discovery.

> The July 2026 hotspot list (46M, 56R, 25H, 61H, 48E, 63Q) contains **none** of
> the Class A positions. Combined with its reliance on the invalidated DFT and
> docking scores, those recommendations should not be used.

File: `filter_outputs/pipeline_results/design_convergence.csv`

### 11.3 Why point mutants, not whole designs

Synthesising 656 novel proteins is prohibitive; site-directed mutagenesis of the
parent is cheap. It is also **scientifically better**: every mutant differs from a
known-functional enzyme by one residue, so any activity change is attributable.

A panel of 17 constructs is in `boltz_mutants/` (`panel.csv`), scanned with
3 seeds to beat the S/N ≈ 1.5 noise floor:

| Tier | n | Purpose |
|---|---|---|
| reference | 1 | unmutated parent catalytic domain |
| **candidate** | 4 | Class A — parent → family consensus |
| **model_vs_family** | 4 | Class B — does the model know something, or is it wrong? |
| **disruptive** | 5 | conserved catalytic residues → Ala; these *should* break |
| neutral | 3 | non-contact positions; controls for mutagenesis artifacts |

The disruptive tier is essential: it calibrates the assay. If E174A, F170A and
G167A do **not** reduce activity, the assay is not measuring NDH-2 catalysis and
no other result from the panel means anything.

**Expectation management.** Predicting *disruption* is reliable — remove a
conserved catalytic residue and the geometry breaks. Predicting *improvement* is
exactly where every metric in this project failed. Treat the panel as
calibration plus a small bet, not as a list of predicted winners.

### 11.4 Mutation panel results — the readout has low sensitivity

17 constructs (parent catalytic domain + 16 single mutants), co-folded with FAD
and NADH, 3 seeds each. Wild type: `ligand_iptm` 0.961, C4→N5 3.12 Å.

| Construct | Tier | Δ`ligand_iptm` | ΔC4→N5 |
|---|---|---|---|
| **E174A** | disruptive | −0.013 | **+3.42 Å** ✓ |
| F170A | disruptive | −0.005 | +0.38 Å |
| **G167A** | disruptive | −0.004 | **−0.01 Å** ✗ |
| **H50A** | disruptive | +0.000 | **−0.03 Å** ✗ |
| **T171A** | disruptive | −0.001 | **−0.02 Å** ✗ |
| B_F170P | model_vs_family | −0.004 | +0.54 Å |
| Class A candidates (mean) | candidate | −0.002 | −0.03 Å |
| Neutral controls (mean) | neutral | −0.001 | −0.01 Å |

**The disruptive tier mostly fails to disrupt.** Only E174A — the conserved
glutamate — moves NADH out of catalytic range. **G167A**, the first glycine of
the `GSGFTG` Rossmann motif and a textbook way to abolish dinucleotide binding,
shows **no change at all**. So do H50A and T171A.

`ligand_iptm` is useless at this scale: the whole panel spans 0.948–0.961, and
neutral surface swaps move it as much as known-lethal mutations do.

**Consequence: a mutation "looking fine" carries almost no information**, because
mutations that should destroy the enzyme also look fine. Had the disruptive
controls been omitted, the four Class A candidates (Δ ≈ −0.002) would have been
reported as promising. They cannot be.

The one real signal: F170A (+0.38 Å) and F170P (+0.54 Å) both perturb the
geometry, consistent with Phe170 being the nicotinamide stacking platform — and
supporting the reading that Class B convergence is model bias, since the designs'
98% preference for proline there is genuinely disruptive.

**Use E174A and G167A as assay controls, not predictions.** Both should abolish
activity experimentally. The model sees the first and is blind to the second —
so the pair calibrates the assay *and* quantifies where the computation fails.

Files: `boltz_mutants/` (panel.csv, inputs/, results_seed{11,22,33}/)

---

## 12. MSA conservation — the one analysis that did not fail

### 12.1 What it is

A multiple sequence alignment lines up thousands of related proteins so that
equivalent positions share a column. Reading *down* a column shows what evolution
chose at that position across every species sampled.

Boltz builds an MSA for every prediction, so one already existed for the parent:
**11,046 NDH-2 homologs** from UniRef and BFD/MGnify, at
`boltz_validation/out_parent/boltz_results_parent/msa/parent_unpaired_tmp_env/`.

For each of the parent's 636 positions we tally which residues appear and how
often. 403 positions had adequate coverage; the C-terminal membrane domain is
sparse because most homologs lack it.

### 12.2 Why it works when structure-based methods did not

Every failed method (D1–D6, §11.4) required **predicting a structure and then
scoring it**. Predictions carry rotamer error and the scoring functions carry
training biases — which produced the 2.7211 eV artifact, a reversed NADH, a
working enzyme ranked below 245 of 248 designs, and a mutation panel in which
G167A registered a −0.01 Å change.

MSA statistics predict nothing. They count real sequences that were under real
selection. There is no structure, no scoring function, and no signal-to-noise
floor to fight.

### 12.3 Consensus mutagenesis

Where the parent carries a minority residue at a position the family strongly
prefers, reverting to consensus is an established route to improved stability
and expression. Strong candidates: consensus ≥ 50%, parent ≤ 15%.

**26 such positions**, of which **18 are independently corroborated** by
convergence among the 656 generated designs:

| Mutation | MSA consensus | Parent | Homologs | Designs | Crystals |
|---|---|---|---|---|---|
| **A354G** | **95%** | 1.1% | 8,071 | 88% | G G G |
| I209L | 83% | 4.7% | 9,848 | 93% | L L L |
| G148A | 81% | 7.2% | 9,626 | 99% | F F Y |
| M224L | 80% | 12.6% | 9,846 | 88% | L L L |
| T19A | 71% | 10.1% | 9,267 | 86% | A A V |
| **S108A** *(catalytic)* | 65% | 7.8% | 9,924 | 97% | G G A |

Catalytic-site consensus deviations: **S108A, D357V, V356M**.

### 12.4 It corrected two earlier recommendations

Two of the four Class A candidates (§11.2) do **not** survive:

| Mutation | Designs + crystals | MSA over ~10,000 homologs |
|---|---|---|
| N210P | 99%, P P P | consensus **P** (53%) — supported |
| S235T | 94%, T T T | consensus T only 36% — weak |
| **V320A** | 95%, A A A | consensus is **V** (48%) — parent already consensus |
| **R39K** | 89%, K K K | consensus is **R** (40%) — parent already consensus |

Three crystal structures is a small sample. Ten thousand sequences is not. V320A
and R39K were dropped from the experimental panel.

### 12.5 Caveats

1. **Conservation predicts importance, not direction.** A residue may be
   conserved for folding, expression or regulation rather than catalysis.
2. **Sequence weighting is approximate.** A position-based Henikoff scheme
   down-weights redundant sequences, but the reported "effective sequences"
   figure is normalised to the raw count and is not meaningful — read the
   per-position `n_observed` instead.
3. **Only 403 of 636 positions were scorable.** The membrane linker is not
   covered; no conclusions about it can be drawn here.

### 12.6 Files

| Path | Contents |
|---|---|
| `acquire_homologs/msa_consensus_sites.py` | the analysis |
| `filter_outputs/pipeline_results/msa_consensus_sites.csv` | 403 positions: consensus AA, frequencies, entropy, catalytic flag |
| `EXPERIMENTAL_PANEL.md` | **the recommended experiment** — 12 constructs, whole-cell assay guidance, expected outcomes |

---

## 13. File index — code written in this session

| Path | Purpose | Status |
|---|---|---|
| `filter_outputs/tier3_esmfold/refold_esmfold_v1.py` | full ESMFold v1 refolding | current |
| `filter_outputs/tier3_esmfold/rescore_plddt_catalytic.py` | catalytic-domain pLDDT | current |
| `filter_outputs/tier3_esmfold/reselect_tier3_v1.py` | re-apply Tier 3 | current |
| `filter_outputs/tier3_esmfold/run_boltz.sbatch` | single Boltz run | current |
| `filter_outputs/tier3_esmfold/run_boltz_array.sbatch` | Boltz array | current |
| `filter_outputs/tier3_esmfold/run_boltz_dhna_array.sbatch` | DHNA co-folding array | current |
| `filter_outputs/tier6_docking/binding_site.py` | flavin-site location, validated to 0.31 Å | current |
| `filter_outputs/tier6_docking/build_holo_receptors.py` | FAD placement into apo structures | superseded by co-folding |
| `filter_outputs/tier6_docking/place_and_score.py` | place-and-score NADH | superseded (D5) |
| `filter_outputs/tier6_docking/sidechain_ablation_test.py` | diagnostic that proved D5 | diagnostic |
| `filter_outputs/tier6_docking/dock_dhna_into_holo.py` | DHNA docking | failed control (D6) |
| `filter_outputs/tier6_docking/tier6_docking.py` | rebuilt Vina docking | superseded by co-folding |
| `filter_outputs/tier7_dft/{qm_region,orca_io,tier7_dft}.py` | rebuilt DFT | not recommended |
| `filter_outputs/tier7_dft/audit_legacy_dft.py` | audit of pre-rebuild DFT | diagnostic |
| `filter_outputs/tier7_geometry/hydride_geometry.py` | C4→N5 geometry filter | superseded by co-folding |
| `filter_outputs/tier7_geometry/catalytic_conservation.py` | catalytic contact conservation | current |
| `acquire_homologs/audit_training_data.py` | training-set quality audit | current |
| `acquire_homologs/msa_consensus_sites.py` | **MSA consensus analysis** | **current, primary** |

### Key outputs

| Path | Contents |
|---|---|
| `filter_outputs/pipeline_results/tier3_structures_v1/` | 1,444 ESMFold v1 structures |
| `boltz_production/out_chunk_*/` | 679 co-folded protein+FAD+NADH complexes |
| `boltz_dhna/out_chunk_*/` | 681 co-folded protein+FAD+DHNA complexes |
| `boltz_mutants/results_seed{11,22,33}/` | 17-construct mutation panel, 3 seeds |
| `reference_structures/` | 4NWZ, 5KMR, 5NA1, 5NA4 crystal structures |
| `acquire_homologs/verified_ndh2_references.fasta` | 5 verified NDH-2 sequences |
| `acquire_homologs/training_data_audit.csv` | per-sequence training-set verdicts |
| `EXPERIMENTAL_PANEL.md` | **the recommended experiment** — 12 constructs, whole-cell assay guidance, expected outcomes |
