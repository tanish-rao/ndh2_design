# NDH-2 Point-Mutation Panel — Recommended Experiment

**Date: 2026-08-15** (revised 2026-09-16)  ·  **13 constructs (+3 optional Tier 4)**
**Background: parent NDH-2 from *Lactobacillus plantarum* (636 aa), `parent_info/parent_enzyme.fasta`**

Site-directed mutagenesis of the parent, not synthesis of novel proteins. Every
construct differs from a known-functional enzyme by one residue, so any change
in activity is attributable to that residue.

---

## Why these and not others

Three independent lines of evidence were available. Only one of them survived
its negative controls, so the panel is weighted accordingly.

| Evidence | Status | Used how |
|---|---|---|
| **MSA conservation** across 11,046 natural homologs | **passes** — counts real sequences, predicts nothing | primary |
| Design convergence across 656 generated candidates | supporting only — model bias possible (§11.2 of `WHICH_FILES_ARE_VALID.md`) | corroboration **and filter** |
| Crystal-structure residues (4NWZ, 5KMR, 5NA1) | supporting only — n = 3 is a small sample | corroboration |
| Structure-based scoring (docking, DFT, Boltz confidence) | **fails** — see D1–D6 | **not used** |

**How the 656 designs shaped this panel.** Of 26 MSA-strong candidates, 18 were
corroborated by design convergence and 8 were not. Tier 1 was drawn from the
corroborated set, so the designs acted as a filter as well as as evidence — they
could only *remove* candidates, never add one the MSA did not already support.
`G333N` is the deliberate exception (see Tier 1).

The mutation panel already run computationally (`boltz_mutants/`) showed the
structural readout cannot resolve these: **4 of 5 known-lethal mutations were
invisible**, including G167A in the Rossmann motif. So no construct below is
recommended on the strength of a predicted structure.

---

## Tier 1 — Consensus mutations (the bet)

The parent carries a minority residue where the family strongly prefers another.
Consensus mutagenesis typically yields ~50% neutral-to-stabilising substitutions,
most often improving thermostability and expression.

| Mutation | MSA consensus | Parent freq | Homologs | Designs agree | Crystals |
|---|---|---|---|---|---|
| **A354G** | **95%** Gly | 1.1% | 8,071 | 88% | G G G |
| **I209L** | 83% Leu | 4.7% | 9,848 | 93% | L L L |
| **G148A** | 81% Ala | 7.2% | 9,626 | 99% | F F Y |
| **M224L** | 80% Leu | 12.6% | 9,846 | 88% | L L L |
| **T19A** | 71% Ala | 10.1% | 9,267 | 86% | A A V |
| **G333N** | 82% Asn | **1.2%** | 8,296 | **disagree (Leu, 39%)** | A A R |

`A354G` is the strongest single result in the project: four independent sources
agree, and the parent's residue appears in ~1% of the family.

**`G333N` is included deliberately despite design disagreement.** It carries the
second-strongest evolutionary signal in the entire analysis — 82% of 8,296
homologs prefer Asn, and the parent's Gly appears in 1.2%. Its only demerit is
that the generated designs converge weakly on Leu (39%) instead, and the three
crystal enzymes have A/A/R — i.e. neither the parent's residue nor the consensus.

That disagreement makes it *more* informative, not less. Every other Tier 1
mutation has both evolution and the model behind it; this one isolates evolution
alone. If G333N behaves like the corroborated mutations, design agreement adds
little and MSA support is sufficient. If it behaves differently, that quantifies
what the model contributes beyond sequence statistics — which is exactly the
question needed to decide whether the 656 designs are worth synthesising later.

## Tier 2 — Catalytic-site consensus mutations (activity)

These contact FAD or NADH, so they are the ones most likely to move *activity*
rather than stability.

| Mutation | MSA consensus | Parent freq | Homologs | Note |
|---|---|---|---|---|
| **S108A** | 65% Ala | 7.8% | 9,924 | also 97% design convergence; crystals G G A |
| **D357V** | 57% Val | 0.5% | 8,057 | parent residue nearly absent from the family |
| **V356M** | 62% Met | 12.7% | 8,055 | adjacent to D357 |

## Tier 3 — Assay controls (essential)

**Do not omit these.** They calibrate the assay and bound where computation fails.

These are **not** MSA candidates. The parent already carries the family-optimal
residue at these positions (E174: Glu in **98%** of homologs; G167: Gly in
**100%**), so there is nothing to improve. E174A and G167A are drawn from the 29
positions conserved across all four verified enzymes, for known mechanistic role;
H140A was promoted here from Tier 4 after both orthogonal scorers contradicted its
neutral assignment. All three are expected to **break** the enzyme.

| Mutation | Expectation | Why |
|---|---|---|
| **E174A** | abolish or strongly reduce | conserved Glu at the flavin face; the *only* mutation the structural readout detected (NADH displaced +3.42 Å) |
| **G167A** | abolish or strongly reduce | first Gly of the `GSGFTG` Rossmann motif. **The computation predicts no effect at all**, so this measures the blind spot directly |
| **H140A** | abolish or strongly reduce — via **stability**, not catalysis | added 2026-09-16; see below |
| **wild-type parent** | full activity | reference |

### H140A — a prospective test, not a retrospective one

E174A and G167A were selected *because their mechanism was already known*. They
confirm that the scorers reproduce textbook biochemistry, which is reassuring but
not surprising.

`H140A` is different, and it is the only construct of its kind in the panel. It
was flagged by ESM-2 (−9.58) and DCA (−7.39) with **no mechanistic prior at all**
— it entered the panel as a Tier 4 *neutral* control and both methods contradicted
that assignment. Only afterwards did the structure supply an explanation
(`variant_scoring/residue_environment.py`):

  * 15.8 Å from FAD and 17.9 Å from NADH — **not an active-site residue**;
  * exposed (burial 16 against a median of 18), so not a packed-core residue;
  * but the imidazole makes a tight **2.62 Å hydrogen bond to Thr257 OG1**, plus
    a 3.25 Å contact to the Tyr256 backbone and aromatic packing against Phe126.

Residues 140 and 256/257 are 116 apart in sequence and in contact in space:
H140 is a long-range staple. H140A is therefore predicted to destabilise the
fold rather than to disable chemistry.

That makes it the sharpest available test of the scorers, because the prediction
came first and the mechanism second.

### The three lethal controls give three different signatures

Only meaningful if activity is normalised to enzyme abundance (see the whole-cell
section below). The point of including H140A is that it should fail *differently*:

| Construct | Abundance | Activity per enzyme | Diagnosis |
|---|---|---|---|
| E174A, G167A | normal | **~zero** | catalytic defect |
| **H140A** | **reduced** | ~normal | **stability/folding defect** |
| E242A, V185A, T94A | normal | normal | nothing happened |

If all three lethals look identical, the assay is reporting "broken or not" and
cannot separate stability from catalysis — which matters directly for Tier 1,
where consensus mutations are expected to act on expression rather than turnover.
So this construct also validates the normalisation scheme itself.

If H140A comes back fully active, the destabilisation is either predicted wrongly
or too mild to matter in vivo; either way that bounds how far ESM-2 and DCA can be
trusted away from the active site.

### Why alanine specifically

Alanine scanning is "delete the side chain, change nothing else". Alanine's side
chain is a single methyl — the simplest non-glycine side chain — so substituting
it removes the original chemistry (charge, H-bonding, aromaticity, bulk) without
introducing new chemistry and without altering backbone behaviour. Glycine would
also delete the side chain but adds backbone flexibility, confounding the result;
serine introduces new H-bonds; proline destroys local geometry.

**G167A is the opposite experiment.** Glycine has no side chain to delete, so
G→A *adds* a methyl group. Rossmann-motif glycines are invariant precisely
because the backbone packs tightly against the bound dinucleotide and there is no
room for any side chain. G167A tests whether that absence is required.

## Tier 4 — Negative controls (optional, cheap)

Confirm the readout is not simply responding to "a mutation happened".

### Selection criteria

1. **No ligand contact** — not among the 57 FAD/NADH contact positions.
2. **Parent already matches the family consensus** — so the mutation is not
   secretly a consensus reversion in either direction.
3. **Position is variable across the family** — high entropy, low consensus
   frequency, i.e. evolution tolerates almost anything there.
4. **Solvent-exposed** — burial at or below the median (20 neighbours within
   10 Å of Cβ in the parent structure), so the substitution is not destabilising
   a packed core.

5. **Flat on every orthogonal scorer** — added 2026-09-16. A control must be
   predicted to do *nothing*; near-zero on each method, not merely
   non-favourable. See §"Cross-method scoring" below.

| Mutation | Consensus freq | Entropy | Burial | Homologs | ESM-2 | DCA dE |
|---|---|---|---|---|---|---|
| **E242A** | E at **24%** | 0.713 | **11** | 9,672 | **+0.47** | **−1.01** |
| **V185A** | V at **12%** | **0.879** | 18 | 9,845 | −0.55 | −4.12 |
| **T94A** | T at 17% | 0.854 | 17 | 9,838 | −2.41 | −3.11 |

`V185A` and `T94A` sit at the least constrained positions in the protein —
evolution has left them essentially free. `E242A` is the flattest of 17
candidates screened, by a factor of two.

**`H140A` was moved to Tier 3 on 2026-09-16.** Both orthogonal scorers call it severely
deleterious — ESM-2 **−9.58**, DCA **−8.27** — i.e. comparable to `E174A`, a
mutation *designed* to abolish activity, and the verdict is stable across every
regularisation setting tested. Re-checked against the criteria above it never
qualified: His at **57%** consensus with entropy **0.489**, against a candidate
pool spanning 0.700–0.879. Criterion 3 asks for low consensus and high entropy;
H140A is the most constrained position of the three and was admitted in error.

A negative control that silences the enzyme is worse than having none: it makes
a working assay look non-specific, and would have been read as "mutagenesis is
introducing an artifact" (see the reading table at the end of this document). It
is retained in the panel, but as a Tier 3 construct expected to fail — and, being
the one prediction made with no mechanistic prior, it is the sharpest test of the
scorers in the whole panel. See "H140A — a prospective test" under Tier 3.

Selection is reproducible via `variant_scoring/pick_negative_control.py`, which
also implements the burial definition quoted above rather than leaving it ad hoc.

**Replaced from an earlier draft:** `K250A` and `L300A` were dropped. At both,
the parent is **not** the consensus (family prefers Gly at 69% and Val at 45%
respectively), so mutating them could produce a genuine effect — disqualifying
them as negative controls. `L300` is also buried (32 neighbours vs median 20).

---

## Dropped, and why

| Mutation | Reason |
|---|---|
| V320A | designs + 3 crystals favoured Ala, but across 10,046 homologs the parent's **Val is consensus (48%)** |
| R39K | same pattern — parent's **Arg is consensus (40%)** |
| F170P, H50Y, V202L, I237V | designs converge on residues found in **no** verified enzyme; likely model bias from contaminated training data (§7) |
| 46M, 56R, 25H, 61H, 48E, 63Q | the July 2026 hotspot list — derived from invalidated DFT and docking, and none appears in any current analysis |

---

## Honest expectations

1. **Conservation predicts importance, not direction.** A residue may be conserved
   for folding, expression or regulation rather than catalysis. A consensus
   mutation can be neutral, stabilising, or occasionally worse.
2. **No computational method here can rank these.** The ordering within Tier 1
   reflects strength of evolutionary evidence, not predicted activity.
3. **Tier 3 is the most valuable part.** Whatever the candidates do, the controls
   tell you whether the assay works and how far the computation can be trusted —
   which informs every future round.
4. **Tier 1 mutations are mostly outside the active site.** They are expected to
   affect stability/expression more than turnover. Tier 2 is where an activity
   change would show up.
5. **In a whole-cell assay the readout confounds expression with catalysis.**
   See the whole-cell section below — normalisation to enzyme abundance is
   required before any construct can be called better or worse.

---

## Files

| Path | Contents |
|---|---|
| `acquire_homologs/msa_consensus_sites.py` | MSA conservation analysis |
| `filter_outputs/pipeline_results/msa_consensus_sites.csv` | per-position consensus, parent frequency, entropy (403 positions) |
| `filter_outputs/pipeline_results/design_convergence.csv` | design convergence, Class A/B split |
| `filter_outputs/pipeline_results/catalytic_conservation_strict.csv` | per-design conservation at the 29 constrained catalytic positions |
| `boltz_mutants/panel.csv` | the computational panel already run |
| `boltz_validation/out_parent/.../msa/parent_unpaired_tmp_env/*.a3m` | the 11,046-sequence alignment |
| `WHICH_FILES_ARE_VALID.md` | full provenance: six defects, what is valid, what is not |

---

## Whole-cell assay — design considerations

The panel is intended for a **whole-cell** readout rather than purified enzyme.
That changes what is being measured and how it must be interpreted.

### What a whole-cell signal actually is

```
signal per cell  =  expression level  x  folding efficiency  x  specific activity
```

Three variables, one number. A mutation that improves turnover but expresses
poorly reads as neutral; one that does nothing catalytically but folds better
reads as an improvement. **Normalisation to enzyme abundance is therefore not
optional** — a Western blot against an epitope tag, or activity expressed per
unit of recombinant protein. Without it the panel cannot distinguish "more
enzyme" from "better enzyme".

### This favours Tier 1, and it is why

Consensus mutagenesis predominantly improves **stability and expression** rather
than turnover. Purified assays are blind to that; a whole-cell readout sees it
directly as increased signal. So the six Tier 1 mutants have a better chance of
registering here than they would purified — but the mechanism will be expression,
not catalysis, unless the normalised activity also moves.

**Tier 2 (S108A, D357V, V356M) is where specific activity would change**, since
those residues contact FAD or NADH. A Tier 2 mutant that drops while expressing
normally is a genuine catalytic effect.

### Host background is the main risk

*E. coli* carries its own NDH-2 (`ndh`) and NDH-1 (`nuo`). Endogenous NADH
oxidation can dominate a whole-cell measurement entirely. The conventional host
for NDH-2 complementation is an **`ndh⁻ nuo⁻` double mutant**; in a wild-type
background you are largely measuring host respiration with a small perturbation
on top.

Growth complementation in such a strain is an alternative readout and is often
more robust than a rate measurement in intact cells.

### The dead controls define the floor

In whole-cell format, **E174A and G167A become the assay's zero.** Both should be
catalytically inactive, so whatever signal they produce is background: host
enzymes, non-specific NADH oxidation, assay noise.

| Observation | Interpretation |
|---|---|
| wild-type >> E174A ≈ G167A | assay is reporting your enzyme — proceed |
| wild-type ≈ E174A ≈ G167A | assay is dominated by background; nothing else is interpretable |
| E174A dead but G167A active | unexpected; re-examine the construct before trusting anything |

This is a stronger reason to include them than in a purified assay, where the
zero is trivially known.

### One confounder you do not have

Every mutation in the panel lies between positions **19 and 357** — entirely
within the soluble catalytic domain. The membrane-association region (AA 423–636)
is untouched in all 12 constructs, so membrane insertion and localisation should
be uniform across the panel. Differences in signal cannot be attributed to
mis-localisation.

### Practical checklist

1. `ndh⁻ nuo⁻` host, or explicit measurement of the untransformed-host baseline.
2. Expression normalisation (tag + Western, or equivalent).
3. All 12 constructs in the same batch, same induction conditions.
4. Wild-type, E174A and G167A on every plate, not once at the start.
5. Record growth/OD alongside activity — membrane-protein overexpression imposes
   variable burden, which can masquerade as an activity difference.

---

## Final panel — 13 constructs (+3 optional Tier 4)

| # | Construct | Tier | Expectation | Basis |
|---|---|---|---|---|
| 1 | **wild-type parent** | control | full activity — the ceiling | reference |
| 2 | **E174A** | control | **at/near background** | Glu conserved in 98% of homologs; flavin face |
| 3 | **G167A** | control | **at/near background** | Gly conserved in **100%**; Rossmann motif |
| 3b | **H140A** | control | **at/near background, via stability** | flagged by ESM-2/DCA with no prior; 2.62 Å staple to Thr257, 16 Å from any ligand |
| 4 | **A354G** | consensus | possible gain, likely stability/expression | 95% of 8,071 homologs; designs 88%; crystals GGG |
| 5 | **I209L** | consensus | possible gain | 83%; designs 93%; crystals LLL |
| 6 | **G148A** | consensus | possible gain | 81%; designs 99% |
| 7 | **G333N** | consensus | possible gain — **tests the design filter** | 82%; designs *disagree* |
| 8 | **M224L** | consensus | possible gain | 80%; designs 88%; crystals LLL |
| 9 | **T19A** | consensus | possible gain | 71%; designs 86% |
| 10 | **S108A** | catalytic | activity change either direction | 65%; contacts ligand; designs 97% |
| 11 | **D357V** | catalytic | activity change either direction | 57%; parent residue in 0.5% of family |
| 12 | **V356M** | catalytic | activity change either direction | 62%; contacts ligand |

Optional Tier 4 negatives: **E242A, V185A, T94A** — expect all three to be
indistinguishable from wild-type. (`H140A` was in this slot until 2026-09-16;
see Tier 4 above for why it was removed.)

### Cross-method scoring — added 2026-09-16

Every mutation above was re-scored by two methods independent of the MSA
consensus statistic that selected them, neither of which needs a predicted
structure, so none of D1–D6 applies:

| Method | What it sees | Blind to |
|---|---|---|
| consensus frequency | site-wise evolutionary preference | sequence context |
| **ESM-2 3B** zero-shot | whole-sequence context; externally benchmarked | explicit structure |
| **mean-field DCA** | pairwise couplings, scored in the parent's own background | folding thermodynamics |

Verdicts below are **sign-stable across regularisation** (shrinkage 0.5–10).
Five mutations flip sign with that setting and their DCA column is reported as
*abstains* rather than as evidence — a score that depends on a tuning parameter
is not a result.

| Verdict | Mutations |
|---|---|
| **All three methods favour** | **A354G, D357V, V356M, G333N** |
| Consensus + ESM-2 favour; DCA abstains | I209L, G148A, M224L |
| Consensus vs ESM-2 conflict | T19A, S108A |
| Both methods oppose — as intended | E174A ✓, G167A ✓, H140A (stability) |
| Reassigned | H140A moved from Tier 4 to Tier 3; E242A took the Tier 4 slot |

Two results matter most:

* **G167A is scored the most deleterious mutation in the panel by both methods**
  (ESM-2 −11.15, DCA −10.95). The structural readout put it at −0.01 Å, i.e.
  invisible. The blind spot that invalidated Tiers 6–7 is covered by these.
* **`G333N` is corroborated.** It was included on MSA evidence alone, against
  the designs. Two further independent methods now favour it.

Neither method predicts activity. Both report evolutionary plausibility, and
both are far better at detecting damage than improvement. Read the top four as
*safe to try*, not as *will be faster*.

Code: `variant_scoring/` — `esm2_zero_shot.py`, `dca_epistasis.py`,
`merge_scores.py`, `pick_negative_control.py`. Combined table:
`variant_scoring/combined_scores.csv`.

### How to read the panel

```
Tier 3 controls (E174A, G167A, H140A)  ->  background floor   expect: dead
Tier 4 controls (E242A, V185A, T94A)  ->  procedural noise   expect: = wild-type
                        |
        the window between them is the dynamic range
                        |
Tier 1 + Tier 2  ->  interpreted only inside that window
```

Without the control tiers a result of "1.3x wild-type" is uninterpretable. With
them you know whether 1.3x clears the noise, and where the floor sits.

### Expectations, stated honestly

| Outcome | What it means |
|---|---|
| E174A and G167A dead, Tier 4 ≈ WT | assay is working; proceed to interpret Tier 1/2 |
| E174A dead, **G167A active** | unexpected — re-sequence the construct before anything else |
| E174A ≈ G167A ≈ WT | assay dominated by background (host `ndh`/`nuo`?); **no other result is interpretable** |
| Tier 4 shifts from WT | mutagenesis or expression is introducing an artifact; Tier 1/2 changes may be procedural |
| Tier 1 up, normalised activity flat | expression/stability gain, not catalysis — the expected mode for consensus mutations |
| Tier 2 changes with normal expression | genuine catalytic effect |
| G333N behaves like the other Tier 1 | design agreement added little; MSA support alone suffices |
| G333N behaves differently | quantifies what the 656 designs contribute beyond sequence statistics |

**Most likely overall outcome:** the two dead controls behave, the three Tier 4
negatives behave, and Tier 1 produces small changes that are mostly expression-
driven. That is still a successful experiment — it calibrates every computational
signal in this project against real measurement for the first time, which is the
prerequisite for ranking the 656 designs.

**Least likely:** a large activity gain. Nothing in this analysis predicts one,
and no computational method here proved able to rank candidates.
