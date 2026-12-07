# gBlock Orders — NDH-2 (L. plantarum parent, 636 aa)

Living log of gBlock designs, orders and results. Update the **Order log** and
**Results** sections as things happen; add a new "Block N" section per design.

Parent gene: 1,911 nt (636 aa + stop). Verified 2026-11-17: translates exactly to
`parent_info/parent_enzyme.fasta` (no mismatches).
Numbering below: aa positions as in the parent protein; nt = (aa-1)*3+1 .. aa*3.

---

## Strategy

1. **Round 1:** one consensus block vs wild type (this file, Block 1).
2. **Round 2 (depends on result):** deconvolve by halving — order blocks carrying
   half of the substitutions each, keep the rest parent. Repeat on the winner.
   If many constructs per round become possible: random subsets + linear
   regression on 0/1 substitution vectors, then propose the next round.
3. Always build the wild-type control from the same Gibson assembly, not the
   original plasmid.
4. Assay must be normalized to enzyme abundance (tag / western); consensus
   mutations often act through stability, not turnover.
5. Decide the success threshold **before** assaying (e.g. >=1.2x WT activity per
   enzyme).

### Why this window and these substitutions

- Only MSA conservation (11,046 natural homologs) passed its negative control.
  Docking, DFT and Boltz confidence all failed (`WHICH_FILES_ARE_VALID.md`).
- "Design agreement" (656 GenSLM designs) is **not** independent evidence — the
  model was trained on the same homologs. Not used as a selection rule.
- aa 200-361 has the highest count of strong MSA-vs-parent differences (25 per
  160-aa window) and contains the A354G cluster (strongest single signal: 95%
  consensus, parent residue ~1%).
- Selection rule: consensus residue >=60% of family, parent residue <=~15%,
  not an FAD/NADH contact, alignment gaps not extreme.
- Frozen at parent residue: G167/E174 (outside window), the 29 conserved
  catalytic positions, and the FAD/NADH contacts (205, 210, 235-237, 261, 267,
  269, 301, 318-321 fall inside the window and are left unchanged).
- Not included (parent residue already common): M290L (parent 24%), I298V (28%).
- Dropped for poor alignment coverage: Q340G (37% gaps).
- Weakest of the nine if you want fewer: Q216L (60%), K250G (69%).

---

## Block 1 — consensus block (aa 200-361)

**Status:** ORDERED (per user, 2026-12-02; vendor / order # / date to be filled in below). Primers designed by user.
**Region:** aa 200-361 = parent nt 598-1083. **Length:** 486 nt. **GC:** 47.1%.
No homopolymer runs >=6; 50-nt window GC range 32-60%.
**Arms (unmutated parent sequence):** 27 nt at 5' (first change at block nt 28),
22 nt at 3' (last change at block nt 464 of 486). Minimum for Gibson; room to
extend 3' by ~4 codons (to aa 365) if longer overlaps are wanted (498 nt).
**Nucleotide changes:** 11 nt for 9 amino-acid substitutions. New codons were
chosen as the fewest-nt-change from the parent codon.

| Substitution | Family consensus | Parent freq | Parent codon | New codon | Nt changed |
|---|---|---|---|---|---|
| I209L | 83% | 5% | ATT | CTT | 1 |
| Q216L | 60% | 4% | CAA | CTA | 1 |
| M224L | 80% | 13% | ATG | CTG | 1 |
| K250G | 69% | 5% | AAG | GGG | 2 |
| A286V | 66% | 10% | GCC | GTC | 1 |
| E325Q | 63% | 3% | GAA | CAA | 1 |
| V331A | 80% | 7% | GTC | GCC | 1 |
| G333N | 82% | 1% | GGT | AAT | 2 |
| A354G | 95% | 1% | GCA | GGA | 1 |

### Sequence to order (5'->3', 486 nt)

```
CAATTGGTCGAAGCAGCGCCGACTATTCTTAACATGCTCAACCGGACGCTAGCCGGTAAGGCCGCTAAGTACCTGGAAAAACATGGTGTCAAAATCATGACGAACTCCATGATTACCGAAGTCTGTGAAGACCATGTTAACTTAAAAGGCGGGGATCCAATTCCAACCTACACGTTAATCTGGACAGCCGGTGTTCGTGCTAATAGTATCGTTAAAAAGTTCGGCATTGAAACTAACCCCCGCGGTGGTCGCTTGATGGTCAATGAATTCATGCAAGCTAAGGATTGTAACAATATCTTCTTAGCCGGTGATTCAACCAGCTACCAAGAACCTGACCAACCACGGCCAGTCCCACAAATCGTTCAAGGGGCTGAACAAACCGCAGCTAAGGCCGCCGAAAATATTATTAAGAACGTTGACCAGACTGACGTTACGATCAAGCCATTTAAGGGCGCTTATCAAGGATCCGTCGACTCAATTGGTTCC
```

### Parent sequence, same region (for comparison, 486 nt)

```
CAATTGGTCGAAGCAGCGCCGACTATTATTAACATGCTCAACCGGACGCAAGCCGGTAAGGCCGCTAAGTACATGGAAAAACATGGTGTCAAAATCATGACGAACTCCATGATTACCGAAGTCTGTGAAGACCATGTTAACTTAAAAGGCAAGGATCCAATTCCAACCTACACGTTAATCTGGACAGCCGGTGTTCGTGCTAATAGTATCGTTAAAAAGTTCGGCATTGAAACTAACCCCCGCGGTGGTCGCTTGATGGCCAATGAATTCATGCAAGCTAAGGATTGTAACAATATCTTCTTAGCCGGTGATTCAACCAGCTACCAAGAACCTGACCAACCACGGCCAGTCCCACAAATCGTTCAAGGGGCTGAAGAAACCGCAGCTAAGGCCGTCGAAGGTATTATTAAGAACGTTGACCAGACTGACGTTACGATCAAGCCATTTAAGGGCGCTTATCAAGCATCCGTCGACTCAATTGGTTCC
```

(Also saved as `gblock_analysis/sequences/ndh2_consensus_block1.fasta` in this folder.)

### Pre-order checklist

- [ ] Vendor synthesis-feasibility screen (not yet run)
- [x] Vector / Gibson primers designed by user (primer sequences not recorded here)
- [ ] Internal EcoRI (GAATTC) and BamHI (GGATCC) sites exist in this region
      (also in parent) — only matters for cloning/diagnostic digests. The
      BamHI site survives K250G (AAG GAT CC -> GGG GAT CC still contains GGATCC).
      K250G does create a GGGG run (minor).
- [x] Block ordered (confirm whether 3' arm was extended; round-2 blocks assume NOT)
- [ ] Verification sequencing primers (whole insert, not only junctions)
- [ ] Build WT control from the same assembly

## Gibson primers (backbone inverse PCR) — added 2026-12-02

User-designed pair (no tails; each anneals fully to the parent plasmid):

| Primer | Sequence (5'->3') | Binds gene nt | Tm (NN, ~) |
|---|---|---|---|
| Reverse | `CTTCGACCAATTGGAGC` | 594-610 | 52 C |
| Forward | `TCAATTGGTTCCAAATATGCC` | 1072-1092 | 53 C |

Backbone product keeps gene nt 1-610 and 1072-end, so the gap is nt 611-1071.
Overlap with every block (598-1083): **13 nt at the 5' end, 12 nt at the 3' end**.
The primer-covered sequences are unmutated parent in Block 1 and R2_A-D and in the
WT control, so the same primers/backbone work for all of them. Overlaps of 12-13 nt
are below the usual Gibson minimum (~15-20 nt), so efficiency may be low.

Fallback pair if assembly gives few colonies (overlaps use the full unmutated arms:
27 nt 5', 21 nt 3'; neither primer covers a substituted base):

| Primer | Sequence (5'->3') | Binds gene nt | Tm (NN, ~) | Overlap with block |
|---|---|---|---|---|
| Reverse | `AATAGTCGGCGCTGCTTCGAC` | 604-624 | 61.5 C | 27 nt (598-624) |
| Forward | `TCCGTCGACTCAATTGGTTCCAAATATG` | 1063-1090 | 60.7 C | 21 nt (1063-1083) |

## Site-directed mutagenesis primers: A354G (added 2026-12-02)

Change: GCA (nt 1060-1062) -> GGA, i.e. C1061G. Designed for back-to-back,
non-overlapping primers (NEB Q5 SDM style); forward 5' end sits on codon 354 with the
mismatch at its 2nd base; reverse ends at nt 1059. Tm = nearest-neighbour estimate of
the perfectly-matching portion only (Biopython, 500 nM, 50 mM Na+); verify with your
kit's calculator (NEBaseChanger). Not tested on a real reaction.

| Primer | Sequence (5'->3') | Length | Tm (approx.) |
|---|---|---|---|
| A354G_F | `GGATCCGTCGACTCAATTGGTTCCAA` | 26 | 61 C |
| A354G_R | `TTGATAAGCGCCCTTAAATGGCTTGA` | 26 | 61.5 C |

Diagnostic digest: the mutation creates a BamHI site (GCATCC -> GGATCC) at nt 1060.
The parent gene has one BamHI site (nt 750); the mutant has two (750 and 1060, 310 bp
apart). Check the vector for other BamHI sites before relying on the pattern. Still
sequence the whole gene (not just the mutated codon).

---

## Order log

| Date | Block | Vendor | Order # | Status | Notes |
|---|---|---|---|---|---|
| 2026-11-17 | Block 1 | — | — | designed | |
| (date?) | Block 1 | (vendor?) | (order #?) | **ordered** | per user; confirm sequence ordered = README sequence (3' arm not extended?) |
| (pending) | R2_A, R2_B, R2_C, R2_D | | | designed 2026-12-02 | see Round 2 section |

## Results

| Construct | Expression (abundance) | Activity | Activity per enzyme | EET readout | Notes |
|---|---|---|---|---|---|
| WT parent | | | | | |
| Block 1 | | | | | |

Success threshold (set before assaying): _TBD_

## Round 2 plan — blocks designed 2026-12-02 (ordering ahead of Block 1 results)

All four round-2 blocks use the **identical 486 nt span and ends as Block 1**
(aa 200-361; 5' 27 nt and 3' 22 nt unmutated parent), so the same Gibson primers
and vector fragment work for every block. They differ only in which of the 9
substitutions are present (codons identical to Block 1 where present; everything
else parent). Checked: length 486, ends match, only the intended codons differ,
no homopolymers >=6. (A GGGG run exists in the parent too.)

| Block | Substitutions | Nt changed | GC | Purpose |
|---|---|---|---|---|
| Block 1 (ordered) | all 9 | 11 | 47.1% | the consensus block |
| **R2_A** | I209L, Q216L, M224L, K250G | 5 | 47.5% | half A of the halving split |
| **R2_B** | A286V, E325Q, V331A, G333N, A354G | 6 | 46.3% | half B |
| **R2_C** | A354G only | 1 | 46.7% | strongest family signal; real local backbone change (~1.5 A CA shift) two residues before catalytic V356/D357 |
| **R2_D** | I209L only | 1 | 46.9% | closest of the 9 sites to the cofactors (5.7 A) |
| **R2_E** | N210P, S235T, I269L, A301V | 5 | 47.1% | NADH/FAD-contact residues (frozen in Block 1); activity-side test. Added 2026-12-02 |

Sequences: `gblock_analysis/sequences/ndh2_round2_blocks.fasta` (FASTA with all four) and below.

**How the results combine (all vs WT, built the same way):**
- Block 1 vs WT: does the stack help at all?
- A vs B: which half carries the effect (if A+B ~ Block 1, roughly additive).
- C and D: isolate the two most mechanistically interesting single sites.
  B vs C also bounds the other four substitutions in B (286/325/331/333).
- Interpretation caveats: non-additivity can hide effects (a pair that only works
  together will be lost in halves); n is small; expression must be normalized.
- Next after results: split the winning half again, or add the Q216L/K250G
  (weakest evidence) drop-one variants.

**R2_A (I209L, Q216L, M224L, K250G):**
```
CAATTGGTCGAAGCAGCGCCGACTATTCTTAACATGCTCAACCGGACGCTAGCCGGTAAGGCCGCTAAGTACCTGGAAAAACATGGTGTCAAAATCATGACGAACTCCATGATTACCGAAGTCTGTGAAGACCATGTTAACTTAAAAGGCGGGGATCCAATTCCAACCTACACGTTAATCTGGACAGCCGGTGTTCGTGCTAATAGTATCGTTAAAAAGTTCGGCATTGAAACTAACCCCCGCGGTGGTCGCTTGATGGCCAATGAATTCATGCAAGCTAAGGATTGTAACAATATCTTCTTAGCCGGTGATTCAACCAGCTACCAAGAACCTGACCAACCACGGCCAGTCCCACAAATCGTTCAAGGGGCTGAAGAAACCGCAGCTAAGGCCGTCGAAGGTATTATTAAGAACGTTGACCAGACTGACGTTACGATCAAGCCATTTAAGGGCGCTTATCAAGCATCCGTCGACTCAATTGGTTCC
```
**R2_B (A286V, E325Q, V331A, G333N, A354G):**
```
CAATTGGTCGAAGCAGCGCCGACTATTATTAACATGCTCAACCGGACGCAAGCCGGTAAGGCCGCTAAGTACATGGAAAAACATGGTGTCAAAATCATGACGAACTCCATGATTACCGAAGTCTGTGAAGACCATGTTAACTTAAAAGGCAAGGATCCAATTCCAACCTACACGTTAATCTGGACAGCCGGTGTTCGTGCTAATAGTATCGTTAAAAAGTTCGGCATTGAAACTAACCCCCGCGGTGGTCGCTTGATGGTCAATGAATTCATGCAAGCTAAGGATTGTAACAATATCTTCTTAGCCGGTGATTCAACCAGCTACCAAGAACCTGACCAACCACGGCCAGTCCCACAAATCGTTCAAGGGGCTGAACAAACCGCAGCTAAGGCCGCCGAAAATATTATTAAGAACGTTGACCAGACTGACGTTACGATCAAGCCATTTAAGGGCGCTTATCAAGGATCCGTCGACTCAATTGGTTCC
```
**R2_C (A354G only):**
```
CAATTGGTCGAAGCAGCGCCGACTATTATTAACATGCTCAACCGGACGCAAGCCGGTAAGGCCGCTAAGTACATGGAAAAACATGGTGTCAAAATCATGACGAACTCCATGATTACCGAAGTCTGTGAAGACCATGTTAACTTAAAAGGCAAGGATCCAATTCCAACCTACACGTTAATCTGGACAGCCGGTGTTCGTGCTAATAGTATCGTTAAAAAGTTCGGCATTGAAACTAACCCCCGCGGTGGTCGCTTGATGGCCAATGAATTCATGCAAGCTAAGGATTGTAACAATATCTTCTTAGCCGGTGATTCAACCAGCTACCAAGAACCTGACCAACCACGGCCAGTCCCACAAATCGTTCAAGGGGCTGAAGAAACCGCAGCTAAGGCCGTCGAAGGTATTATTAAGAACGTTGACCAGACTGACGTTACGATCAAGCCATTTAAGGGCGCTTATCAAGGATCCGTCGACTCAATTGGTTCC
```
**R2_D (I209L only):**
```
CAATTGGTCGAAGCAGCGCCGACTATTCTTAACATGCTCAACCGGACGCAAGCCGGTAAGGCCGCTAAGTACATGGAAAAACATGGTGTCAAAATCATGACGAACTCCATGATTACCGAAGTCTGTGAAGACCATGTTAACTTAAAAGGCAAGGATCCAATTCCAACCTACACGTTAATCTGGACAGCCGGTGTTCGTGCTAATAGTATCGTTAAAAAGTTCGGCATTGAAACTAACCCCCGCGGTGGTCGCTTGATGGCCAATGAATTCATGCAAGCTAAGGATTGTAACAATATCTTCTTAGCCGGTGATTCAACCAGCTACCAAGAACCTGACCAACCACGGCCAGTCCCACAAATCGTTCAAGGGGCTGAAGAAACCGCAGCTAAGGCCGTCGAAGGTATTATTAAGAACGTTGACCAGACTGACGTTACGATCAAGCCATTTAAGGGCGCTTATCAAGCATCCGTCGACTCAATTGGTTCC
```

**R2_E (N210P, S235T, I269L, A301V) — NADH/FAD-contact block (decided to pursue 2026-12-02):**
Same 486 nt span and ends as Block 1 (first change at block nt 31 = gene nt 628, last at
nt 305; ends are unmutated parent). Codons: N210P AAC->CCC (2 nt), S235T TCC->ACC,
I269L ATC->CTC, A301V GCC->GTC (1 nt each). No new restriction sites, no homopolymers.
Evidence is weaker than Block 1 (family consensus 31-53%; N210P and S235T have all
three crystal enzymes carrying the family residue; I269L/A301V weaker). Contact
positions are higher-risk (N210P is a proline). Note: these are NADH side (210, 235:
3.5-4.5 A from NADH) and FAD side (269, 301: 4-4.5 A from FAD), NOT the quinone
pocket (aa 320-322, 353-355, 381-390 per Porokhin et al. 2024 bioRxiv).
```
CAATTGGTCGAAGCAGCGCCGACTATTATTCCCATGCTCAACCGGACGCAAGCCGGTAAGGCCGCTAAGTACATGGAAAAACATGGTGTCAAAATCATGACGAACACCATGATTACCGAAGTCTGTGAAGACCATGTTAACTTAAAAGGCAAGGATCCAATTCCAACCTACACGTTAATCTGGACAGCCGGTGTTCGTGCTAATAGTCTCGTTAAAAAGTTCGGCATTGAAACTAACCCCCGCGGTGGTCGCTTGATGGCCAATGAATTCATGCAAGCTAAGGATTGTAACAATATCTTCTTAGTCGGTGATTCAACCAGCTACCAAGAACCTGACCAACCACGGCCAGTCCCACAAATCGTTCAAGGGGCTGAAGAAACCGCAGCTAAGGCCGTCGAAGGTATTATTAAGAACGTTGACCAGACTGACGTTACGATCAAGCCATTTAAGGGCGCTTATCAAGCATCCGTCGACTCAATTGGTTCC
```

**R2_C (A354G) will be made by site-directed mutagenesis instead of a gBlock** (see below).
R2_D (I209L), R2_A and R2_B: not decided/ordered.

Round-2 structures not yet folded (not run); the Block 1 fold gave no sign of
misfolding, and these are subsets of the same substitutions.

---

## Structure comparison: Block 1 vs wild type (run 2026-11-18)

Files: `gblock_analysis/` (`inputs/`, `scripts/compare.py`, `results/`, full printout in
`results/compare_output.txt`). Construct = catalytic domain aa 1-422 (as in
`boltz_mutants/`), parent vs parent + the 9 substitutions (block translation
cross-checked against the mutant protein).

**Methods:** (1) Boltz 2.2.1 co-fold with FAD + NADH, seeds 11/22/33 per construct
(same protocol as the earlier mutation panel); (2) ESMFold v1 apo. Because the
seed-to-seed spread of the *wild type* is the noise floor, a Block 1 effect only
counts if it exceeds WT-vs-WT.

| Metric (Boltz, mean of 3 seeds) | WT | Block 1 | Delta | Noise floor / verdict |
|---|---|---|---|---|
| ligand_iptm | 0.957 +/- 0.003 | 0.957 +/- 0.003 | -0.001 | within noise |
| complex pLDDT | 0.918 | 0.921 | +0.003 | within noise |
| NADH C4 -> FAD N5 (A) | 3.09 +/- 0.03 | 3.11 +/- 0.04 | +0.02 | within noise (crystal 3.18) |
| CA RMSD, whole domain (A) | WT-vs-WT 0.49 | WT-vs-B1 0.45 | | within noise |
| CA RMSD, aa 200-361 (A) | 0.50 | 0.48 | | within noise |
| CA RMSD, ligand pocket (A) | 0.41 | 0.40 | | within noise |
| FAD / NADH shift after protein fit (A) | 0.41 / 0.67 | 0.34 / 0.71 | | within noise |

ESMFold v1 (apo): CA RMSD WT vs Block 1 = 0.55 A (median per-residue 0.23 A);
mean pLDDT 94.5 vs 94.4; pLDDT in aa 200-361 97.1 vs 96.5.

**Per-site:** 8 of the 9 substituted sites move 0.2-0.8 A, the same as the noise
floor. pLDDT at the sites is unchanged (changes <= 3.1, largest at K250G
94.0 -> 90.9 and G333N 97.0 -> 95.3 in Boltz).
**One exception: A354G.** Its C-alpha shifts **1.5 A** in both Boltz (noise floor
0.26 A) and ESMFold (1.46 A) - a small local backbone change, consistent with
Ala -> Gly at a position where 95% of the family has Gly. It does not propagate:
the pocket and NADH geometry are unchanged.

**Viewing the structures:** `gblock_analysis/results/overlay/` has
`boltz_wt_vs_block1_seed11.pdb` and `esmfold_wt_vs_block1.pdb` (WT = chains A/B/C,
block 1 superposed = chains D/E/F; B/C and E/F are FAD/NADH), `open_in_pymol.pml`
(grey = WT, orange = block 1, the 9 sites as sticks, A354 red vs yellow) and
`difference_plot.png` (per-residue displacement). Regenerate with
`scripts/visualize.py`. The raw predictions are in `results/boltz_seed*/` and
`results/esmfold/`.

### What this does and does not mean

- **Supported:** the 9 substitutions together do not break the fold, do not
  disturb the FAD/NADH catalytic geometry, and do not lower confidence. Block 1
  is unlikely to be lethal on structural grounds, and the block is safe to order
  as designed.
- **Not supported:** that Block 1 improves activity or EET. This readout has low
  sensitivity (`WHICH_FILES_ARE_VALID.md` 11.4): in the earlier panel 4 of 5
  known-lethal mutations, including G167A in the Rossmann motif, also showed no
  change, and neutral surface swaps moved ligand_iptm as much as lethal ones. "No
  difference" here is expected for nearly any substitution set and carries little
  information about function.
- Only the aa 1-422 catalytic domain was folded (no membrane linker, no quinone).
  Quinone/DHNA binding cannot be assessed (all four methods failed the negative
  control).
- Seeds: n = 3 per construct; ESMFold is deterministic so has no noise estimate.
- Practical upshot: this removes one failure mode (gross misfolding) but does not
  change the expected value of the experiment. The wet-lab result is the test.

## Related files

- `EXPERIMENTAL_PANEL.md` — single-site panel and assay design
- `WHICH_FILES_ARE_VALID.md` — which results are trustworthy
- `filter_outputs/pipeline_results/msa_consensus_sites.csv` — per-position consensus
- `filter_outputs/pipeline_results/design_convergence.csv` — design agreement
- `parent_info/parent_enzyme.fasta` — parent protein

## Side findings (2026-12-03): paper comparison and quinone calibration
- Porokhin, Brown & Hassoun 2024 (bioRxiv): computational only (AlphaFold model, Vina, Schrodinger MM/GBSA), no negative control,
  no experiments, no code. Pocket ranges mutated: 320-322, 353-355, 381-390. Only A354 overlaps our Block 1 / R2 set -> A354G (R2_C, by SDM) is the shared test.
- Quinone-bound NDH-2 structures DO exist (yeast Ndi1 4G73, 4G74); our earlier note saying otherwise was corrected in WHICH_FILES_ARE_VALID.md.
- Calibration on 4G73 (quinone_calibration_4G73/README.md): Vina fails to re-dock the crystal quinone; Boltz co-folding reproduces it (memorisation caveat).
  Boltz places a quinone in L. plantarum at the same pocket (contacts 353-354, 386, 320-321, 382-390). Use for pocket location only, not for ranking variants.
- Decision: no computational ranking of variants; wet-lab assay is the readout.
