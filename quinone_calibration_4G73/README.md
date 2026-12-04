# 4G73 quinone calibration (positive control for quinone placement)

Question: can our quinone methods reproduce a *known* quinone pose? Our earlier DHNA tests had
no positive control because we believed no quinone-bound NDH-2 structure existed. 4G73 (yeast
Ndi1 + FAD + NADH + ubiquinone-5, 2.52 A) is one.

Reference pose: chain A UQ5 604 (3.3 A from the flavin ring, 126 protein contacts). The other
UQ5 copies (601, 602) are 16-26 A away, on the membrane-facing surface. Chain B equivalent is 605.

Tests (submitted 2026-12-03):
- `scripts/vina_dock.py` - re-dock CoQ0 / CoQ2 into the crystal's own chain A (FAD only, and FAD+NADH),
  box on the flavin, exhaustiveness 32, 3 seeds. Metric: symmetry-aware RMSD of 14 head atoms.
- `scripts/run_boltz.sbatch` - co-fold yeast sequence + FAD + UQ5 (+/- NADH), 3 seeds x 5 samples.

Caveats to remember when reading results:
- Vina gets the crystal side chains: this is the BEST case. Failure here means failure everywhere.
- Boltz was almost certainly trained on 4G73 (2012 entry), so success is partly memorisation and
  says little about L. plantarum. Failure, though, would be very damaging.
- UQ5 is only partly modelled (24-28 of ~40 atoms); the isoprenoid tail is disordered.
- Yeast Ndi1 is ~26% identical to L. plantarum Ndh2 (per Porokhin et al.).

Results: see results/ (not yet analysed).

## Results (2026-12-03)

**Vina (re-docking into the crystal's own chain A, 12 runs):** fails.
- CoQ0 (head only): top-scored pose head RMSD 3.5 Å in every run; a near-native (<2 Å) pose existed in
  3/6 runs but ranked 8th-9th of 9, ~0.6 kcal/mol worse than the top pose.
- CoQ2 (head + 2 isoprenes): top pose 4.7-8.8 Å; never within 4 Å of the crystal pose.
- Receptor (FAD only vs FAD+NADH) and seed made no difference -> the scoring function, not search, is the problem.

**Boltz co-folding (30 models, 2 conditions x 3 seeds x 5 samples):** reproduces the crystal quinone.
- Every model places the UQ5 head within 0.8-1.6 Å (14 head atoms, by atom name) of one of the two crystal
  copies (A604 or B605; the dimer's two sites are ~47 Å apart, so each model matches one of them).
  30/30 under 2 Å. Quinone-to-flavin distance median 3.0-3.1 Å (crystal 3.3). Protein CA RMSD ~1.0 Å.
- Same with and without NADH. ligand iptm 0.83-0.94.
- CAVEAT: 4G73 (2012) is almost certainly in Boltz's training set, so this is partly recall. It shows
  Boltz CAN place a quinone there; it does not show it can on a protein it hasn't seen.

**Net:** Boltz co-folding passes a positive control (with a memorisation caveat); Vina does not, even given
the crystal side chains. This reverses the earlier "all four methods unassessable" picture for Vina.
Script: scripts/analyze_boltz.py; raw numbers: results/boltz_summary.json, results/vina/summary.json.

## L. plantarum Ndh2 (422 aa) co-folded with a quinone (2026-12-03)
Script: scripts/analyze_lp.py; 12 jobs (UQ5 / DHNA x +/-NADH x 3 seeds x 5 samples = 60 models); results/lp_summary.json.
Models superimposed on FAD, compared in the 4G73 frame ("same face" = same side of the flavin as the crystal quinone).

| ligand | NADH | quinone-flavin dist | same face as crystal | centroid vs crystal quinone | notes |
|---|---|---|---|---|---|
| UQ5  | yes | ~3.0 A | 15/15 | ~2.2 A | head RMSD ~4 A (orientation differs) |
| UQ5  | no  | ~3.1 A | 15/15 | ~1.8 A | head RMSD ~4 A |
| DHNA | yes | ~3.0 A | 14/15 | 14/15 within 4 A (median 2.9) | one outlier 40 A away |
| DHNA | no  | ~2.8 A | 0/15  | ~8.8 A | opposite flavin face; contacts 170-174, 211, 319 |

Quinone contacts (<4.5 A, >=80% of models): UQ5 -> 45, 47, 320, 321, 324, 353, 354, 356, 382, 383, 386, 387, 389, 390
(+368/369/374/378 without NADH). Overlaps the paper's regions (320-322, 353-355, 381-390); includes 354 and 386.
Caveats: Boltz always puts the ligand ~3 A from the flavin, so "near the flavin" is not evidence by itself; there is no
L. plantarum crystal pose, so agreement with yeast is a consistency check, not validation. DHNA placement depends on whether NADH is present.
