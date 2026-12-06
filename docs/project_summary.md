# HSV-2 Latency-Control Platform — Project Summary

*Compiled 2026-11-03. All claims traceable to db/hsv2.db and the dossier.*

## What was built

A computational research platform for designing **non-cutting epigenetic
locks** against HSV-2 reactivation, built around the EVO 2 genomic
foundation model. The platform answers five questions end-to-end:

1. **Where to lock** — 17 HSV genomes (14 HSV-2 isolates + 3 HSV-1
   outgroup), with 1,396 per-genome regulatory-region records (1,318 directly
   annotated from GenBank plus 78 mapped records), classified by reactivation
   stage (initiation / cascade / amplification / payload / excluded).

2. **Which loci are master switches** — every region scored on four
   orthogonal axes: min identity across 14 HSV-2 isolates (alignment),
   best identity vs HSV-1 (ancient/essential), fraction of 24-mers absent
   from hg38 (human dissimilarity), and EVO 2 ablation delta (promoter
   scrambling → downstream gene predictability) at two model scales
   (1b local, 7b cloud).

3. **What to build** — 24 candidate repressive elements (template-v1,
   target-derived recognition windows) with enforced geometry: spread
   boundary ≤ 2 kb, LAT preservation, cassette spec (hSyn promoter,
   miRNA de-targeting, KRAB effector, insulator-flanked).

4. **How it fails** — escape modeled as probability of *functional* escape
   per lock and scenario (SNV in one/both copies, gene conversion both
   directions, partial promoter), plus coverage-weighted delivery math
   showing partial coverage dominates escape risk.

5. **How to deliver it** — replication-defective HSV vector (self-addressing
   tropism to the reservoir neurons, NP2 phase I human safety precedent),
   with insulator-armored cassette to resist host silencing of the payload.

## Key findings

- **The three-lock architecture**: ICP0 promoter (initiation), ICP27
  promoter (cascade), ICP4+oriS repeat core (amplification). The repeat
  copies are 100% identical — one element binds both, and escape requires
  concurrent mutations in two functionally constrained copies.

- **Chromatin concordance**: the host's IFN-conditioned restrictive state
  preferentially adds H3K9me3 at ICP0 (+0.33) and ICP27 (+0.12,
  replicate-consistent) promoters; ATRX physically occupies ICP0 (+2.8
  log2 vs input, 3/3 replicates), ICP4, and oriS during early infection.
  The locks reinforce an existing defense, not a novel mechanism.

- **EVO 2 sees the IE layer**: all three lock promoters show positive
  ablation deltas at both model scales. US10 tops both leaderboards; the
  IE cluster is regulatory grammar the model has learned. Fine-grained
  ranking is scale-sensitive (RL1 at 1b, US1 at 7b), direction is robust.

- **Mutation constraint**: oriS is the tightest (16.6% of variants noticed
  by the model), ICP0 moderate (3.5%), ICP27 loosest (0.7%) — the latter
  relies on conservation (99.2%) rather than model-perceived constraint.

- **Escape math**: at 100% delivery coverage, cocktail escape ~7e-13; at
  90% coverage, ~1e-3; at 50%, ~0.13. **Delivery coverage, not lock
  perfection, is the dominant variable.**

## What is NOT claimed

- No wet-lab validation. This is a computational design study.
- No latent-HSV-2 chromatin data exists publicly — all chromatin claims are
  HSV-1-proxied (documented limitation).
- evo2_40b was attempted but not completed (cloud disk/dependency
  constraints); the two-scale story is complete without it.
- Neuronal toxicity remains a flat prior — no sequence-based predictor
  exists for 120 bp DNA.

## The one-sentence version

We identified where HSV-2's reactivation switch lives, built locks that
exploit its own genome structure (diploid repeats) and the host's existing
repression machinery (H3K9me3/ATRX), modeled how it escapes, and found a
delivery vector that uses the virus's own route against it — all in a
database, all reproducible, all open.
