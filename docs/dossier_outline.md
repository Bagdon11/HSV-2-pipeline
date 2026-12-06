# Dossier outline — the "no-lab" research package

The phase-5 report (`src/hsv2_pipeline/report.py`) renders `docs/dossier.md`
from the database using this structure.

## 0. Reactivation-stage model (binding on all design work)

Every region carries `target_class` + `lock_stage` in the database, and
`design.py` refuses to generate against anything not classed `lock`.
Locks and payloads are never mixed:

| Stage | Region class | Example loci | Intended effect |
|---|---|---|---|
| initiation | lock | ICP0 (RL2) promoters | Prevent/weaken reactivation initiation |
| cascade | lock | ICP27 (UL54) promoter | Delay/disorganize lytic gene expression |
| amplification | lock | ICP4 (RS1) promoters, oriS/oriL | Prevent productive genome replication |
| post-reactivation | payload | gB (UL27), gD (US6), pol (UL30), ... | Reduce infectious output — NOT a lock |
| excluded | — | LAT locus, ICP22 promoter | Never targeted (destabilizing / escape-prone) |

A three-lock architecture covers initiation + cascade + amplification.
Designs near the LAT locus must declare `spread_boundary_bp` (chromatin
spread boundary) and `preserves_lat` (LAT-expression preservation) at
insertion time; initiation-stage designs lacking them are rejected.

Advancement gate (tier 1 = primary, tier 2 = backup; backups are always
retained): high within-HSV-2 conservation (≥0.97 min), low human-genome
similarity (≥0.97), lock-classed reactivation relevance, and IFN-induced
H3K9me3 concordance ≥0.3 that is replicate-consistent with clean IgG
background. Current status: all eight lock loci are tier 2 — the single
available chromatin dataset (GSE306427, HSV-1/mouse) shows positive but
sub-gate signal at the ICP0 and ICP27 promoters. Mechanism framing is
**IFN mimicry, not IFN activation** (see risk_assessment.md).

Escape is scored as **probability of functional escape** per lock and
scenario (`escape_simulations` table: snv_one_copy, snv_both_copies,
gene_conversion_restore, gene_conversion_spread, partial_promoter) —
not as raw conservation. Parametric v1 until EVO 2 mutation-sensitivity
scans inform the rates.

## 1. Ranked target map of HSV-2 latency-control regions

- All promoters, enhancers, origin-proximal and LAT-associated regions.
- Columns: EVO 2 lytic-effect score, within-HSV-2 conservation,
  HSV-1↔HSV-2 conservation, distance from nearest human motif.
- Ranking rule: high HSV-2 conservation + reactivation requirement +
  maximal human dissimilarity.

## 2. Candidate non-cutting epigenetic-lock designs

- DNA-recognition modules / repressive regulatory elements from EVO 2
  generation.
- Explicitly **non-cutting**: repression via chromatin state, no nuclease
  activity, no cleavage of viral or human DNA.
- **Multi-lock architecture** (see [multi_lock_strategy.md](multi_lock_strategy.md)):
  ICP27 promoter + oriS/ICP4 repeat core + ICP0 promoters. No single lock is
  relied on; repeat-copy identity lets one element bind multiple nodes.
- **Payload cassette spec** (see [cassette_design.md](cassette_design.md)):
  compact, neuron-restricted (hSyn promoter), self-limiting (feedback miRNA
  site + PEST degron), miRNA de-targeted off non-neuronal cells
  (miR-142-3p/122/1), short-range KRAB effector tethered to the target
  window, insulator-flanked, no enhancer near the LAT boundary. Enforced on
  every design row (`cassette_spec`).

## 3. Off-target predictions against the human genome

- Per-design scores against hg38; both sequence-similarity and
  EVO 2-likelihood-based screens.

## 4. Falsifiable experimental plan (for a future collaborator)

Each top design gets:

1. **Claim** — the specific, falsifiable prediction (e.g. "delivery of lock X
   to latently infected neurons reduces reactivation frequency by ≥ Y%").
2. **Assay** — the minimal in-vitro experiment that could disprove it
   (e.g. reactivation assay in an established latency cell model).
3. **Readout** — quantitative endpoint and threshold for falsification.
4. **Controls** — scrambled-recognition-module control; uninfected-cell
   toxicity control.
5. **Decision rule** — what result kills the design.

## 4b. Delivery path

See [delivery.md](delivery.md): lead concept is a replication-defective HSV
vector (self-addressing tropism to the reservoir neurons, phase I human
safety precedent NP2, high cargo capacity). Key design constraint surfaced:
payload must carry insulators to resist the same host epigenetic silencing
the locks exploit (PMID 40022446). Tetanus-fragment routing was evaluated
and dropped.

## 5. Risk assessment

See [risk_assessment.md](risk_assessment.md): why this is a repression
design targeting an existing latent virus, not an infectious-agent design.
