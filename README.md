# HSV-2 Latency-Control Platform

*Open by design — see [LICENSE](LICENSE): this work is published so it
cannot be enclosed. Anyone may build on it; derivatives must stay open.*

A computational research platform for designing **non-cutting epigenetic
locks** against HSV-2 reactivation, built around the EVO 2 genomic
foundation model. All state lives in `db/hsv2.db`; all outputs are
reproducible from the `runs` provenance table.

## Start here

- [Visual summary (PDF)](docs/HSV-2_visual_summary.pdf) - quick, visual
  overview of the project
- [Project summary](docs/project_summary.md) - key findings and limitations
- [Target and promoter figures (PDF)](docs/HSV-2_target_promoters_figure.pdf)
- [Delivery memo](docs/delivery.md) - replication-defective HSV delivery concept

## Phase 1 dataset (current)

17 complete genomes, all fetched from NCBI with GenBank records retained for
Phase 2 feature coordinates:

| Group | Accessions | Labels |
|---|---|---|
| HSV-2 lab strains | HG52 (NC_001798.2), G (OM370995.1), MS (MK855052.1) | 2 reactivation-competent, 1 unknown (attenuated) |
| HSV-2 clinical isolates | SD90e (KF781518.1), MN187895.1, KY922720–27 (4), MF564034–37 (4), PZ135825.1 | 11 wildtype |
| HSV-1 outgroup | 17 (NC_001806.2), Sc16 (MN159383.1), GFP-McKrae (PX763612.1) | 3 outgroup |

Labels are evidence-backed only — see the rules in
[config/accessions.yaml](config/accessions.yaml), and the `label_evidence` /
`literature_pmids` rows in `sequence_metadata`.

## Candidate designs (Phase 3, current)

`design.py --preset lock-a|lock-b|lock-c` generates candidates against the
three-lock architecture, with stage enforcement (payload/excluded targets
refused) and mandatory geometry for initiation-stage locks (spread boundary
+ LAT preservation). 24 `template-v1` candidates exist: real HG52-derived
120 bp recognition windows (50% overlapping slides over each target
context), honestly tagged — they are *not* model output. `--evo2` regenerates
with prompted EVO 2 generation once the GPU environment is up; template rows
keep their method tag so the two never mix.

| Preset | Target | Layer | Constraint notes |
|---|---|---|---|
| lock-a | ICP27 (UL54) promoter | cascade | 1.5 kb spread boundary |
| lock-b | oriS+ICP4 repeat core | amplification | one design covers both identical repeat copies |
| lock-c | ICP0 (RL2) promoters | initiation | 2 kb spread boundary (LAT is 5.3 kb away), preserves-lat mandatory |

## Design scoring + ranking (Phase 4, current)

`design_scoring.py` + `rank.py` score and rank all candidates on the five
dimensions. Method tags make real vs placeholder explicit:

| Dimension | Source today | Tag |
|---|---|---|
| human_offtarget | hg38 24-mer bloom screen of the design | hg38-k24-bloom (real) |
| hsv_repression | stage weight × min isolate 24-mer coverage of the design | proxy-v1 (real data) |
| escape_probability | escape_simulations baseline × conservation | escape-parametric-v1 |
| neuronal_toxicity | flat 0.1 prior (no predictor exists) | prior-v1 |
| manufacturability | length/GC/homopolymer heuristics | heuristic-v1 |

First ranking (template-v1 cohort): the top designs are ICP27-promoter
recognition windows with **zero human 24-mer hits** and ~0.75–0.87 worst-
isolate k-mer coverage. EVO 2 scoring (repression strength, toxicity,
generation quality) upgrades these when the GPU environment lands.

## Data exhaustion map (GEO sweep, 2026-11-02)

Eight query families swept (ATAC, CUT&RUN/Tag, Hi-C, human-neuron latency,
guinea-pig HSV-2, SETD8/H4K20, mouse TG latency, LAT regulation). Verdict:

- **Exhausted and registered:** 17 series in `evidence_datasets` covering
  latent/lytic/reactivation/chromatin contexts.
- **Provably absent from GEO:** HSV-2 latent-state chromatin data (any
  host), HSV-2 ganglia latency transcriptomics beyond GSE261599, and
  human-neuron HSV-2 models. The dataset this project most wants — H3K9me3/
  ATRX over latent HSV-2 in human neurons — does not exist publicly; every
  chromatin claim is therefore HSV-1-proxied by necessity, and the dossier
  says so.
- **Deliberately not ingested:** host-genome-only tracks (500 MB+ bigWigs),
  raw SRA reads, and expression-only series with no chromatin content —
  registered with relevance notes where they inform mechanism.
- Diminishing returns from here; revisit quarterly as new series appear.

## State-linked evidence datasets (`evidence_datasets`)

Public genomes can't be labelled `latent`/`lytic` — sequences come from
strains, not from biological states. That gap is filled instead by
**experiments** in which HSV was in a documented state, registered by
`state_datasets.py` (all accessions verified live against GEO before insert):

- **HSV-2 reactivation in vivo**: GSE18527, GSE172423 (human lesion biopsies)
- **HSV-2 latency model**: GSE261599 (guinea pig, the canonical HSV-2 latent model)
- **HSV-2 lytic**: GSE229390 (productive infection, human CD4 T cells)
- **HSV-1 chromatin / latency** (design inspiration): GSE299792 (FOX factors,
  lytic-latent balance), GSE302607 (SETD8/H4K20me1 restricting genome
  accessibility), GSE306427 (neuronal latency, H3K9me3), GSE326523,
  GSE95713

These give Phase 2 real latent-vs-reactivated ground truth to validate EVO 2
scores against, and Phase 5 its citations.

## Reactivation-stage model + escape simulation (Phase 2d)

Every region is classified `lock` / `payload` / `excluded` with a lock stage
(initiation: ICP0 · cascade: ICP27 · amplification: ICP4/oriS) — enforced by
`design.py`, which refuses payload/excluded targets and requires
`spread_boundary_bp` + `preserves_lat` for LAT-adjacent locks. Escape is
simulated as **probability of functional escape** (`escape.py`, five
scenarios including gene conversion both directions); current parametric-v1
estimates: ICP0 lock ~7e-5, ICP4/oriS ~6e-5, ICP27 ~1.7e-4 per reactivation
episode, cocktail (all layers must fail) ~7e-13.

**Empirical anchors (corrected):** two chromatin datasets now scored per
lock window (`chromatin.py`, methods `GSE306427-h3k9me3` /
`GSE293672-atrx-chip`):
- IFN-conditioned latency adds H3K9me3 at the **ICP0 (+0.33)** and
  **ICP27 (+0.12, replicate-consistent)** promoters; oriS is already marked
  in mock latency (no IFN induction).
- **ATRX physically occupies the ICP0 promoter (+2.8 log2 vs input, 3/3
  reps), ICP4 promoter (+1.7) and oriS (+1.4)** during early infection —
  the restriction machinery engages exactly locks B and C. ICP27 is not
  ATRX-occupied (SETDB1/HUSH route instead, cf. GSE263436).
No lock clears the full advancement gate yet; all eight are tier-2 backups
pending HSV-2/human-neuron chromatin data. Mechanism framing: IFN
*mimicry* (local H3K9me3/ATRX repression), not systemic IFN activation.
See [docs/multi_lock_strategy.md](docs/multi_lock_strategy.md).

## Regulatory regions (Phase 2a, current)

The database contains **1,396 per-genome regulatory-region records** across
the 17 genomes: 1,318 derived directly from GenBank annotations by
`regions.py`, plus 78 mapped records added in Phase 2b. These are records
across genomes, not 1,396 unique locus types. The current total by region type
is 1,303 promoters, 47 origin-proximal, 45 LAT-associated, and 1 enhancer.

The directly annotated set comprises 1,275 promoters (500 bp upstream
windows of annotated genes), 15 origin-proximal regions, 27 LAT-associated
regions, and 1 enhancer. The 78 mapped additions comprise 28 promoters, 32
origin-proximal regions, and 18 LAT-associated regions. Immediate-early
promoters (ICP0/ICP4/ICP27/ICP22/ICP47/ICP34.5) are named explicitly as
prime master-switch candidates.

Known gap — **closed by Phase 2b**: `conservation.py` maps every reference
locus onto every other genome by seeded local alignment (Biopython
`PairwiseAligner` + 16-mer genome index). Results:

- **1,258 locus mappings** recorded with identity + coverage
  (`locus_mappings` table).
- **78 region records propagated** — 28 promoters, 32 origin-proximal, and
  18 LAT-associated records, including oriL/oriS/LAT on clinical isolates
  (named `... [mapped from NC_001798.2]`). Annotated references are protected
  from duplicates by an overlap guard.
- **`conservation_hsv2`** (min + mean identity across isolates) and
  **`conservation_hsv1_hsv2`** (best cross-species identity) written to
  `region_scores` for every canonical locus.

## Human-motif screen (Phase 2c)

`human_screen.py` answers "how unlike the human genome is this region?" —
the safety metric, independent of viral conservation. hg38 is indexed as
canonical 24-mers in a 4 GiB Bloom filter (`data/reference/hg38/hg38_k24.bf`,
built once). Score = fraction of a region's 24-mers absent from the human
filter; false positives only ever make a region look *more* human-like
(conservative direction; false negatives are impossible by construction).
Detail JSON includes the longest exact shared k-mer run per region.

Headline biology (all four master-switch metrics now live): within-HSV-2
identity averages 99.3%; the ICP0 (RL2) promoter is the most conserved IE
promoter (99.4% min). **The ICP27 (UL54) promoter currently has the ideal
target profile: 99.2% min identity across HSV-2 isolates, 79% cross-species
(ancient/essential), and a human_motif_distance of 1.000 — zero shared
24-mers with the human genome.** The ICP22 (US1) promoter is the cautionary
opposite: 85.6% conservation (escape risk) and a human-similar stretch.
The four MF564 isolates propagated only 2/3 origins (one oriS copy sits
below the 70% propagation threshold in the repeat tract) — revisit if those
isolates matter for a final target.

## How we got here: five phases

### Phase 1 — Assemble the evidence base

- Collected 17 complete HSV genomes: 14 HSV-2 genomes and 3 HSV-1 outgroups, retaining GenBank annotations and evidence-backed strain labels.
- Registered public datasets for HSV latency, reactivation, lytic infection, and relevant HSV-1 chromatin studies; documented where the desired HSV-2 human-neuron chromatin data is unavailable.
- Established the database and ingestion workflow so source sequences, annotations, and evidence can be traced and reused.

### Phase 2 — Map and evaluate candidate control regions

- Curated and classified regulatory regions by role in reactivation, then mapped reference loci across isolates to fill annotation gaps and calculate viral conservation.
- Added an hg38 24-mer screen and EVO 2 scoring at local and cloud model scales to assess human-genome similarity and regulatory effects; all three lock promoters showed positive ablation at both scales.
- Integrated chromatin evidence and functional-escape simulations; the evidence supports a three-stage lock hypothesis, while all current lock loci remain tier-2 pending HSV-2/human-neuron data.

### Phase 3 — Create candidate locks

- Defined three complementary targets: ICP27 for the cascade, the oriS/ICP4 repeat core for amplification, and ICP0 for initiation.
- Generated 24 explicitly labelled `template-v1` candidates from HG52-derived recognition windows; these are transparent sequence-based templates, not EVO 2-generated designs.
- Enforced design safeguards, including refusing payload or excluded targets and requiring spread-boundary and LAT-preservation constraints for initiation-stage designs.


### Phase 4 — Score and rank candidates

- Scored designs for human off-target similarity, HSV repression, functional escape, neuronal toxicity, and manufacturability, with each method and proxy clearly tagged.
- Ranked the template candidates; leading ICP27-promoter windows had zero detected human 24-mer hits and approximately 0.75–0.87 worst-isolate k-mer coverage.
- Kept limitations visible in the ranking: neuronal toxicity is a flat prior, escape estimates are parametric, and EVO 2 design scoring can upgrade candidates when available.

### Phase 5 — Synthesize and report the findings

- Rendered the no-lab dossier from database-backed evidence, bringing the target map, candidate designs, off-target analysis, experimental plan, delivery path, and risks together.
- Recorded the central result: a multi-lock strategy is more robust than relying on one viral control point, and delivery coverage is the dominant modeled escape variable.
- Preserved reproducibility and reviewability through database provenance, explicit evidence limits, and a governance gate before any design is selected.

## Layout

```
config/           accessions, model settings
data/raw/         FASTA files (large; not committed)
data/reference/   curated annotations (region coordinates etc.)
data/processed/   intermediate artefacts
db/schema.sql     the single source of truth
docs/             dossier outline, risk assessment, rendered dossier
notebooks/        exploratory analysis
src/hsv2_pipeline/  the pipeline package
tests/            smoke tests
```

## Quick start

```powershell
pip install -r requirements.txt
python -m hsv2_pipeline.ingest                 # fetch HSV-1/HSV-2 references
python -m hsv2_pipeline.scoring --dry-run      # score regions (no GPU needed)
python -m hsv2_pipeline.design --target-region 1 --dry-run
python -m hsv2_pipeline.rank
python -m hsv2_pipeline.report
```

Run from the `src/` directory or install the package (`pip install -e src`
once a pyproject is added).

## EVO 2

Scoring and generation use [EVO 2](https://github.com/ArcInstitute/evo2).
The environment lives in **WSL2 Ubuntu** (`/opt/evo2-env`, Python 3.12 +
torch cu128 + evo2 0.6.0 + flash-attn built for sm_120) — see
[docs/evo2_setup.md](docs/evo2_setup.md); rebuild from scratch with
`scripts/setup_evo2_wsl.sh`, `scripts/install_cuda_toolkit.sh`,
`scripts/build_flash_attn.sh`. The local RTX 5070 (8 GB) runs
**evo2_1b_base**; final scoring with evo2_7b needs a 24 GB+ cloud GPU.

**Status: LIVE (2026-11-03).** evo2_1b_base runs on the local RTX 5070 in
WSL2; evo2_7b ran on cloud (RTX PRO 6000). Both scales are in
`region_scores` (methods `evo2_1b_base`, `evo2_7b`): per-region LL + promoter
ablation deltas. Two-scale agreement: all three lock promoters (ICP0, ICP4,
ICP27) show positive ablation at both scales; US10 and US1/ICP22 top both
leaderboards; fine-grained ranking is scale-sensitive (RL1 dominates at 1b,
US1 at 7b). The IE layer being regulatory grammar is scale-robust. evo2_40b
was attempted but the cloud instance's disk (131 GB) and transformer-engine
dependency chain couldn't support it — the two-scale story is complete
without it.

Mutation-sensitivity scan (5,229 variants, 1b): oriS constrained fraction
0.166, ICP0 promoter 0.035, ICP27 promoter 0.007 (metric
`evo2_mut_constraint`, method `evo2-mscan-v1`). Runtime:
`scripts/evo2_score_regions.py` / `evo2_mutation_scan.py` (WSL/cloud) →
`data/processed/*.jsonl` → `python -m hsv2_pipeline.evo2_ingest` /
`mscan_ingest` (Windows).
Every module accepts `--dry-run` for a deterministic, labelled stand-in
(`evo2-dryrun` in the `method` column) that is never silently promoted to a
real result.

Windows-side environment check: `cd src; python -m hsv2_pipeline.evo2_client`.

## Governance

The risk assessment in [docs/risk_assessment.md](docs/risk_assessment.md)
is a hard gate: no design moves from `ranked` to `selected` without
re-review. This is a repression/therapy-oriented project — see that
document for why it is not an infectious-agent design.
