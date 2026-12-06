# Multi-lock design strategy

Rationale: a single-point lock can be circumvented. An HSV-1 study replacing
the ICP27 promoter/enhancer with the VP16 promoter delayed immediate-early
ICP27 expression but did not abolish in-vitro replication fitness — so ICP27
is a lock *component*, not a lock. The design below layers three
complementary locks over the nodes that gate the entire lytic cascade.

Scores are from the platform (HG52 reference; cons = min identity across 14
HSV-2 genomes; hdist = fraction of 24-mers absent from hg38; xspec = best
identity vs HSV-1, a proxy for essentiality/constraint).

## Lock A — ICP27 (UL54) promoter

- HG52 114,123–114,623 · cons 0.992 · hdist **1.000** (zero shared 24-mers) · xspec 0.794
- Function: post-transcriptional IE regulator; mRNA export and E/L cascade timing.
- Role in cocktail: delays/desynchronizes the lytic program even if locks B/C
  are partially evaded. The cited promoter-replacement study shows delay
  alone is survivable for the virus — hence it is never the only lock.

## Lock B — the oriS + ICP4 repeat core (one design, four nodes)

- IRS copy: RS1 promoter 132,102–132,602 + oriS 132,441–133,184 (~1.1 kb core)
- TRS copy: oriS 148,509–149,243 + RS1 promoter 149,139–149,639
- The two repeat copies are **100% sequence-identical** (verified by
  alignment, 2026-11-02), so one recognition element binds both.
- cons 0.992 · hdist 0.994–0.996 · xspec 0.825–0.849
- Function: ICP4 is the essential IE transcriptional switch; oriS is a
  replication origin. Repressive chromatin over this core simultaneously
  throttles the lytic transcriptional switch and replication initiation.
- Escape requires concurrent fitness-costly mutations in *both* repeat
  copies — and the copies' identity means a mutation in one can be
  gene-converted back from the other.

## Lock C — ICP0 (RL2) promoters (one design, two nodes)

- Copies at 1,802–2,302 and 125,018–125,518 — **100% identical** (verified).
- cons 0.994 (best-conserved IE promoter) · hdist 0.987 · xspec 0.805
- Function: ICP0 is the master reactivation transactivator (degrades
  PML bodies, counteracts host repression). This is the lock most directly
  aimed at the reactivation *decision* itself.
- **Insulation caveat:** RL2 copy 2 sits 5,306 bp from the LAT promoter
  (LAP1). LAT expression generally *supports* latency, so the lock must not
  spread repressive chromatin into the LAT locus — the design needs an
  insulator boundary or a compact repression radius. This constraint is a
  Phase 3 design parameter, not an afterthought.

## Explicitly excluded

- **LAP1 / LAT locus** — repressing LAT may destabilize latency (wrong
  direction), and the LAT transcript carries a 20 bp exact human match
  (hdist detail), an off-target landmine for any recognition module.
- **Late genes** (e.g. UL27/gB, cons 0.914–0.998) — repressing them blocks
  a step *after* reactivation has already initiated; they are payload
  targets, not lock targets.
- **ICP22 (US1) promoter** — cons only 0.856; too escape-prone to carry a
  lock. Its adjacency to the IRS cluster is a bonus for Lock B's radius,
  nothing more.

## Escape profile of the cocktail

| Node | Copies targeted | Mutation tolerance |
|---|---|---|
| ICP27 promoter | 1 | moderate (single copy) |
| ICP4 promoter | 2 | low (essential, xspec 0.825) |
| oriS | 2 | low (origin function constrained) |
| ICP0 promoter | 2 | low (reactivation-critical, best-conserved IE) |

Simultaneous escape requires independent mutations at ≥3 functionally
constrained nodes across 7 genomic binding events.

## Lock + tripwire architecture (immune layer)

The locks hold latency; they cannot be made perfect (coverage reality,
delivery.md). So the concept gains a second, orthogonal layer: **train the
immune system against the virus-unique translation-hijack proteins** —
vhs/UL41 (host-shutoff RNase), ICP34.5 (PP1/eIF2α reversal), ICP27 (mRNA
export hijack). No human protein performs these activities, so there is no
self-target to damage; and they appear only at the moment of reactivation
attempt — the proteins are absent in pure latency, so the patrol is
nerve-safe by construction.

This is not speculative: an mRNA vaccine against HSV-2 UL41 is already
immunogenic and protective in mice (PMID 40266094, 2025), and
ganglion-resident CD8 T cells already suppress reactivation
non-cytolytically in nature (IFN-γ, no neuronal destruction; amplified by
prime/pull vaccination — GSE261599 in our registry).

The tripwire logic: if a neuron escapes the locks and reactivation
initiates, the tripwire antigens mark it before replication completes —
**locks hold the door; the immune system catches whatever rattles it.**
LAT targeting is deliberately excluded from both layers (pro-latency
function; its loss can increase reactivation).

## Future direction (speculative): breach-tag clearance

**Concept:** co-express, on the same cassette, a cell-surface tag under the
control of a viral-reactivation-responsive element (e.g. an ICP0/ICP4
promoter-driven reporter). If the lock is breached and reactivation
initiates, the tag appears on the neuronal surface and flags the cell for
immune-mediated clearance — an active version of the passive tripwire.

**Why it might work:**
- The tag is virus-unique by design (driven by a viral promoter), so no
  false flags on healthy neurons.
- The immune system already patrols ganglia non-destructively (CD8+ T
  cells, IFN-γ); a surface tag converts surveillance into targeted
  clearance without requiring the neuron to die first.
- Precedent: "shock and kill" is the dominant HIV cure strategy (force
  latency reversal, then clear); HSV has been suppressed by CRISPR in
  2D/3D culture (PMID 39176174, 2024). The active-tag variant avoids the
  "shock" step entirely — the virus shocks *itself* by attempting
  reactivation.

**Hard problems to solve first:**
1. **Timing**: the tag must appear before the neuron produces infectious
   progeny — reactivation to virion is hours; immune clearance is slower.
2. **Neuron survival**: the clearance mechanism must be non-cytolytic
   (antibody-mediated phagocytosis or ADCC without membrane attack complex),
   not direct lysis.
3. **Bystander risk**: the tag must be absolutely neuron-restricted and
   virus-reactivation-restricted — any leak into healthy neurons is
   autoimmune neuropathy.

**Status:** speculative future direction, not part of the current design.
Included in the dossier for completeness and to invite collaborator
scrutiny.

## Validation hooks (Phase 2/5)

- **DONE (2026-11-02), with correction:** GSE306427 (H3K9me3 ChIP over the
  HSV-1 strain F genome in latently infected mouse superior cervical ganglia
  neurons, ±IFNα) was analysed with a formal concordance score
  (`chromatin.py`, method `GSE306427-h3k9me3`): H3K9me3 tracks genome-mean
  normalized, IgG reported as background flag (window-level subtraction was
  unstable on these small tracks — sticky loci hit 4.5× genome mean).
  Results (concordance = (IFN−mock)/(IFN+0.05)):

  | Locus | Concordance | Replicate-consistent | IgG flag | Verdict |
  |---|---|---|---|---|
  | ICP0 (RL2) promoter | +0.33 | no (rep2 mock already high) | 0.88 | weak-moderate IFN induction |
  | ICP27 (UL54) promoter | +0.12 | **yes** (both reps positive) | 4.6 ⚠ sticky | modest, consistent induction |
  | ICP4 (RS1) promoter | +0.12 | no | 0.28 | mild |
  | oriS (both copies) | −0.53 / −0.59 | yes (both negative) | low | NOT IFN-induced; marked in mock |
  | oriL | −1.12 | yes (negative) | low | not IFN-induced |
  | LAT transcript / LAP1 | ~0.00 | — | low | neutral (consistent with exclusion) |

  **This corrects an earlier, stronger claim** (an eyeball pass had sample
  columns mislabeled and read mock tracks as IFN tracks). The corrected
  reading: the host's IFN-conditioned restrictive state preferentially adds
  H3K9me3 at the ICP0 and ICP27 promoters — not at the origins, which
  already carry marks in mock latency. Under the advancement gate
  (concordance ≥ 0.3 AND replicate-consistent AND IgG-clean), **no lock
  currently reaches tier 1**; RL2 and UL54 are the leading tier-2 backups
  with positive signal. More/better chromatin datasets (HSV-2, human
  neurons, ATRX/H3K27me3 marks) are the top data need.
- **DONE (2026-11-02): ATRX occupancy** — GSE293672 (ATRX ChIP-seq, HSV-1F,
  lytic 1.5 hpi HEp-2; tracks on the lab's repeat-deleted build, windows
  mapped at 98.6–99.8% identity and validated against their GFF). Log2
  ATRX/Input, genome-normalized, 3 replicates:

  | Locus | ATRX log2 vs input | Reps consistent | Reading |
  |---|---|---|---|
  | ICP0 (RL2) promoter | **+2.79** | yes (3/3) | ATRX physically occupies the initiation node |
  | ICP4 (RS1) promoter | +1.72 | yes | occupied |
  | oriS | +1.38 | yes | occupied |
  | LAT transcript | +0.67 | yes | moderate (low-confidence mapping, id 0.78) |
  | oriL | −0.21 | no | not occupied |
  | ICP27 (UL54) promoter | −0.59 | no | NOT ATRX-occupied |

  Combined with the H3K9me3 concordance: the host restriction machinery
  engages the **ICP0 promoter (H3K9me3↑ + ATRX occupancy)** most strongly —
  Lock C is the chromatin-validated anchor. ICP4/oriS carry ATRX occupancy
  (mechanism available) though H3K9me3 is not IFN-induced there. ICP27 has
  replicate-consistent IFN-induced H3K9me3 but no ATRX occupancy — a
  SETDB1/HUSH-style (GSE263436) rather than ATRX-mediated route.
  **Caveat recorded:** GSE293672 reports ATRX *promoting* IE transcription
  at 1.5 hpi while GSE306427 implicates it in reactivation *restriction* —
  ATRX's effect is context-dependent; our claim is only that the machinery
  physically engages these nodes, making them addressable by a lock.
- GSE302607 (SETD8/H4K20me1) supports the mechanism class: limiting global
  accessibility of infecting HSV genomes restricts infection.
- **DONE (2026-11-03): EVO 2 mutation-sensitivity scans** (evo2_1b_base,
  5,229 single-base variants across the three lock windows;
  metric `evo2_mut_constraint`, method `evo2-mscan-v1`):

  | Lock window | Constrained fraction | Interpretation |
  |---|---|---|
  | oriS (IRS) | **0.166** | tightest constraint; hotspots at palindrome-core positions 287–291 |
  | ICP0 (RL2) promoter | 0.035 | moderate; constraint concentrated near 5' end (pos 18–27) |
  | ICP27 (UL54) promoter | 0.007 | loosest under this model |

  Caveat that matters: a 1b model is a weak mutation-sensitivity oracle —
  these fractions measure *what the model notices*, an imperfect proxy for
  fitness constraint. They update (not replace) the parametric escape rates,
  and should be re-run at 7b/40b before strong claims. Directionally:
  oriS's high constraint supports Lock B's escape-resistance; ICP27's low
  value means its escape estimate should lean on conservation (0.992)
  rather than model constraint.
