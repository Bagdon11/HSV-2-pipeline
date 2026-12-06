# Delivery: using the enemy against itself

*Research memo, compiled 2026-11-03 from PubMed (all PMIDs verified live).
Tetanus-based routing was evaluated and dropped (motor-neuron-heavy
literature, no isolate-level segmental tropism, universal vaccine immunity).
This memo covers the lead concept: replication-defective HSV (rdHSV) vectors.*

## The core idea

HSV-2's delivery problem is solved by HSV-2 itself, every time it infects
someone: bind genital epithelium → enter sensory nerve termini → retrograde
axonal transport → sacral DRG → persist for life in exactly the neurons we
need to reach. An rdHSV vector is the same particle with the replication
program gutted — it performs the entire delivery journey and then *cannot
replicate*. The tropism is the therapy's address label.

## Evidence chain (all verified)

| Step | Evidence |
|---|---|
| rdHSV construction is mature, high-capacity, non-toxic | PMID 18428322 (construction); PMID 20095947 (limited innate response, brain); PMID 33869657 (amplicon cargo capacity, vs AAV's ~4.7 kb limit) |
| Skin inoculation → DRG transduction | PMID 22565023 (review of the preclinical chain: skin → DRG, pain models) |
| Pelvic/sacral-routed afferents reachable | PMID 26204493 (bladder afferent transduction reduces bladder overactivity — bladder afferents route through sacral DRG) |
| **Human phase I safety** | PMID 21796661 (2011): NP2 — rdHSV expressing preproenkephalin, intradermal, for postherpetic neuralgia — safety assessed in humans |
| Long-term expression needs insulators | PMID 40022446 (2025): rdHSV-1 transgene expression requires strategically placed insulators to overcome **host epigenetic silencing of foreign DNA** |
| Adjacent concept: HSV gene drive | PMID 39289368 (2024): engineered HSV spreads through WT virus by co-infection in mice — powerful but a *spreading* design; explicitly NOT our approach (our vector is replication-defective and non-propagating) |

## Why this beats the other vehicles for HSV-2 latency

1. **Self-addressing**: the vector's natural target cells *are* the
   reservoir — sensory neurons including those already latently infected.
   No other vehicle has anatomy-exact tropism.
2. **Cargo capacity**: amplicons/rdHSV carry tens of kb — room for all three
   locks + insulators + regulatory logic in one particle (AAV can't).
3. **Latency-compatible**: rdHSV genomes persist episomally in neurons —
   the vector parks beside the latent virus for the long term.
4. **Non-replicating by construction**: no lytic genes, no spread — the
   risk profile is "gene therapy vector," not "live virus."

## Re-dosing and anti-vector immunity (design-level decision)

Anti-capsid immunity after AAV administration is common and persistent, and
blocks re-administration with the same/related capsid. Mitigations exist —
serotype switching, plasma exchange/immunoadsorption, transient
immunosuppression, tolerogenic nanoparticles (repeated dosing in animal
models, PMC10673641), EV/LNP-shielded vectors (PMC12053709) — none are clean
general solutions. Non-viral LNPs avoid capsid immunity but currently can't
reach DRG neurons efficiently.

**The decision rule this forces:**

- *One-time treatment* → AAV immunity is a manageable risk.
- *Re-dosing needed* (expression fades, reservoir partially covered) → AAV
  is a weak platform unless serotype-switching/shielding is designed in from
  day one.

Our own escape model makes coverage the dominant variable (P(escape) at 50%
coverage ≈ 0.125; at 90% ≈ 1e-3), so partial coverage is the scenario to
engineer against — and our cassette is deliberately **self-limiting with a
durable episome** to make one-time administration the design point.

**Platform consequence: this strengthens rdHSV over AAV**, with one honest
counterweight — the target population is HSV-2-*seropositive*, so
anti-HSV humoral immunity could neutralise an rdHSV vector too. Mitigating
factors: intradermal/peripheral application with retrograde axonal uptake is
a local, partially immune-shielded route, and the NP2 phase I patients were
themselves herpesvirus-seropositive without a safety signal (PMID 21796661).
This is open question 4 and needs biodistribution/neutralisation data in a
seropositive animal model.

## The mirror-image design tension (critical)

The same host machinery we exploit (heterochromatinization of incoming
viral DNA — HUSH/SETDB1/ATRX/H3K9me3) will try to silence the *vector's*
payload. PMID 40022446 shows insulators are required to keep rdHSV
transgenes expressed.

Design consequence for Phase 3+: every lock construct must carry **insulator
elements protecting its own expression** while its repressive domain covers
the viral targets. The insulator biology dataset (GSE128258, CTCF/CTRL2 in
HSV-1 latency establishment) is directly relevant here. This is the single
sharpest engineering constraint the delivery review surfaced.

## Open questions for a collaborator

1. Superinfection dynamics: does a latently infected neuron accept an rdHSV
   payload as readily as a naive one? (Partial evidence that superinfection
   occurs; quantification needed.)
2. Sacral-specific biodistribution after genital-site application (directly
   testable in the guinea-pig model, GSE261599 lineage).
3. Insulator choice for decades-long expression without spread into LAT.
4. Anti-vector immunity on re-dosing (anti-HSV antibodies are common; NP2
   data inform but do not settle this).
