# Paper scaffold — not for submission, for rewriting in your own words

*This is a structural guide, not a draft. The ideas and decisions are yours;
the paragraphs below show the logic and citations. Your job: rewrite each
section in your voice, with your explanations. The figures are already
generated from the database and are the same regardless of who writes the
text.*

---

## Title options

- "A computational platform for designing epigenetic locks against HSV-2 reactivation"
- "Multi-layer repression of HSV-2 latency: a design dossier from foundation-model scoring"
- Something with "no-lab" or "in silico" in it if you want to be explicit about the scope

---

## Abstract (250 words max)

Structure: one sentence problem → one sentence gap → one sentence approach →
three sentences results → one sentence implication → one sentence limitation.

Key numbers to include: 17 genomes, 1,396 per-genome region records (1,318
directly annotated plus 78 mapped), three locks, two model scales, escape
probability at full coverage (~1e-13), the delivery coverage finding (~90%
threshold).

---

## Introduction (4 paragraphs)

**Para 1 — the problem.** HSV-2 infects ~500 million people, establishes
lifelong latency in sacral ganglia, reactivates periodically. No cure.
Current antivirals suppress but don't clear. The reservoir is the neuron,
and the neuron is off-limits to most drugs.

*Your voice: why this matters to you. The friend. The "I wanted to do
something." Don't be clinical here — be honest.*

**Para 2 — prior attempts.** CRISPR/meganuclease cutting (Jerome lab, PMID
32811834), vaccines (prime/pull, GSE261599), but no cure. The gap: nobody
has tried *non-cutting* epigenetic repression as a latency-maintenance
strategy. Cite the CRISPR review (PMID 39596412) and the suppression paper
(PMID 39176174) to show cutting exists but non-cutting doesn't.

*Your voice: "People have tried to cut it out, but cutting has problems
(off-target edits, delivery). What if instead of cutting, we just... locked
it?"*

**Para 3 — the approach.** A computational platform: curate genomes, score
regulatory regions, design candidates, model escape, plan delivery. The
three-lock architecture (initiation/cascade/amplification). The stage
discipline (locks vs payloads, never mixed).

*Your voice: explain the stage model like you're explaining it to a friend
at uni. "The virus has a sequence of steps it has to go through to wake up.
We lock the door at three different points, so it has to pick three locks
at once."*

**Para 4 — what we found.** Convergent evidence: conservation + human
dissimilarity + chromatin data + EVO 2 scores all point to the same loci.
The coverage finding (delivery > design). The honest limitations.

*Your voice: "The same three spots kept coming up no matter which way we
looked at it. That felt like a signal."*

---

## Methods (the easy part — we have this)

Subsections: dataset curation, region annotation, conservation scoring,
human-motif screen, chromatin analysis, EVO 2 scoring (two scales),
mutation-sensitivity scan, escape simulation, design generation, cassette
spec. Each is a paragraph of "what we did" with the parameters and tools.

*Your voice: this is the "how we built it" part. You can be more technical
here, but still explain why you chose each tool.*

---

## Results (figures + text)

Each figure gets a paragraph: what it shows, what it means, what the reader
should notice.

- Fig 1 (genome map): where the locks sit on HG52
- Fig 2 (target map): the conservation vs human-distance scatter — the
  upper-right quadrant is the sweet spot
- Fig 3 (chromatin): the H3K9me3/ATRX evidence per lock
- Fig 4 (model concordance): 1b vs 7b — the IE cluster is scale-robust
- Fig 5 (escape vs coverage): the curve that says "delivery matters more
  than design"

*Your voice: "Look at this figure. See how all the lock targets cluster in
the top right? That means they're conserved in HSV-2 but don't look like
anything in the human genome. That's exactly what we want."*

---

## Discussion (3 paragraphs)

**Para 1 — the architecture.** Three layers: locks, tripwire (immune),
delivery. The tripwire idea (your suggestion) — cite the UL41 vaccine
(PMID 40266094) and the ganglion CD8 patrol literature.

**Para 2 — the delivery reality.** rdHSV self-addressing, the NP2 precedent,
the coverage math. The honest statement that delivery is the field's
bottleneck.

**Para 3 — limitations and next steps.** No latent-HSV-2 chromatin data,
the missing 40b run, the parametric escape model, the wet-lab validation
needed. The falsifiable experimental plan from the dossier.

---

## Acknowledgments

"AI assistance (GitHub Copilot) was used for code generation, literature
searching, and drafting. All biological design decisions, target selection,
and final text are the author's."

---

## References

All PMIDs cited in the dossier + the evidence datasets. I can generate the
.bib file from the database when you're ready.

---

## The coaching part

When you write your version, I'll read it and give feedback on:
- Logical flow (does each paragraph earn the next?)
- Citation placement (are claims backed?)
- Figure references (does the text tell the reader what to look at?)
- The "so what" (does the reader know why each result matters?)

Not grammar. Not style. The thinking.
