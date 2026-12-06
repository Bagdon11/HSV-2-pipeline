# bioRxiv submission draft — rewrite in your voice

*Scaffold only. Your words, your story. This shows the structure and what
goes where.*

---

## Title

A computational platform for designing multi-layer epigenetic locks against
HSV-2 reactivation: target identification, candidate design, and escape
modelling

---

## Abstract (250 words)

Herpes simplex virus type 2 (HSV-2) establishes lifelong latency in sensory
ganglia and periodically reactivates, causing recurrent disease. No therapy
eliminates the latent reservoir. We present a computational platform for
designing non-cutting epigenetic locks that reinforce the host's natural
repressive chromatin state over viral immediate-early regulatory nodes.

We curated 17 complete HSV genomes (14 HSV-2 isolates, 3 HSV-1 outgroup) and
assembled 1,396 per-genome regulatory-region records: 1,318 directly
annotated from GenBank and 78 mapped records. Each region was scored for
conservation across HSV-2 isolates, cross-species conservation with HSV-1,
dissimilarity from the human genome (hg38 24-mer screen), and EVO 2
foundation-model ablation sensitivity (two scales: 1b and 7b). Three lock
targets emerged: the ICP0 promoter (initiation), ICP27 promoter (cascade),
and the ICP4/oriS repeat core (amplification). Public chromatin data
(H3K9me3 in IFN-conditioned latency, ATRX occupancy in lytic infection)
independently support these loci.

Candidate repressive elements were designed with enforced geometric
constraints (spread boundary, LAT insulation). Escape was modelled as
probability of functional escape under incomplete delivery coverage, showing
that delivery coverage above ~90% is the dominant determinant of success
(P < 10⁻³) and that delivery strategy outweighs lock optimisation.

This is a computational design study without experimental validation. The
dossier, code, and data are openly available for future collaboration.

---

## Author summary (200 words, plain language)

Herpes simplex virus type 2 hides in nerve cells for life, waking up
periodically to cause painful outbreaks. Current drugs suppress symptoms
but don't eliminate the virus. We built a computer pipeline to design
"molecular locks" that would keep the virus asleep by reinforcing the cell's
own off-switches. We found three places in the viral genome where a lock
could work, showed that the cell's natural defenses already target these
spots, and calculated how the virus might escape. The biggest surprise: how
well you deliver the lock to infected nerve cells matters more than how
perfect the lock is. This is a design study, not a cure, but it shows where
to aim and what to build.

---

## The coaching notes

**Title**: keep it descriptive, not clever. Reviewers search by keyword;
"epigenetic lock" and "HSV-2" need to be in there.

**Abstract**: the structure is rigid (problem → gap → approach → results →
implication → limitation). The limitation sentence is mandatory — it's what
makes this honest.

**Author summary**: this is where your voice matters most. bioRxiv shows
this on the landing page. Write it like you're explaining to your friend's
family why you spent a year on this.

**What to change**: every sentence. I'm not joking — rewrite it. The facts
are right, the voice should be yours. When you're done, I'll read it and
tell you if the logic still holds.

**Figures**: upload the 5 PNGs from docs/figures/. Each needs a caption —
I'll write those when you have your text, since captions reference the
figure in your words.
