# Risk assessment

## Scope

This project designs **epigenetic locks** intended to keep HSV-2 in its
latent state inside an already-infected host. It is a *repression* concept.

## Mechanism framing: IFN mimicry, not IFN activation

The therapeutic concept is:

> Recruit or stabilise H3K9me3/ATRX-associated repression at specific HSV
> regulatory nodes, mimicking the endogenous IFN-conditioned restrictive
> state — without globally activating interferon signalling.

This is deliberately narrower (and safer) than "turn on interferon":
systemic IFN activation risks broad inflammatory effects. The design target
is the *downstream chromatin endpoint* (H3K9me3/ATRX over ICP0/ICP27
promoters, per GSE306427) applied locally, not the upstream immune cascade.
Every candidate design is reviewed against this framing.

## Why this is not an infectious-agent design

1. **No viral replication capacity is created.** The designs are regulatory
   elements/DNA-recognition modules that favour repressive chromatin. They
   encode no viral genes, no packaging signals, and no replication machinery.
2. **No gain of function in the virus.** The intended effect on HSV-2 is a
   *loss* of lytic/reactivation capacity — the opposite of enhancement.
3. **Non-cutting by construction.** Candidates are screened to exclude
   nuclease/cleavage activity; the mechanism is transcriptional repression.
4. **Off-target screening is a first-class output.** Every design carries a
   predicted human off-target score (phase 4), and designs failing the
   human-dissimilarity bar are rejected before ranking.
5. **No-lab posture.** This platform produces computational designs and a
   falsifiable plan only. Any experimental realisation is deferred to a
   future collaborator operating under appropriate institutional biosafety
   review.

## Residual risks and mitigations

| Risk | Mitigation |
|---|---|
| Off-target repression of human genes | `human_offtarget` score gates ranking; hg38 screen in dossier §3 |
| Neuronal toxicity of a delivered element | `neuronal_toxicity` dimension, weighted above efficacy |
| Viral escape by mutation | `escape_probability` estimated from EVO 2 mutation sensitivity; multi-target designs preferred |
| Misuse of sequences | Candidates are repressors with no replication function; dossier includes mechanism description for transparency |
| Delivery vehicle risk | Lead concept is a replication-defective HSV vector (no lytic genes, non-propagating, phase I human safety precedent: NP2, PMID 21796661); explicitly NOT a spreading/gene-drive design (contrast PMID 39289368) — see [delivery.md](delivery.md) |
| Anti-vector immunity / re-dosing | AAV: anti-capsid NAbs persist for years and block re-dosing; rdHSV: target population is HSV-seropositive, so neutralisation is plausible — mitigated by local intradermal route (NP2 patients were seropositive, no safety signal). **Design point is one-time administration** (durable episome + self-limiting cassette); re-dosing is not planned |

## Review gate

Before any design moves from `ranked` to `selected` in the database, this
assessment must be re-reviewed and the review recorded in the dossier.
