# Expression cassette design spec

*The payload that rides the rdHSV vector (see [delivery.md](delivery.md)).
Design rule: compact, neuron-restricted, self-limiting. Every candidate
design must carry a `cassette_spec` JSON satisfying this spec — enforced in
design.py; no cassette, no advancement past `candidate`.*

## Architecture (5' → 3')

```
[insulator] [neuronal promoter] [recognition-module + effector ORF] [miRNA target sites] [minimal polyA] [insulator]
```

## Component choices

### 1. Neuronal promoter (short, well-characterised)

| Candidate | Size | Notes |
|---|---|---|
| **hSyn (human synapsin I)** | ~470 bp | Classic neuron-specific promoter in AAV vectors; strong DRG expression; the default |
| Nav1.8 (SCN10A) promoter | ~1.7 kb | Nociceptor/sensory-restricted — matches the HSV-2 reservoir subsets; larger |
| Short NSE | ~1.3 kb | Alternative; broader neuronal |

Default: hSyn. Nav1.8 if nociceptor restriction is wanted after
biodistribution data (delivery.md open question 2).

### 2. Minimal polyadenylation signal

Short synthetic polyA (e.g. SPA/minimal SV40 late polyA core, ~50 bp) —
compact and well-characterised; avoids enhancer activity some viral polyA
signals carry.

### 3. miRNA de-targeting (suppress expression off-neuron)

Target sites in the 3' UTR for miRNAs abundant where we do NOT want
expression:

| miRNA | Silences in | Why |
|---|---|---|
| miR-142-3p | hematopoietic/immune cells | dampens immune presentation of payload |
| miR-122 | liver | liver is the main off-target sink for any systemic leak |
| miR-1/206 | muscle | generic non-neuronal somatic brake |

(Note the inversion: miR-124 is the *neuronal* miRNA — its target sites
would silence expression where we WANT it. Never include miR-124 sites.)

### 4. Self-limiting kinetics

- **Autorepressive feedback**: the 3' UTR carries a low-affinity target site
  for a co-expressed miRNA from the same cassette — expression self-damps to
  a set point rather than accumulating.
- **PEST degron** on the effector: short protein half-life; repression
  requires continuous target engagement, no lingering effector after the
  lock is established.
- **One-time-administration design point**: the vector episome persists
  (rdHSV latency-style persistence) while expression self-damps — durable
  lock without chronic high effector levels. Re-dosing is not the plan
  (anti-vector immunity analysis: delivery.md), so coverage must be right
  the first time.

### 5. Short-range, tethered effector

- Effector domain: **KRAB** (or SIN3-interaction) — recruits KAP1/SETDB1,
  the endogenous H3K9me3 writer the host already uses on HSV (GSE263436).
  Naturally short-range (~1–2 kb).
- Hard constraint: effector range must not exceed the design's
  `spread_boundary_bp` (already enforced in the DB). For lock-c
  (ICP0/RL2): 2000 bp — inside the 5.3 kb LAT gap with insulation margin.

### 6. LAT-boundary rule

**No strong enhancer anywhere in the construct, and no enhancer activity
within the repression-adjacent window of the LAT locus.** The vector itself
is the delivered entity; its regulatory elements must not perturb LAP1/LAT
(state label of the reservoir we want to preserve). Combined with the
flanking insulators (delivery.md, PMID 40022446) this works both ways:
insulators protect the cassette from host silencing AND protect LAT from
the cassette.

## Enforced schema fields (designs.cassette_spec JSON)

Required keys: `promoter`, `polyA`, `mirna_detarget` (list),
`self_limiting` (dict), `effector` (dict with `domain`, `range_bp`),
`insulators` (bool), `enhancer_free_near_lat` (bool).
