-- HSV-2 Latency Control Platform — core schema
-- SQLite. One row per biological entity; scores are long-form so new
-- metrics can be added without migrations.

PRAGMA foreign_keys = ON;

-- ---------------------------------------------------------------------------
-- Phase 1: labelled sequence dataset
-- ---------------------------------------------------------------------------

CREATE TABLE IF NOT EXISTS sequences (
    id            INTEGER PRIMARY KEY,
    accession     TEXT NOT NULL UNIQUE,          -- e.g. NCBI accession
    species       TEXT NOT NULL,                 -- 'HSV-2' | 'HSV-1'
    isolate       TEXT,                          -- strain / isolate name
    state_label   TEXT NOT NULL DEFAULT 'unknown'
                  CHECK (state_label IN
                    ('latent', 'lytic', 'reactivation-competent',
                     'replication-defective', 'wildtype', 'outgroup',
                     'unknown')),
    length_bp     INTEGER,
    gc_fraction   REAL,
    seq_path      TEXT,                          -- FASTA path in data/raw (seq not stored inline)
    source        TEXT,                          -- 'NCBI', 'SRA', ...
    notes         TEXT,
    created_at    TEXT NOT NULL DEFAULT (datetime('now'))
);

CREATE TABLE IF NOT EXISTS sequence_metadata (
    sequence_id   INTEGER NOT NULL REFERENCES sequences(id) ON DELETE CASCADE,
    key           TEXT NOT NULL,
    value         TEXT,
    PRIMARY KEY (sequence_id, key)
);

-- State-linked external evidence datasets (GEO/SRA studies in which HSV was
-- in a documented biological state). Genomes can't carry latent/lytic labels,
-- but these experiments can — Phase 2 scores are validated against them.
CREATE TABLE IF NOT EXISTS evidence_datasets (
    id            INTEGER PRIMARY KEY,
    accession     TEXT NOT NULL UNIQUE,          -- GSE / SRP accession
    species       TEXT NOT NULL,                 -- virus under study: 'HSV-2' | 'HSV-1'
    host_model    TEXT,                          -- 'Homo sapiens', 'Cavia porcellus', ...
    state_context TEXT NOT NULL CHECK (state_context IN
                    ('latent', 'lytic', 'reactivation', 'chromatin', 'mixed')),
    assay         TEXT,                          -- 'RNA-seq', 'ChIP-seq', 'ATAC-seq', ...
    title         TEXT,
    summary       TEXT,
    n_samples     INTEGER,
    relevance     TEXT,                          -- why it matters to this project
    created_at    TEXT NOT NULL DEFAULT (datetime('now'))
);

-- ---------------------------------------------------------------------------
-- Phase 2: regulatory regions + master-switch scoring
-- ---------------------------------------------------------------------------

CREATE TABLE IF NOT EXISTS regulatory_regions (
    id            INTEGER PRIMARY KEY,
    sequence_id   INTEGER NOT NULL REFERENCES sequences(id) ON DELETE CASCADE,
    region_type   TEXT NOT NULL CHECK (region_type IN
                    ('promoter', 'enhancer', 'origin-proximal',
                     'LAT-associated', 'insulator', 'other')),
    name          TEXT,                          -- e.g. 'ICP0 promoter', 'oriS', 'LAT intron'
    start_bp      INTEGER NOT NULL,
    end_bp        INTEGER NOT NULL,
    strand        TEXT NOT NULL DEFAULT '+' CHECK (strand IN ('+', '-')),
    -- Reactivation-stage model: WHEN a region acts determines what a lock
    -- there can achieve. Locks act at/before the reactivation decision;
    -- payloads act after. Never mix them (enforced by design.py).
    target_class  TEXT CHECK (target_class IN ('lock', 'payload', 'excluded')),
    lock_stage    TEXT CHECK (lock_stage IN
                    ('initiation',     -- latency-to-lytic transition (ICP0)
                     'cascade',        -- immediate-early cascade (ICP27)
                     'amplification')),-- early lytic amplification (ICP4/oriS)
    class_reason  TEXT,
    CHECK (end_bp > start_bp),
    CHECK ((lock_stage IS NULL) OR (target_class = 'lock'))
);

CREATE INDEX IF NOT EXISTS idx_regions_seq ON regulatory_regions(sequence_id);
CREATE INDEX IF NOT EXISTS idx_regions_type ON regulatory_regions(region_type);

-- Long-form scores: one row per (region, metric) evaluation.
CREATE TABLE IF NOT EXISTS region_scores (
    id            INTEGER PRIMARY KEY,
    region_id     INTEGER NOT NULL REFERENCES regulatory_regions(id) ON DELETE CASCADE,
    metric        TEXT NOT NULL,                 -- see metrics dictionary in docs
    value         REAL NOT NULL,
    method        TEXT NOT NULL,                 -- 'evo2-7b', 'evo2-40b', 'blast-vs-hg38', ...
    model_version TEXT,
    scored_at     TEXT NOT NULL DEFAULT (datetime('now')),
    detail        TEXT,                          -- JSON blob for extras
    UNIQUE (region_id, metric, method)
);

CREATE INDEX IF NOT EXISTS idx_region_scores_metric ON region_scores(metric);

-- Where a canonical (reference) region maps onto another genome: one row per
-- local alignment. This is both the conservation evidence and the coordinate
-- propagation mechanism (origins/LAT land on unannotated isolates this way).
CREATE TABLE IF NOT EXISTS locus_mappings (
    id              INTEGER PRIMARY KEY,
    region_id       INTEGER NOT NULL REFERENCES regulatory_regions(id) ON DELETE CASCADE,
    target_sequence_id INTEGER NOT NULL REFERENCES sequences(id) ON DELETE CASCADE,
    target_start    INTEGER NOT NULL,
    target_end      INTEGER NOT NULL,
    target_strand   TEXT NOT NULL DEFAULT '+' CHECK (target_strand IN ('+', '-')),
    identity        REAL NOT NULL,             -- matched bases / aligned columns
    coverage        REAL NOT NULL,             -- aligned columns / region length
    method          TEXT NOT NULL,             -- e.g. 'parasail-local' / 'biopython-local'
    created_at      TEXT NOT NULL DEFAULT (datetime('now')),
    UNIQUE (region_id, target_sequence_id, method)
);

CREATE INDEX IF NOT EXISTS idx_locus_mappings_target ON locus_mappings(target_sequence_id);

-- Canonical metrics for region_scores (semantics are load-bearing — read
-- before interpreting the target map):
--   evo2_lytic_effect       predicted effect on lytic gene expression (EVO 2)
--   conservation_hsv2       MIN identity across all aligned HSV-2 isolates.
--                           "Min" = worst isolate; a lock must work there too.
--   conservation_hsv2_mean  mean identity across HSV-2 isolates (context only)
--   conservation_hsv1_hsv2  best identity vs HSV-1 references. High value =>
--                           ancient/essential locus. Says NOTHING about human
--                           specificity — that is human_motif_distance's job.
--                           Missing value = no mapping at coverage >= 60%
--                           (i.e. highly HSV-2-specific; informative, not null).
--   human_motif_distance    distance from nearest similar human motif
--                           (higher = safer; computed against hg38)

-- ---------------------------------------------------------------------------
-- Phase 3: candidate lock designs
-- ---------------------------------------------------------------------------

CREATE TABLE IF NOT EXISTS designs (
    id            INTEGER PRIMARY KEY,
    name          TEXT NOT NULL UNIQUE,
    design_class  TEXT,                          -- 'dna-recognition-module' | 'repressive-element' | ...
    target_region_id INTEGER REFERENCES regulatory_regions(id),
    sequence      TEXT,                          -- candidate DNA sequence (small enough to store)
    length_bp     INTEGER,
    rationale     TEXT,
    -- Mandatory safety geometry (enforced in design.py for lock targets):
    -- spread_boundary_bp: predicted chromatin-spread boundary; the repressive
    --   domain must not extend beyond this many bp from the target window.
    -- preserves_lat: 1 = design predicted to leave LAT expression intact.
    --   Required for any target near the LAT locus (e.g. RL2 promoters).
    spread_boundary_bp INTEGER,
    preserves_lat  INTEGER CHECK (preserves_lat IN (0, 1)),
    -- Expression cassette spec (JSON, see docs/cassette_design.md).
    -- Required keys: promoter, polyA, mirna_detarget, self_limiting,
    -- effector{domain,range_bp}, insulators, enhancer_free_near_lat.
    -- Validated in design.py; no spec = never leaves 'candidate'.
    cassette_spec  TEXT,
    generation_method TEXT,                      -- 'evo2-generate', params, seed
    generation_params TEXT,                      -- JSON
    status        TEXT NOT NULL DEFAULT 'candidate'
                  CHECK (status IN ('candidate', 'scored', 'ranked', 'rejected', 'selected')),
    created_at    TEXT NOT NULL DEFAULT (datetime('now'))
);

-- Escape simulation results: probability of FUNCTIONAL escape per lock per
-- scenario, not just sequence conservation. Parametric ('parametric-v1')
-- until informed by EVO 2 mutation-sensitivity scans.
CREATE TABLE IF NOT EXISTS escape_simulations (
    id            INTEGER PRIMARY KEY,
    target_name   TEXT NOT NULL,                 -- lock target, e.g. 'RL2 promoter'
    scenario      TEXT NOT NULL CHECK (scenario IN
                    ('snv_one_copy', 'snv_both_copies',
                     'gene_conversion_restore', 'gene_conversion_spread',
                     'partial_promoter', 'coverage_weighted',
                     'coverage_0.50', 'coverage_0.70', 'coverage_0.90',
                     'coverage_0.95', 'coverage_0.99', 'coverage_1.00')),
    p_functional_escape REAL NOT NULL,
    params        TEXT NOT NULL,                 -- JSON: every assumption, explicit
    method        TEXT NOT NULL,
    created_at    TEXT NOT NULL DEFAULT (datetime('now')),
    UNIQUE (target_name, scenario, method)
);

-- ---------------------------------------------------------------------------
-- Phase 4: design scoring + ranking
-- ---------------------------------------------------------------------------

CREATE TABLE IF NOT EXISTS design_scores (
    id            INTEGER PRIMARY KEY,
    design_id     INTEGER NOT NULL REFERENCES designs(id) ON DELETE CASCADE,
    dimension     TEXT NOT NULL CHECK (dimension IN
                    ('hsv_repression', 'human_offtarget', 'neuronal_toxicity',
                     'escape_probability', 'manufacturability')),
    value         REAL NOT NULL,
    method        TEXT NOT NULL,
    scored_at     TEXT NOT NULL DEFAULT (datetime('now')),
    detail        TEXT,
    UNIQUE (design_id, dimension, method)
);

CREATE TABLE IF NOT EXISTS rankings (
    id            INTEGER PRIMARY KEY,
    design_id     INTEGER NOT NULL REFERENCES designs(id) ON DELETE CASCADE,
    composite     REAL NOT NULL,
    weights       TEXT NOT NULL,                 -- JSON of dimension weights used
    rank          INTEGER,
    ranked_at     TEXT NOT NULL DEFAULT (datetime('now'))
);

-- ---------------------------------------------------------------------------
-- Provenance / reproducibility
-- ---------------------------------------------------------------------------

CREATE TABLE IF NOT EXISTS runs (
    id            INTEGER PRIMARY KEY,
    phase         INTEGER NOT NULL CHECK (phase BETWEEN 1 AND 5),
    script        TEXT NOT NULL,
    params        TEXT,                          -- JSON
    started_at    TEXT NOT NULL DEFAULT (datetime('now')),
    finished_at   TEXT,
    status        TEXT NOT NULL DEFAULT 'running'
                  CHECK (status IN ('running', 'ok', 'failed')),
    log           TEXT
);
