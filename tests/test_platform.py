"""Smoke tests: schema applies, dry-run pipeline writes expected rows."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from hsv2_pipeline.db import connect, init_db  # noqa: E402
from hsv2_pipeline.evo2_client import DryRunClient  # noqa: E402
from hsv2_pipeline.rank import DEFAULT_WEIGHTS, composite_score  # noqa: E402
from hsv2_pipeline.scoring import extract_region, score_region  # noqa: E402


def test_schema_applies(tmp_path):
    db = init_db(tmp_path / "test.db")
    with connect(db) as conn:
        tables = {r[0] for r in conn.execute(
            "SELECT name FROM sqlite_master WHERE type='table'")}
    assert {"sequences", "regulatory_regions", "region_scores",
            "designs", "design_scores", "rankings", "runs"} <= tables


def test_extract_region_reverse_strand():
    assert extract_region("AAAACCCCGGGGTTTT", 4, 8, "+") == "CCCC"
    assert extract_region("AAAACCCCGGGGTTTT", 4, 8, "-") == "GGGG"


def test_dryrun_scoring_and_state_labels(tmp_path):
    db = init_db(tmp_path / "test.db")
    client = DryRunClient()
    client.load()
    scores = score_region(client, "ACGT" * 500)
    # scoring.py owns only the EVO 2 metric; other metrics have their own
    # modules and must never be back-filled with zeros.
    assert set(scores) == {"evo2_lytic_effect"}

    with connect(db) as conn:
        for label in ("latent", "lytic", "reactivation-competent",
                      "replication-defective", "wildtype", "outgroup", "unknown"):
            conn.execute(
                "INSERT INTO sequences (accession, species, state_label, seq_path)"
                " VALUES (?, 'HSV-2', ?, 'x.fasta')", (f"TEST-{label}", label))
        with __import__("pytest").raises(Exception):
            conn.execute(
                "INSERT INTO sequences (accession, species, state_label, seq_path)"
                " VALUES ('TEST2', 'HSV-2', 'bogus-label', 'y.fasta')")


def test_composite_inverts_risk_dimensions():
    good = {"hsv_repression": 1, "human_offtarget": 0, "neuronal_toxicity": 0,
            "escape_probability": 0, "manufacturability": 1}
    bad = {"hsv_repression": 1, "human_offtarget": 1, "neuronal_toxicity": 1,
           "escape_probability": 1, "manufacturability": 1}
    assert composite_score(good, DEFAULT_WEIGHTS) > composite_score(bad, DEFAULT_WEIGHTS)


# --- Phase 2: region curation ----------------------------------------------

from hsv2_pipeline.regions import derive_regions, parse_genbank  # noqa: E402

HG52_GB = Path(__file__).resolve().parents[1] / "data" / "raw" / "NC_001798.2.gb"


def test_parse_genbank_hg52():
    genome_len, features = parse_genbank(HG52_GB)
    assert genome_len == 154675
    assert sum(1 for f in features if f.key == "gene") == 79
    # complement locations resolve to plus-strand coordinates
    lat = next(f for f in features
               if f.key == "ncRNA" and f.qualifiers.get("gene") == "LAT")
    assert lat.strand == "-" and lat.start == 0 and lat.end == 7767


def test_derive_regions_hg52():
    genome_len, features = parse_genbank(HG52_GB)
    regions = derive_regions(features, genome_len)
    by_type: dict[str, list] = {}
    for r in regions:
        by_type.setdefault(r.region_type, []).append(r)

    origins = by_type["origin-proximal"]
    assert len(origins) == 3                       # oriL + two oriS copies
    oril = next(r for r in origins if r.name == "oriL")
    assert oril.start <= 62897 and oril.end >= 63032   # brackets the palindrome

    lat = by_type["LAT-associated"]
    assert sum(1 for r in lat if "transcript" in r.name) == 2
    assert sum(1 for r in lat if "promoter" in r.name) == 2

    ie = [r for r in by_type["promoter"] if r.name.startswith("IE ")]
    assert len(ie) == 9   # 6 IE genes, RL1/RL2/RS1 diploid
    for r in regions:      # all clamped to genome bounds
        assert 0 <= r.start < r.end <= genome_len


# --- Phase 2b: conservation -------------------------------------------------

from hsv2_pipeline.conservation import (GenomeIndex, best_local_hit,  # noqa: E402
                                        make_aligner, revcomp)


def _synthetic_genome(seed: int = 7, length: int = 20000) -> str:
    import random
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def test_revcomp():
    assert revcomp("AACGTN") == "NACGTT"


def test_seeded_hit_finds_embedded_locus():
    genome = _synthetic_genome()
    locus = genome[5000:5500]
    # 5 SNPs -> expect ~0.99 identity at the true location
    mutated = list(locus)
    for pos in (10, 100, 250, 333, 499):
        mutated[pos] = "A" if mutated[pos] != "A" else "C"
    query = "".join(mutated)

    aligner = make_aligner()
    hit = best_local_hit(aligner, query, genome, GenomeIndex(genome))
    assert hit is not None
    start, end, strand, identity, coverage = hit
    assert abs(start - 5000) <= 5 and abs(end - 5500) <= 5
    assert identity > 0.95 and coverage > 0.95


def test_seeded_hit_reverse_strand():
    genome = _synthetic_genome()
    locus = genome[8000:8400]
    query = revcomp(locus)          # locus present on opposite strand
    aligner = make_aligner()
    hit = best_local_hit(aligner, query, genome, GenomeIndex(genome))
    assert hit is not None
    assert hit[2] == "-" and abs(hit[0] - 8000) <= 5


def test_no_hit_returns_none():
    genome = _synthetic_genome(seed=1)
    other = _synthetic_genome(seed=2, length=600)   # unrelated sequence
    aligner = make_aligner()
    assert best_local_hit(aligner, other, genome, GenomeIndex(genome)) is None


# --- Phase 2c: human-motif screen -------------------------------------------

from hsv2_pipeline.human_screen import (BloomFilter, canonical_kmers,  # noqa: E402
                                        score_sequence)


def test_canonical_kmers_strand_symmetry():
    seq = "ACGTACGTACGTACGTACGTACGTTTGG"      # >= k bases
    rev = revcomp(seq)
    # Same k-mers, emitted in reversed positional order on the other strand.
    assert sorted(canonical_kmers(seq)) == sorted(canonical_kmers(rev))


def test_bloom_no_false_negatives_and_roundtrip(tmp_path):
    bf = BloomFilter()
    inserted = list(canonical_kmers("ACGT" * 50))
    for km in inserted:
        bf.add(km)
    for km in inserted:                       # false negatives are impossible
        assert km in bf
    path = tmp_path / "t.bf"
    bf.save(path)
    bf2 = BloomFilter.load(path)
    for km in inserted:
        assert km in bf2


def test_score_sequence_distance_direction():
    bf = BloomFilter()
    human = _synthetic_genome(seed=3, length=5000)
    for km in canonical_kmers(human):
        bf.add(km)
    # Identical chunk: distance ~0 (all k-mers found)
    d_human, detail = score_sequence(human[1000:1600], bf)
    assert d_human < 0.01 and detail["longest_shared_run"] > 500
    # Unrelated sequence: distance ~1 (24-mers essentially never collide)
    foreign = _synthetic_genome(seed=9, length=600)
    d_foreign, _ = score_sequence(foreign, bf)
    assert d_foreign > 0.99
    assert d_foreign > d_human


# --- Reactivation-stage model + escape simulation ---------------------------

from hsv2_pipeline.escape import simulate  # noqa: E402
from hsv2_pipeline.targets import classify  # noqa: E402


def test_stage_classification():
    assert classify("IE promoter: RL2")[:2] == ("lock", "initiation")
    assert classify("IE promoter: RL2 (copy 2)")[:2] == ("lock", "initiation")
    assert classify("IE promoter: UL54")[:2] == ("lock", "cascade")
    assert classify("IE promoter: RS1")[:2] == ("lock", "amplification")
    assert classify("oriS (IRS)")[0] == "lock"
    # mapped copies inherit the class via the name prefix
    assert classify("oriS (IRS) [mapped from NC_001798.2]")[0] == "lock"
    assert classify("promoter: UL27")[0] == "payload"   # gB
    assert classify("promoter: US6")[0] == "payload"    # gD
    assert classify("promoter: UL30")[0] == "payload"   # pol
    assert classify("LAT promoter (LAP1)")[0] == "excluded"
    assert classify("IE promoter: US1")[0] == "excluded"
    assert classify("promoter: UL99") == (None, None, None)


def test_escape_simulator_logic():
    s2 = simulate(window_bp=500, copies=2, f_tolerated=0.2)
    s1 = simulate(window_bp=500, copies=1, f_tolerated=0.2)
    # both-copies escape is rarer than one-copy escape for diploid targets
    assert s2["snv_both_copies"] < s2["snv_one_copy"]
    # gene conversion restore only exists for diploid targets
    assert s1["gene_conversion_restore"] == 0.0
    assert s2["gene_conversion_restore"] > 0.0
    # more tolerance -> more escape
    assert simulate(500, 2, 0.4)["combined_lock"] > s2["combined_lock"]
    # combined is at least the max scenario
    assert s2["combined_lock"] >= max(
        v for k, v in s2.items() if k != "combined_lock")


def test_coverage_weighted_escape():
    from hsv2_pipeline.escape import coverage_weighted_escape
    per_lock = {"a": 1e-4, "b": 1e-4, "c": 1e-4}
    sweep = coverage_weighted_escape(per_lock, [0.5, 1.0])
    # full coverage = product of per-lock escapes
    assert abs(sweep["c=1.00"] - 1e-12) < 1e-18
    # zero-lock neurons dominate at low coverage: 0.5^3 = 0.125 floor
    assert abs(sweep["c=0.50"] - 0.125) < 0.01
    # monotone in coverage
    assert sweep["c=1.00"] < sweep["c=0.50"]


def test_design_stage_enforcement(tmp_path):
    from hsv2_pipeline.design import check_target
    db = init_db(tmp_path / "t.db")
    with connect(db) as conn:
        conn.execute(
            "INSERT INTO sequences (accession, species, state_label)"
            " VALUES ('T', 'HSV-2', 'unknown')")
        for name, tclass in (("promoter: UL27", "payload"),
                             ("IE promoter: RL2", "lock")):
            conn.execute(
                """INSERT INTO regulatory_regions
                       (sequence_id, region_type, name, start_bp, end_bp,
                        target_class, lock_stage)
                   VALUES (1, 'promoter', ?, 100, 600, ?,
                           CASE WHEN ?='lock' THEN 'initiation' END)""",
                (name, tclass, tclass))
        with __import__("pytest").raises(ValueError, match="lock"):
            check_target(conn, 1)          # payload region refused
        assert check_target(conn, 2)["lock_stage"] == "initiation"


# --- Phase 3: design generation ---------------------------------------------

def test_template_candidates_are_real_subsequences():
    from hsv2_pipeline.design import template_candidates
    context = ("ACGT" * 500)
    cands = template_candidates(context, n=4, core_bp=120)
    assert len(cands) == 4
    for cand in cands:
        assert len(cand) == 120
        assert cand in context                 # real target-derived DNA


def test_preset_geometry_enforcement(tmp_path):
    from hsv2_pipeline.design import enforce_geometry
    # initiation stage: both constraints mandatory
    t = {"name": "IE promoter: RL2", "lock_stage": "initiation"}
    with __import__("pytest").raises(ValueError, match="LAT"):
        enforce_geometry(t, None, None)
    with __import__("pytest").raises(ValueError, match="LAT"):
        enforce_geometry(t, 2000, None)
    enforce_geometry(t, 2000, True)            # ok
    # amplification stage: no LAT requirement
    enforce_geometry({"name": "oriS", "lock_stage": "amplification"}, None, None)


def test_presets_cover_three_stages():
    from hsv2_pipeline.design import PRESETS
    stages = {p["stage"] for p in PRESETS.values()}
    assert stages == {"initiation", "cascade", "amplification"}
    assert all(p["preserves_lat"] for p in PRESETS.values())


def test_cassette_validation():
    import copy
    from hsv2_pipeline.design import DEFAULT_CASSETTE, validate_cassette
    pytest = __import__("pytest")

    validate_cassette(DEFAULT_CASSETTE, 2000)   # default is valid

    missing = {k: v for k, v in DEFAULT_CASSETTE.items() if k != "promoter"}
    with pytest.raises(ValueError, match="missing keys"):
        validate_cassette(missing, 2000)

    overrange = copy.deepcopy(DEFAULT_CASSETTE)
    overrange["effector"]["range_bp"] = 5000
    with pytest.raises(ValueError, match="spread boundary"):
        validate_cassette(overrange, 2000)

    mir124 = copy.deepcopy(DEFAULT_CASSETTE)
    mir124["mirna_detarget"] = ["miR-124"]
    with pytest.raises(ValueError, match="miR-124"):
        validate_cassette(mir124, 2000)

    noins = copy.deepcopy(DEFAULT_CASSETTE); noins["insulators"] = False
    with pytest.raises(ValueError, match="insulators"):
        validate_cassette(noins, 2000)


# --- Phase 4: design scoring ------------------------------------------------

def test_design_offtarget_and_manufacturability():
    from hsv2_pipeline.design_scoring import (manufacturability,
                                              offtarget_score)
    from hsv2_pipeline.human_screen import BloomFilter, canonical_kmers

    bf = BloomFilter()
    human = "GCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGC" + "AT" * 40
    for km in canonical_kmers(human):
        bf.add(km)
    frac, det = offtarget_score(human[:120], bf)
    assert frac > 0.9 and det["human_hits"] == det["total"]
    foreign = "ACGT" * 30
    frac2, _ = offtarget_score(foreign, bf)
    assert frac2 < 0.05

    good, _ = manufacturability("ACGT" * 30)                  # 120bp, GC 0.5
    assert good == 1.0
    bad, det = manufacturability("A" * 10 + "GCGC" * 30)      # homopolymer 10
    assert det["longest_homopolymer"] == 10 and bad < good


def test_isolate_kmer_conservation_min():
    from hsv2_pipeline.design_scoring import isolate_kmer_conservation
    from hsv2_pipeline.human_screen import canonical_kmers

    design = _synthetic_genome(seed=5, length=120)   # aperiodic
    full = set(canonical_kmers(design))
    partial = set(canonical_kmers(design[:60]))               # ~half the kmers
    res = isolate_kmer_conservation(design, {"iso_full": full,
                                             "iso_partial": partial})
    assert res["per_isolate"]["iso_full"] == 1.0
    assert res["per_isolate"]["iso_partial"] < 1.0
    assert abs(res["min"] - res["per_isolate"]["iso_partial"]) < 1e-3


def test_chromatin_concordance_math():
    from hsv2_pipeline.chromatin import concordance_for_window

    def track(base, window_val, lo=2000, hi=3000):
        # genome-mean normalization divides by each track's own mean, so
        # only shape differences matter: base everywhere, window_val inside.
        return [(i, i + 100, window_val if lo <= i < hi else base)
                for i in range(0, 10000, 100)]

    tracks = {("H3K9me3", "mock", 1): track(1.0, 1.0),    # flat: norm=1.0
              ("H3K9me3", "mock", 2): track(1.0, 1.0),
              ("H3K9me3", "ifn", 1): track(1.0, 3.0),     # window-enriched
              ("H3K9me3", "ifn", 2): track(1.0, 3.0),
              ("IgG", "mock", 1): track(0.5, 0.5),
              ("IgG", "mock", 2): track(0.5, 0.5),
              ("IgG", "ifn", 1): track(0.5, 0.5),
              ("IgG", "ifn", 2): track(0.5, 0.5)}
    rec = concordance_for_window(tracks, 2000, 3000, summits=[2100])
    # mock norm = 1.0; ifn: gmean=1.2, window norm = 3.0/1.2 = 2.5
    # concordance = (2.5 - 1.0) / (2.5 + 0.05) = 0.588
    assert abs(rec["concordance"] - 0.588) < 0.01
    assert rec["replicate_consistent"] is True
    assert rec["nearest_summit_bp"] == 400   # centre 2500 vs summit 2100
    assert rec["igg_max_norm"] == 1.0        # flat IgG at its own mean
    assert rec["atrx_available"] is False
