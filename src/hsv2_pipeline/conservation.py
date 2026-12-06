"""Phase 2b — conservation scoring + coordinate propagation.

Canonical loci are the regulatory regions of the reference genomes
(HSV-2 HG52, HSV-1 strain 17). Each locus is locally aligned against every
other genome; each best hit is recorded in `locus_mappings` with identity and
coverage. From those mappings we derive:

  conservation_hsv2       min and mean identity across HSV-2 isolates
                          (min matters: a lock must work on the worst isolate)
  conservation_hsv1_hsv2  identity of the HSV-2 locus against HSV-1 references

Mappings with identity >= PROPAGATE_IDENTITY within the same species also
create a derived regulatory_regions row on the target genome — this is how
oriS/oriL/LAT coordinates reach the clinical isolates whose GenBank records
don't annotate them. Derived regions are named '<name> [mapped from <isolate>]'
and are skipped if an equivalent annotated region already overlaps them.
"""

from __future__ import annotations

import argparse
import statistics

from Bio.Align import PairwiseAligner

from .db import PROJECT_ROOT, connect, finish_run, start_run
from .scoring import extract_region, read_fasta

REFERENCE = {"HSV-2": "NC_001798.2", "HSV-1": "NC_001806.2"}
METHOD = "biopython-local-1"
PROPAGATE_IDENTITY = 0.70
MIN_COVERAGE = 0.60


def make_aligner() -> PairwiseAligner:
    aligner = PairwiseAligner(mode="local")
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -2.0
    aligner.extend_gap_score = -0.5
    return aligner


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


SEED_K = 16
SEED_COUNT = 8


class GenomeIndex:
    """k-mer index of a genome for fast alignment seeding.

    Isolates of the same HSV species are >95% identical, so a handful of
    16-mers almost always finds the orthologous window; the expensive local
    alignment then runs on a small window instead of the whole genome.
    """

    def __init__(self, genome: str, k: int = SEED_K):
        self.genome = genome
        self.k = k
        self.index: dict[str, list[int]] = {}
        for i in range(len(genome) - k + 1):
            kmer = genome[i:i + k]
            if "N" in kmer:
                continue
            self.index.setdefault(kmer, []).append(i)

    def seed_offsets(self, query: str) -> list[int]:
        """Most-supported query->genome offsets from spaced seed k-mers.

        Falls back to dense seeding (every position) when the sparse pass
        finds nothing — needed for divergent cross-species loci, where only
        scattered singleton seeds may survive.
        """
        from collections import Counter
        votes: Counter[int] = Counter()
        for step in (max(1, (len(query) - self.k) // SEED_COUNT), 1):
            for i in range(0, len(query) - self.k + 1, step):
                for pos in self.index.get(query[i:i + self.k], []):
                    votes[pos - i] += 1
            if votes:
                break
        # Cluster votes within +/-50 bp; return offsets by cluster strength.
        clusters: dict[int, int] = {}
        for off, n in votes.items():
            for base in range(off - 50, off + 51, 10):
                clusters[base] = clusters.get(base, 0) + n
        return [off for off, _ in
                sorted(clusters.items(), key=lambda kv: -kv[1])[:4]]


def _align_window(aligner: PairwiseAligner, query: str, genome: str,
                  win_start: int, win_end: int):
    """Local-align query to genome[win_start:win_end]; offset-adjusted result."""
    window = genome[win_start:win_end]
    try:
        # Never call len()/index on the alignment collection: in repetitive
        # tracts the number of optimal paths overflows int64. Just take the
        # first one.
        aln = next(iter(aligner.align(window, query)), None)
    except OverflowError:
        return None
    if aln is None:
        return None
    t_blocks, q_blocks = aln.aligned
    if len(t_blocks) == 0:
        return None
    cols = sum(int(te - ts) for ts, te in t_blocks)
    matches = 0
    for (ts, te), (qs, qe) in zip(t_blocks, q_blocks):
        matches += sum(1 for a, b
                       in zip(window[int(ts):int(te)], query[int(qs):int(qe)])
                       if a == b)
    identity = matches / cols if cols else 0.0
    coverage = cols / len(query)
    start = win_start + int(t_blocks[0][0])
    end = win_start + int(t_blocks[-1][1])
    return start, end, identity, coverage, float(aln.score)


def best_local_hit(aligner: PairwiseAligner, query: str, genome: str,
                   index: GenomeIndex | None = None):
    """Best local hit of query (either strand) against genome.

    Returns (start, end, strand, identity, coverage) in 0-based half-open
    genome coordinates, or None if nothing aligns above noise.
    """
    index = index or GenomeIndex(genome)
    margin = 100 + len(query) // 5
    best = None
    for strand, q in (("+", query), ("-", revcomp(query))):
        for off in index.seed_offsets(q):
            win_start = max(0, off - margin)
            win_end = min(len(genome), off + len(q) + margin)
            res = _align_window(aligner, q, genome, win_start, win_end)
            if res is None:
                continue
            start, end, identity, coverage, score = res
            if best is None or score > best[5]:
                best = (start, end, strand, identity, coverage, score)
    if best is None or best[4] < MIN_COVERAGE:
        return None
    return best[:5]


def load_genomes(conn) -> dict[int, tuple[str, str, str]]:
    """sequence_id -> (accession, species, genome sequence)."""
    out = {}
    for row in conn.execute("SELECT id, accession, species, seq_path FROM sequences"):
        out[row["id"]] = (row["accession"], row["species"],
                          read_fasta(PROJECT_ROOT / row["seq_path"]))
    return out


def map_loci(conn, aligner, ref_species: str) -> None:
    ref_acc = REFERENCE[ref_species]
    ref = conn.execute("SELECT id FROM sequences WHERE accession = ?",
                       (ref_acc,)).fetchone()
    ref_id = ref["id"]
    genomes = load_genomes(conn)
    ref_genome = genomes[ref_id][2]
    indexes = {sid: GenomeIndex(seq) for sid, (_, _, seq) in genomes.items()}

    regions = conn.execute(
        "SELECT id, name, region_type, start_bp, end_bp, strand"
        " FROM regulatory_regions WHERE sequence_id = ?", (ref_id,)).fetchall()

    targets = [sid for sid, (_, species, _) in genomes.items()
               if species == ref_species and sid != ref_id]
    cross = [sid for sid, (_, species, _) in genomes.items()
             if species != ref_species and sid in
             [conn.execute("SELECT id FROM sequences WHERE accession = ?",
                           (REFERENCE[s],)).fetchone()["id"]
              for s in REFERENCE if s != ref_species]]

    for region in regions:
        rseq = extract_region(ref_genome, region["start_bp"], region["end_bp"],
                              region["strand"])
        if not rseq:
            continue
        within: list[float] = []
        for target_id in targets:
            acc, _, genome = genomes[target_id]
            hit = best_local_hit(aligner, rseq, genome, indexes[target_id])
            if hit is None:
                continue
            start, end, strand, identity, coverage = (
                int(hit[0]), int(hit[1]), hit[2], float(hit[3]), float(hit[4]))
            within.append(identity)
            conn.execute(
                """INSERT INTO locus_mappings
                       (region_id, target_sequence_id, target_start, target_end,
                        target_strand, identity, coverage, method)
                   VALUES (?, ?, ?, ?, ?, ?, ?, ?)
                   ON CONFLICT(region_id, target_sequence_id, method)
                   DO UPDATE SET target_start = excluded.target_start,
                                 target_end = excluded.target_end,
                                 target_strand = excluded.target_strand,
                                 identity = excluded.identity,
                                 coverage = excluded.coverage""",
                (region["id"], target_id, start, end, strand, identity,
                 coverage, METHOD))
            if identity >= PROPAGATE_IDENTITY:
                propagate_region(conn, region, target_id, start, end, strand,
                                 ref_acc)
        cross_vals: list[float] = []
        for target_id in cross:
            acc, _, genome = genomes[target_id]
            hit = best_local_hit(aligner, rseq, genome, indexes[target_id])
            if hit is None:
                continue
            cross_vals.append(float(hit[3]))
        if cross_vals:
            store_metric(conn, region["id"], "conservation_hsv1_hsv2",
                         max(cross_vals), METHOD)
        if within:
            store_metric(conn, region["id"], "conservation_hsv2_mean",
                         statistics.fmean(within), METHOD)
            store_metric(conn, region["id"], "conservation_hsv2",
                         min(within), METHOD)


def propagate_region(conn, region, target_id, start, end, strand, ref_acc) -> None:
    name = f"{region['name']} [mapped from {ref_acc}]"
    # Skip if an equivalent region already overlaps this spot on the target.
    overlap = conn.execute(
        """SELECT 1 FROM regulatory_regions
           WHERE sequence_id = ? AND region_type = ?
           AND start_bp < ? AND end_bp > ?
           AND MAX(start_bp, ?) < MIN(end_bp, ?)""",
        (target_id, region["region_type"], end, start, start, end)).fetchone()
    if overlap:
        return
    exists = conn.execute(
        "SELECT 1 FROM regulatory_regions WHERE sequence_id = ? AND name = ?",
        (target_id, name)).fetchone()
    if exists:
        return
    conn.execute(
        """INSERT INTO regulatory_regions
               (sequence_id, region_type, name, start_bp, end_bp, strand)
           VALUES (?, ?, ?, ?, ?, ?)""",
        (target_id, region["region_type"], name, start, end, strand))


def store_metric(conn, region_id: int, metric: str, value: float, method: str) -> None:
    conn.execute(
        """INSERT INTO region_scores (region_id, metric, value, method, model_version)
           VALUES (?, ?, ?, ?, ?)
           ON CONFLICT(region_id, metric, method)
           DO UPDATE SET value = excluded.value, scored_at = datetime('now')""",
        (region_id, metric, value, method, METHOD))


def main() -> None:
    parser = argparse.ArgumentParser(description="Conservation scoring + propagation")
    parser.add_argument("--species", choices=["HSV-2", "HSV-1"], default=None,
                        help="Process one reference only (default: both)")
    args = parser.parse_args()

    aligner = make_aligner()
    with connect() as conn:
        species_list = [args.species] if args.species else ["HSV-2", "HSV-1"]
        run_id = start_run(conn, phase=2, script="conservation.py",
                           params={"species": species_list, "method": METHOD})
        try:
            for sp in species_list:
                map_loci(conn, aligner, sp)
                print(f"[ok] {sp} loci mapped")
            finish_run(conn, run_id, ok=True)
        except Exception as exc:  # noqa: BLE001
            finish_run(conn, run_id, ok=False, log=str(exc))
            raise


if __name__ == "__main__":
    main()
