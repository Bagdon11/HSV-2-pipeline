"""Phase 2c — human_motif_distance: dissimilarity of each regulatory region
from the human genome.

Method: every canonical (either-strand-collapsed) 24-mer of hg38 is inserted
into a Bloom filter. A region's score is the fraction of its own 24-mers
ABSENT from the filter:

    human_motif_distance = 1 - (human k-mers hit / total k-mers)

Higher = less human-like = safer lock target (less chance the recognition
module binds human DNA).

Why a Bloom filter: bounded memory, and the error direction is conservative
— false-positive membership only ever makes a region look MORE human-like
(lower distance), never less. False negatives are impossible.

k=24 because 4^24 = 2.8e14 >> 3.1e9 human k-mers, so chance k-mer collisions
between unrelated sequences are negligible.

The filter is cached at data/reference/hg38/hg38_k24.bf (bitset + header).
"""

from __future__ import annotations

import argparse
import gzip
import json
import struct
from pathlib import Path

from .db import PROJECT_ROOT, connect, finish_run, start_run
from .scoring import extract_region

HG38_GZ = PROJECT_ROOT / "data" / "reference" / "hg38" / "hg38.fa.gz"
BLOOM_PATH = PROJECT_ROOT / "data" / "reference" / "hg38" / "hg38_k24.bf"

K = 24
N_HUMAN_KMERS = 3_100_000_000          # hg38 approx, used for sizing
BITS_LOG2 = 35                          # 2^35 bits = 4.3 GiB, FPR ~0.5%
N_BITS = 1 << BITS_LOG2
MASK = N_BITS - 1
N_HASHES = 3
MAGIC = b"BFK24\x00\x01"

_ENCODE = {"A": 0, "C": 1, "G": 2, "T": 3}
_RC_TABLE = str.maketrans("ACGTN", "TGCAN")
# Mixing constants (splitmix64-style) for double hashing.
_MIX1 = 0x9E3779B97F4A7C15
_MIX2 = 0xC2B2AE3D27D4EB4F
_M64 = (1 << 64) - 1


def _mix(x: int) -> int:
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & _M64
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & _M64
    return x ^ (x >> 31)


def canonical_kmers(seq: str, k: int = K):
    """Yield canonical (min of fwd/revcomp) 2-bit integer k-mers of seq.

    Both orientations are maintained incrementally: O(1) per base.
    """
    mask = (1 << (2 * k)) - 1
    top_shift = 2 * (k - 1)
    fwd = rev = 0
    run = 0
    for ch in seq:
        b = _ENCODE.get(ch)
        if b is None:
            run = 0
            fwd = rev = 0
            continue
        fwd = ((fwd << 2) | b) & mask
        rev = (rev >> 2) | ((3 - b) << top_shift)
        run += 1
        if run >= k:
            yield fwd if fwd < rev else rev


class BloomFilter:
    def __init__(self, bits: bytearray | None = None):
        self.bits = bits if bits is not None else bytearray(N_BITS // 8)

    def _hashes(self, kmer: int):
        h1 = _mix(kmer)
        h2 = _mix(kmer ^ _MIX2) | 1        # must be odd for full cycle
        for i in range(N_HASHES):
            yield (h1 + i * h2) & MASK

    def add(self, kmer: int) -> None:
        for h in self._hashes(kmer):
            self.bits[h >> 3] |= 1 << (h & 7)

    def __contains__(self, kmer: int) -> bool:
        return all(self.bits[h >> 3] & (1 << (h & 7)) for h in self._hashes(kmer))

    def save(self, path: Path) -> None:
        with open(path, "wb") as fh:
            fh.write(MAGIC)
            fh.write(struct.pack("<QIQ", N_BITS, N_HASHES, 0))
            fh.write(self.bits)

    @classmethod
    def load(cls, path: Path) -> "BloomFilter":
        with open(path, "rb") as fh:
            magic = fh.read(len(MAGIC))
            if magic != MAGIC:
                raise ValueError(f"{path} is not a k{K} bloom filter")
            n_bits, n_hashes, _ = struct.unpack("<QIQ", fh.read(20))
            if n_bits != N_BITS or n_hashes != N_HASHES:
                raise ValueError("filter parameters mismatch")
            return cls(bytearray(fh.read()))


def build_filter(fasta_gz: Path = HG38_GZ, out: Path = BLOOM_PATH,
                 progress_every: int = 50_000_000) -> BloomFilter:
    bf = BloomFilter()
    seen_bases = 0
    with gzip.open(fasta_gz, "rt") as fh:
        buf = []
        for line in fh:
            if line.startswith(">"):
                if buf:
                    seq = "".join(buf)
                    for km in canonical_kmers(seq):
                        bf.add(km)
                    seen_bases += len(seq)
                    buf = []
                    if seen_bases % progress_every < len(seq):
                        print(f"  ... {seen_bases / 1e9:.2f} Gb indexed")
                continue
            buf.append(line.strip().upper())
        if buf:
            seq = "".join(buf)
            for km in canonical_kmers(seq):
                bf.add(km)
            seen_bases += len(seq)
    print(f"  indexed {seen_bases / 1e9:.3f} Gb total")
    bf.save(out)
    return bf


def score_sequence(seq: str, bf: BloomFilter) -> tuple[float, dict]:
    """(human_motif_distance, detail). distance = 1 - hit fraction."""
    total = hits = 0
    run = longest = 0
    prev_hit = False
    for km in canonical_kmers(seq):
        total += 1
        if km in bf:
            hits += 1
            run = run + 1 if prev_hit else 1
            longest = max(longest, run)
            prev_hit = True
        else:
            prev_hit = False
            run = 0
    distance = 1.0 - (hits / total) if total else 1.0
    detail = {"k": K, "total_kmers": total, "human_hits": hits,
              "longest_shared_run": longest}
    return distance, detail


METHOD = "hg38-k24-bloom"


def main() -> None:
    parser = argparse.ArgumentParser(description="Human-motif distance screen")
    parser.add_argument("--build-only", action="store_true",
                        help="Only build the hg38 bloom filter")
    args = parser.parse_args()

    if BLOOM_PATH.exists():
        bf = BloomFilter.load(BLOOM_PATH)
        print(f"[ok] loaded filter from {BLOOM_PATH}")
    else:
        print(f"[..] building filter from {HG38_GZ} (one-off, ~15-30 min)")
        bf = build_filter()
    if args.build_only:
        return

    with connect() as conn:
        run_id = start_run(conn, phase=2, script="human_screen.py",
                           params={"method": METHOD, "k": K})
        try:
            regions = conn.execute(
                """SELECT r.id, r.start_bp, r.end_bp, r.strand, s.seq_path
                   FROM regulatory_regions r JOIN sequences s ON s.id = r.sequence_id"""
            ).fetchall()
            genome_cache: dict[str, str] = {}
            from .scoring import read_fasta
            n = 0
            for region in regions:
                if region["seq_path"] not in genome_cache:
                    genome_cache[region["seq_path"]] = read_fasta(
                        PROJECT_ROOT / region["seq_path"])
                seq = extract_region(genome_cache[region["seq_path"]],
                                     region["start_bp"], region["end_bp"],
                                     region["strand"])
                distance, detail = score_sequence(seq, bf)
                conn.execute(
                    """INSERT INTO region_scores (region_id, metric, value, method, detail)
                       VALUES (?, 'human_motif_distance', ?, ?, ?)
                       ON CONFLICT(region_id, metric, method)
                       DO UPDATE SET value = excluded.value,
                                     detail = excluded.detail,
                                     scored_at = datetime('now')""",
                    (region["id"], distance, METHOD, json.dumps(detail)))
                n += 1
            finish_run(conn, run_id, ok=True, log=f"{n} regions screened")
            print(f"[ok] screened {n} regions")
        except Exception as exc:  # noqa: BLE001
            finish_run(conn, run_id, ok=False, log=str(exc))
            raise


if __name__ == "__main__":
    main()
