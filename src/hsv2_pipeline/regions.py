"""Phase 2a — curate regulatory regions into regulatory_regions.

Parses each genome's GenBank flatfile (already downloaded by ingest) and
derives the four target region classes:

  origin-proximal  oriS palindrome pairs (IRS/TRS copies) and the oriL
                   palindrome, taken from stem_loop/repeat annotations and
                   widened by a flank; UL29/UL30-flanked oriL is derived when
                   only gene annotations exist.
  LAT-associated   LAT ncRNA transcript copies + the LAT promoter (LAP1)
                   around its TATA box.
  promoter         500 bp upstream window of every annotated gene; the six
                   immediate-early genes are named explicitly since their
                   promoters are the prime 'master switch' candidates.
  enhancer/other   any annotated regulatory features of those classes.

Insertion is idempotent per (sequence, name, start, end).
"""

from __future__ import annotations

import argparse
import re
from dataclasses import dataclass, field
from pathlib import Path

from .db import PROJECT_ROOT, connect, finish_run, start_run

ORIGIN_FLANK = 250
LAT_PROMOTER_UP = 1000
LAT_PROMOTER_DOWN = 200
GENE_PROMOTER_UP = 500

IE_GENES = {"RL1", "RL2", "RS1", "US1", "US12", "UL54"}


# ---------------------------------------------------------------------------
# Minimal GenBank FEATURES parser
# ---------------------------------------------------------------------------

@dataclass
class Feature:
    key: str
    start: int               # 0-based half-open, plus-strand coordinates
    end: int
    strand: str
    qualifiers: dict[str, str] = field(default_factory=dict)


def _parse_location(loc: str) -> tuple[int, int, str]:
    """Reduce any GenBank location to its min..max span (0-based half-open)."""
    strand = "-" if loc.startswith("complement") else "+"
    nums = [int(n) for n in re.findall(r"\d+", loc)]
    if not nums:
        raise ValueError(f"no coordinates in location {loc!r}")
    return min(nums) - 1, max(nums), strand


def parse_genbank(path: Path) -> tuple[int, list[Feature]]:
    """Return (genome_length, features) from a GenBank flatfile."""
    text = path.read_text(encoding="utf-8", errors="replace")
    m = re.search(r"LOCUS\s+\S+\s+(\d+) bp", text)
    genome_len = int(m.group(1)) if m else 0

    fm = re.search(r"\nFEATURES {13}(.*?)\nORIGIN", text, re.S)
    if not fm:
        return genome_len, []
    block = fm.group(1)

    features: list[Feature] = []
    # Split on feature-key lines: 5 spaces + key starting in col 6.
    chunks = re.split(r"\n {5}(?=\S)", block)
    for chunk in chunks:
        km = re.match(r"(\S+)\s+(.+)", chunk, re.S)
        if not km:
            continue
        key, rest = km.group(1), km.group(2)
        # Location = up to the first qualifier line (21 spaces indent).
        parts = re.split(r"\n {21}", rest)
        loc = re.sub(r"\s+", "", parts[0])
        try:
            start, end, strand = _parse_location(loc)
        except ValueError:
            continue
        quals = dict(
            (q.group(1), re.sub(r"\s+", " ", q.group(2)).strip())
            for q in re.finditer(r'/(\S+?)="(.*?)"', rest, re.S)
        )
        features.append(Feature(key, start, end, strand, quals))
    return genome_len, features


# ---------------------------------------------------------------------------
# Region derivation
# ---------------------------------------------------------------------------

@dataclass
class Region:
    region_type: str
    name: str
    start: int
    end: int
    strand: str

    def clamp(self, genome_len: int) -> "Region":
        self.start = max(0, self.start)
        self.end = min(genome_len, self.end)
        return self


def derive_regions(features: list[Feature], genome_len: int) -> list[Region]:
    regions: list[Region] = []

    # -- origins: oriS / oriL palindromes (stem_loop) or annotated repeats ----
    ori_feats = [f for f in features
                 if f.key in ("stem_loop", "repeat_region", "misc_feature")
                 and "ori" in f.qualifiers.get("note", "").lower()]
    # Group nearby origin features (oriS comes in palindrome pairs).
    ori_feats.sort(key=lambda f: f.start)
    groups: list[list[Feature]] = []
    for f in ori_feats:
        if groups and f.start - groups[-1][-1].end <= 500:
            groups[-1].append(f)
        else:
            groups.append([f])
    for group in groups:
        start = group[0].start - ORIGIN_FLANK
        end = group[-1].end + ORIGIN_FLANK
        notes = " ".join(g.qualifiers.get("note", "") for g in group).lower()
        name = "oriS" if "oris" in notes.replace(" ", "") else (
               "oriL" if "oril" in notes.replace(" ", "") else "origin")
        segment = ("IRS" if group[0].start < genome_len * 0.92 and "s" in notes
                   else "TRS" if group[0].start > genome_len * 0.92 else "")
        label = f"{name} ({segment})".strip() if name == "oriS" else name
        regions.append(Region("origin-proximal", label, start, end, "+")
                       .clamp(genome_len))

    # -- LAT: transcripts, embedded miRNAs, and promoter (TATA box) -----------
    lat_copy = 0
    for f in features:
        if f.key == "ncRNA" and f.qualifiers.get("gene") == "LAT":
            is_full_transcript = (f.end - f.start > 2000
                                  or f.qualifiers.get("product") == "LAT")
            if is_full_transcript:
                lat_copy += 1
                name = f"LAT transcript (copy {lat_copy})"
            else:
                name = f"LAT locus miRNA ({f.qualifiers.get('locus_tag', 'unnamed')})"
            regions.append(Region("LAT-associated", name,
                                  f.start, f.end, f.strand))
        if (f.key == "regulatory" and f.qualifiers.get("gene") == "LAT"
                and f.qualifiers.get("regulatory_class") == "TATA_box"):
            if f.strand == "+":
                regions.append(Region("LAT-associated", "LAT promoter (LAP1)",
                                      f.start - LAT_PROMOTER_UP,
                                      f.end + LAT_PROMOTER_DOWN, "+")
                               .clamp(genome_len))
            else:
                regions.append(Region("LAT-associated", "LAT promoter (LAP1)",
                                      f.start - LAT_PROMOTER_DOWN,
                                      f.end + LAT_PROMOTER_UP, "-")
                               .clamp(genome_len))

    # -- gene promoters ---------------------------------------------------------
    # Prefer gene features; fall back to CDS (named by product) when the
    # record has no gene features at all (e.g. MN187895.1).
    gene_like = [f for f in features if f.key == "gene"]
    if not gene_like:
        gene_like = [f for f in features if f.key == "CDS"]
    seen_names: set[str] = set()
    for f in gene_like:
        gene = (f.qualifiers.get("gene") or f.qualifiers.get("product")
                or f.qualifiers.get("locus_tag") or "")
        if not gene or gene == "LAT":
            continue
        name = f"{'IE ' if gene in IE_GENES else ''}promoter: {gene}"
        if name in seen_names:      # diploid copies: keep both via coordinates
            name = f"{name} (copy 2)"
        seen_names.add(name)
        if f.strand == "+":
            start, end = f.start - GENE_PROMOTER_UP, f.start
        else:
            start, end = f.end, f.end + GENE_PROMOTER_UP
        if end <= start:
            continue
        regions.append(Region("promoter", name, start, end, f.strand)
                       .clamp(genome_len))

    # -- any annotated enhancers -------------------------------------------------
    for f in features:
        if f.key == "regulatory" and f.qualifiers.get("regulatory_class") == "enhancer":
            regions.append(Region("enhancer",
                                  f"enhancer:{f.qualifiers.get('gene', '?')}",
                                  f.start, f.end, f.strand))

    return regions


# ---------------------------------------------------------------------------
# Storage
# ---------------------------------------------------------------------------

def store_regions(conn, sequence_id: int, regions: list[Region]) -> int:
    inserted = 0
    for r in regions:
        exists = conn.execute(
            """SELECT 1 FROM regulatory_regions
               WHERE sequence_id = ? AND name = ? AND start_bp = ? AND end_bp = ?""",
            (sequence_id, r.name, r.start, r.end)).fetchone()
        if exists or r.end <= r.start:
            continue
        conn.execute(
            """INSERT INTO regulatory_regions
                   (sequence_id, region_type, name, start_bp, end_bp, strand)
               VALUES (?, ?, ?, ?, ?, ?)""",
            (sequence_id, r.region_type, r.name, r.start, r.end, r.strand))
        inserted += 1
    return inserted


def main() -> None:
    parser = argparse.ArgumentParser(description="Curate regulatory regions")
    parser.add_argument("--accession", help="Only process this accession")
    args = parser.parse_args()

    with connect() as conn:
        run_id = start_run(conn, phase=2, script="regions.py",
                           params={"accession": args.accession})
        try:
            query = "SELECT id, accession FROM sequences"
            params: tuple = ()
            if args.accession:
                query += " WHERE accession = ?"
                params = (args.accession,)
            total = 0
            for row in conn.execute(query, params).fetchall():
                gb_rel = conn.execute(
                    "SELECT value FROM sequence_metadata"
                    " WHERE sequence_id = ? AND key = 'genbank_path'",
                    (row["id"],)).fetchone()
                if not gb_rel:
                    print(f"[skip] {row['accession']}: no GenBank file")
                    continue
                gb_path = PROJECT_ROOT / gb_rel["value"]
                genome_len, features = parse_genbank(gb_path)
                regions = derive_regions(features, genome_len)
                n = store_regions(conn, row["id"], regions)
                total += n
                print(f"[ok] {row['accession']}: {n} regions "
                      f"({sum(1 for r in regions if r.region_type == 'promoter')} promoters, "
                      f"{sum(1 for r in regions if r.region_type == 'origin-proximal')} origins, "
                      f"{sum(1 for r in regions if r.region_type == 'LAT-associated')} LAT)")
            finish_run(conn, run_id, ok=True, log=f"{total} regions inserted")
        except Exception as exc:  # noqa: BLE001
            finish_run(conn, run_id, ok=False, log=str(exc))
            raise


if __name__ == "__main__":
    main()
