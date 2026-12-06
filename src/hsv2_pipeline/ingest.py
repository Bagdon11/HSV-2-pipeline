"""Phase 1 — build the labelled HSV-2 latent-state dataset.

Config-driven: every accession in config/accessions.yaml is fetched from NCBI
(both FASTA and GenBank flatfile, the latter carrying feature coordinates for
Phase 2), and registered with metadata harvested from the GenBank record.

Label semantics: a state label is a property of the *strain/sample*, not the
raw sequence. Labels are only set where there is documented evidence (lab
strain history, engineered mutations); circulating isolates are 'wildtype'
and anything unverifiable stays 'unknown'. Evidence strings live in
config/accessions.yaml and land in sequence_metadata.
"""

from __future__ import annotations

import argparse
import re
import urllib.request
from pathlib import Path

import yaml

from .db import PROJECT_ROOT, connect, finish_run, start_run

CONFIG_PATH = PROJECT_ROOT / "config" / "accessions.yaml"
RAW_DIR = PROJECT_ROOT / "data" / "raw"

EFETCH = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    "?db=nuccore&id={accession}&rettype={rettype}&retmode=text"
)

# GenBank source-feature qualifiers worth keeping as metadata.
METADATA_QUALIFIERS = ("strain", "isolate", "isolation_source", "host",
                       "country", "collection_date", "cell_line", "note")


def fetch(accession: str, rettype: str, out_dir: Path = RAW_DIR) -> Path:
    ext = "fasta" if rettype == "fasta" else "gb"
    out_path = out_dir / f"{accession}.{ext}"
    if out_path.exists():
        return out_path
    out_dir.mkdir(parents=True, exist_ok=True)
    url = EFETCH.format(accession=accession, rettype=rettype)
    with urllib.request.urlopen(url, timeout=120) as resp:
        text = resp.read().decode("utf-8")
    if not text.startswith(">") and "LOCUS" not in text[:200]:
        raise RuntimeError(f"Unexpected response for {accession} ({rettype}): {text[:120]!r}")
    out_path.write_text(text, encoding="utf-8")
    return out_path


def fasta_stats(fasta_path: Path) -> tuple[int, float]:
    seq = "".join(
        line.strip()
        for line in fasta_path.read_text().splitlines()
        if not line.startswith(">")
    ).upper()
    gc = (seq.count("G") + seq.count("C")) / len(seq) if seq else 0.0
    return len(seq), gc


def parse_genbank_metadata(gb_path: Path) -> dict[str, str]:
    """Pull source-feature qualifiers out of a GenBank flatfile."""
    text = gb_path.read_text(encoding="utf-8", errors="replace")
    # Limit to the source feature block to avoid picking up gene qualifiers.
    m = re.search(r"\n {5}source {10}.*?qualifier.*?(?=\n {5}\S)", text, re.S)
    block = m.group(0) if m else text[:5000]
    meta: dict[str, str] = {}
    for qual in METADATA_QUALIFIERS:
        qm = re.search(rf'/{qual}="([^"]+)"', block, re.S)
        if qm:
            meta[qual] = re.sub(r"\s+", " ", qm.group(1)).strip()
    org = re.search(r"ORGANISM\s+(.+)", text)
    if org:
        meta["organism"] = org.group(1).strip()
    return meta


def register_sequence(conn, entry: dict, fasta_path: Path, gb_path: Path) -> None:
    length, gc = fasta_stats(fasta_path)
    conn.execute(
        """INSERT INTO sequences (accession, species, isolate, state_label,
                                  length_bp, gc_fraction, seq_path, source, notes)
           VALUES (?, ?, ?, ?, ?, ?, ?, 'NCBI', ?)
           ON CONFLICT(accession) DO UPDATE SET
               species     = excluded.species,
               isolate     = excluded.isolate,
               state_label = excluded.state_label,
               length_bp   = excluded.length_bp,
               gc_fraction = excluded.gc_fraction,
               seq_path    = excluded.seq_path,
               notes       = excluded.notes""",
        (entry["accession"], entry["species"], entry.get("isolate"),
         entry.get("state_label", "unknown"), length, gc,
         str(fasta_path.relative_to(PROJECT_ROOT)), entry.get("notes")),
    )
    seq_id = conn.execute(
        "SELECT id FROM sequences WHERE accession = ?",
        (entry["accession"],)).fetchone()["id"]

    if entry.get("evidence"):
        conn.execute(
            "INSERT OR REPLACE INTO sequence_metadata (sequence_id, key, value)"
            " VALUES (?, 'label_evidence', ?)", (seq_id, entry["evidence"]))
    if entry.get("pmids"):
        import json as _json
        conn.execute(
            "INSERT OR REPLACE INTO sequence_metadata (sequence_id, key, value)"
            " VALUES (?, 'literature_pmids', ?)",
            (seq_id, _json.dumps([str(p) for p in entry["pmids"]])))
    conn.execute(
        "INSERT OR REPLACE INTO sequence_metadata (sequence_id, key, value)"
        " VALUES (?, 'genbank_path', ?)",
        (seq_id, str(gb_path.relative_to(PROJECT_ROOT))))
    for key, value in parse_genbank_metadata(gb_path).items():
        conn.execute(
            "INSERT OR REPLACE INTO sequence_metadata (sequence_id, key, value)"
            " VALUES (?, ?, ?)", (seq_id, key, value))


def load_config(path: Path = CONFIG_PATH) -> list[dict]:
    cfg = yaml.safe_load(path.read_text(encoding="utf-8"))
    entries: list[dict] = []
    for section in ("references", "extra_isolates"):
        for entry in cfg.get(section) or []:
            entries.append(entry)
    return entries


def main() -> None:
    parser = argparse.ArgumentParser(description="Ingest HSV genomes into the platform")
    parser.add_argument("--accession", action="append",
                        help="Ad-hoc extra accession (repeatable), labelled 'unknown'")
    args = parser.parse_args()

    entries = load_config()
    for acc in args.accession or []:
        entries.append({"accession": acc, "species": "HSV-2", "state_label": "unknown"})

    with connect() as conn:
        run_id = start_run(conn, phase=1, script="ingest.py",
                           params={"accessions": [e["accession"] for e in entries]})
        try:
            for entry in entries:
                acc = entry["accession"]
                fasta = fetch(acc, "fasta")
                gb = fetch(acc, "gb")
                register_sequence(conn, entry, fasta, gb)
                print(f"[ok] {acc} ({entry['species']} "
                      f"{entry.get('isolate') or ''}, {entry.get('state_label', 'unknown')})")
            finish_run(conn, run_id, ok=True,
                       log=f"{len(entries)} accessions processed")
        except Exception as exc:  # noqa: BLE001 - record failure then re-raise
            finish_run(conn, run_id, ok=False, log=str(exc))
            raise


if __name__ == "__main__":
    main()
