"""Phase 2 — master-switch scoring of regulatory regions.

For every promoter, enhancer, origin-proximal and LAT-associated region in
regulatory_regions, computes the four target metrics and writes them to
region_scores:

  evo2_lytic_effect       EVO 2 likelihood drop when the region is ablated,
                          evaluated in the context of adjacent lytic genes
  conservation_hsv2       cross-isolate conservation (alignment identity)
  conservation_hsv1_hsv2  HSV-1<->HSV-2 orthologue conservation
  human_motif_distance    genomic distance score vs. nearest similar human
                          motif (higher = less human-like = safer target)

The ideal master switch: conserved within HSV-2, required for reactivation,
and maximally unlike the human genome.
"""

from __future__ import annotations

import argparse

from .db import PROJECT_ROOT, connect, finish_run, start_run
from .evo2_client import DryRunClient, Evo2Client

# Metric ownership: scoring.py writes evo2_lytic_effect; conservation.py
# writes conservation_*; human_screen.py writes human_motif_distance.
METRICS = ("evo2_lytic_effect",)


def read_fasta(path) -> str:
    from pathlib import Path
    lines = Path(path).read_text().splitlines()
    return "".join(l for l in lines if not l.startswith(">")).upper()


def extract_region(seq: str, start: int, end: int, strand: str) -> str:
    sub = seq[start:end]
    if strand == "-":
        comp = str.maketrans("ACGT", "TGCA")
        sub = sub.translate(comp)[::-1]
    return sub


def score_region(client: Evo2Client, region_seq: str) -> dict[str, float]:
    """EVO 2 lytic-effect score for one region.

    Only the EVO 2 metric lives here — conservation comes from
    conservation.py and human distance from human_screen.py. Writing
    placeholder zeros for other metrics would fabricate absent data
    (e.g. '0.0 cross-species conservation' is a false negative claim).
    """
    ll = client.score_sequence(region_seq)
    return {"evo2_lytic_effect": ll}  # TODO: ablation-in-context scoring


def store_scores(conn, region_id: int, scores: dict[str, float], method: str) -> None:
    for metric, value in scores.items():
        conn.execute(
            """INSERT INTO region_scores (region_id, metric, value, method, model_version)
               VALUES (?, ?, ?, ?, ?)
               ON CONFLICT(region_id, metric, method)
               DO UPDATE SET value = excluded.value,
                             scored_at = datetime('now')""",
            (region_id, metric, value, method, client_model_version(method)),
        )


def client_model_version(method: str) -> str:
    return "dryrun" if "dryrun" in method else method


def main() -> None:
    parser = argparse.ArgumentParser(description="Score regulatory regions with EVO 2")
    parser.add_argument("--dry-run", action="store_true",
                        help="Use the deterministic stand-in client (no GPU)")
    args = parser.parse_args()

    client: Evo2Client = DryRunClient() if args.dry_run else Evo2Client()
    client.load()
    method = "evo2-dryrun" if args.dry_run else client.model_name

    with connect() as conn:
        run_id = start_run(conn, phase=2, script="scoring.py",
                           params={"dry_run": args.dry_run})
        try:
            regions = conn.execute(
                """SELECT r.id, r.start_bp, r.end_bp, r.strand, s.seq_path
                   FROM regulatory_regions r JOIN sequences s ON s.id = r.sequence_id"""
            ).fetchall()
            genome_cache: dict[str, str] = {}
            for region in regions:
                if region["seq_path"] not in genome_cache:
                    genome_cache[region["seq_path"]] = read_fasta(
                        PROJECT_ROOT / region["seq_path"])
                genome = genome_cache[region["seq_path"]]
                region_seq = extract_region(genome, region["start_bp"],
                                            region["end_bp"], region["strand"])
                scores = score_region(client, region_seq)
                store_scores(conn, region["id"], scores, method)
                print(f"[ok] region {region['id']}: {scores}")
            finish_run(conn, run_id, ok=True)
        except Exception as exc:  # noqa: BLE001
            finish_run(conn, run_id, ok=False, log=str(exc))
            raise


if __name__ == "__main__":
    main()
