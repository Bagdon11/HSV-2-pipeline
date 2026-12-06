"""Phase 2e — chromatin concordance for candidate lock windows.

For each lock window: does the host's reactivation-restricted state (IFNα-
conditioned latency) deposit H3K9me3 there, above mock-treated latency and
above IgG background?

    concordance = (IFN - mock) / (IFN + eps)      after IgG subtraction

Also computed:
  - replicate consistency (per-replicate IFN-mock deltas: same sign, min/max)
  - distance from window centre to nearest IFN H3K9me3 peak summit
  - ATRX / H3K27me3: NOT AVAILABLE in GSE306427 (IgG + H3K9me3 only) —
    recorded as absent, not proxied.

Coordinates: HG52 regions are aligned onto the study's strain F genome
(KX946970.1) with the seeded aligner (99%+ identity for conserved loci).
Strain caveat: chromatin data is HSV-1/mouse; concordance is supporting
evidence, not proof, for HSV-2.

Scores land in region_scores as metric 'chromatin_concordance'
(method 'GSE306427-h3k9me3'); the advancement tier (primary vs backup)
is stored as metric 'advancement_tier'.
"""

from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path

from .conservation import GenomeIndex, best_local_hit, make_aligner
from .db import PROJECT_ROOT, connect, finish_run, start_run
from .scoring import extract_region, read_fasta

EPS = 0.05
METHOD = "GSE306427-h3k9me3"
STRAIN_F_FASTA = PROJECT_ROOT / "data" / "reference" / "KX946970.1.fasta"
TRACK_DIR = PROJECT_ROOT / "data" / "reference" / "GSE306427"

# (file, mark, condition, replicate)
TRACKS = [
    ("GSM9199172_A_trim.rmdup.scale.bedgraph.gz", "IgG", "mock", 1),
    ("GSM9199173_B_trim.rmdup.scale.bedgraph.gz", "IgG", "ifn", 1),
    ("GSM9199174_C_trim_scale.bedgraph.gz", "H3K9me3", "mock", 1),
    ("GSM9199175_D_trim_scale.bedgraph.gz", "H3K9me3", "ifn", 1),
    ("GSM9199176_I_trim.rmdup.scale.bedgraph.gz", "IgG", "mock", 2),
    ("GSM9199177_J_trim.rmdup.scale.bedgraph.gz", "IgG", "ifn", 2),
    ("GSM9199178_K_trim_scale.bedgraph.gz", "H3K9me3", "mock", 2),
    ("GSM9199179_L_trim_scale.bedgraph.gz", "H3K9me3", "ifn", 2),
]

# Verified strain-F windows, routed via HSV-1 strain 17 (same species,
# 0.992-0.998 identity) instead of direct HG52->F cross-species alignment,
# which lands ~100 bp off in divergent promoters. LAP1 has no F mapping
# (too divergent) and is honestly unscored.
VERIFIED_STRAIN_F_WINDOWS = {
    "oriL": (62802, 63445),
    "oriS (IRS)": (132149, 132693),
    "oriS (TRS)": (146179, 146723),
    "IE promoter: RL2": (1261, 1761),
    "IE promoter: RL2 (copy 2)": (1261, 1761),
    "IE promoter: RS1": (146493, 146992),
    "IE promoter: RS1 (copy 2)": (146493, 146992),
    "IE promoter: UL54": (113667, 114167),
    "LAT transcript (copy 1)": (118712, 126490),
    "LAT transcript (copy 2)": (118712, 126490),
}

# Advancement gates (user-specified): primary tier must clear all four.
GATE_CONS_HSV2 = 0.97       # high within-HSV-2 conservation
GATE_HDIST = 0.97           # low human-genome similarity
GATE_CONCORDANCE = 0.3      # IFN-induced H3K9me3 above mock + IgG
GATE_IGG_MAX = 2.0          # window IgG background must not be 'sticky'
# 'predicted reactivation relevance' = target_class='lock' (stage model)
# Tier 1 additionally requires replicate-consistent chromatin signal.
# Everything lock-classed that fails a gate stays as a tier-2 backup.


def load_track(path: Path) -> list[tuple[int, int, float]]:
    iv = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            _, s, e, v = line.split("\t")
            iv.append((int(s), int(e), float(v)))
    return iv


def genome_mean(track) -> float:
    tot = sum(v * (e - s) for s, e, v in track)
    cov = sum(e - s for s, e, v in track)
    return tot / cov if cov else 1.0


def mean_signal(track, lo: int, hi: int, norm: float = 1.0) -> float:
    """Mean signal in [lo, hi), normalized by the track's genome-wide mean
    (library-size/antibody-efficiency correction)."""
    tot = cov = 0
    for s, e, v in track:
        ov = min(e, hi) - max(s, lo)
        if ov > 0:
            tot += v * ov
            cov += ov
    return (tot / cov) / norm if cov else 0.0


def peak_summits(track: list[tuple[int, int, float]],
                 min_height: float) -> list[int]:
    """Local maxima (interval midpoints) above min_height."""
    summits = []
    for i in range(1, len(track) - 1):
        if (track[i][2] >= min_height
                and track[i][2] > track[i - 1][2]
                and track[i][2] >= track[i + 1][2]):
            summits.append((track[i][0] + track[i][1]) // 2)
    return summits


def concordance_for_window(tracks: dict[tuple, list], lo: int, hi: int,
                           summits: list[int]) -> dict:
    """Full concordance record for one window on strain F coordinates.

    Method decision (2026-11-02): window-level IgG *subtraction* is unstable
    with these small, unevenly scaled tracks (IgG hits 4.5x genome mean at
    sticky loci, zeroing real signal). So: H3K9me3 tracks are genome-mean
    normalized and compared directly; IgG is reported as a background flag
    (igg_max_norm) instead of subtracted.
    """
    def sig(mark, cond, rep):
        tr = tracks[(mark, cond, rep)]
        return mean_signal(tr, lo, hi, norm=genome_mean(tr))

    mock = [sig("H3K9me3", "mock", r) for r in (1, 2)]
    ifn = [sig("H3K9me3", "ifn", r) for r in (1, 2)]
    igg = max(sig("IgG", c, r) for c in ("mock", "ifn") for r in (1, 2))
    mock_m = sum(mock) / 2
    ifn_m = sum(ifn) / 2
    conc = (ifn_m - mock_m) / (ifn_m + EPS)

    deltas = [i - m for i, m in zip(ifn, mock)]
    rep_consistent = all(d > 0 for d in deltas) or all(d < 0 for d in deltas)
    rep_min_max = (min(deltas) / max(deltas)) if max(deltas) > 0 else None

    centre = (lo + hi) // 2
    summit_dist = (min(abs(centre - s) for s in summits)
                   if summits else None)

    return {
        "concordance": round(conc, 4),
        "ifn_h3k9me3": round(ifn_m, 4),
        "mock_h3k9me3": round(mock_m, 4),
        "ifn_per_rep": [round(x, 4) for x in ifn],
        "mock_per_rep": [round(x, 4) for x in mock],
        "igg_max_norm": round(igg, 4),          # background flag, >1 = sticky
        "replicate_consistent": rep_consistent,
        "replicate_delta_min_max": (round(rep_min_max, 3)
                                    if rep_min_max is not None else None),
        "nearest_summit_bp": summit_dist,
        "atrx_available": False,
        "h3k27me3_available": False,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Chromatin concordance scoring")
    parser.add_argument("--gate", action="store_true",
                        help="also compute advancement tiers")
    args = parser.parse_args()

    aligner = make_aligner()
    strain_f = read_fasta(STRAIN_F_FASTA)
    idx_f = GenomeIndex(strain_f)
    tracks = {(m, c, r): load_track(TRACK_DIR / f) for f, m, c, r in TRACKS}

    # Summits from pooled IFN H3K9me3 (threshold: 2x its genome-wide mean).
    ifn_pool = sorted(tracks[("H3K9me3", "ifn", 1)] + tracks[("H3K9me3", "ifn", 2)])
    gmean = sum(v * (e - s) for s, e, v in ifn_pool) / sum(e - s for s, e, v in ifn_pool)
    summits = peak_summits(ifn_pool, min_height=2 * gmean)
    print(f"[ok] {len(summits)} IFN H3K9me3 summits (genome mean {gmean:.3f})")

    with connect() as conn:
        run_id = start_run(conn, phase=2, script="chromatin.py",
                           params={"method": METHOD, "eps": EPS,
                                   "gate": args.gate})
        try:
            hg52 = read_fasta(PROJECT_ROOT / "data/raw/NC_001798.2.fasta")
            regions = conn.execute(
                """SELECT r.id, r.name, r.start_bp, r.end_bp, r.strand,
                          r.target_class
                   FROM regulatory_regions r JOIN sequences s
                     ON s.id = r.sequence_id
                   WHERE s.accession = 'NC_001798.2'
                     AND (r.target_class IN ('lock', 'excluded')
                          OR r.name LIKE 'IE promoter%')""").fetchall()
            for region in regions:
                name = region["name"]
                if name in VERIFIED_STRAIN_F_WINDOWS:
                    lo, hi = VERIFIED_STRAIN_F_WINDOWS[name]
                    mapping = {"route": "via strain 17", "window": [lo, hi]}
                else:
                    seq = extract_region(hg52, region["start_bp"],
                                         region["end_bp"], region["strand"])
                    hit = best_local_hit(aligner, seq, strain_f, idx_f)
                    if hit is None or hit[3] < 0.7:
                        print(f"[skip] {name}: no strain-F mapping")
                        continue
                    lo, hi = int(hit[0]), int(hit[1])
                    mapping = {"route": "direct", "window": [lo, hi],
                               "identity": round(float(hit[3]), 4)}
                rec = concordance_for_window(tracks, lo, hi, summits)
                rec["strain_f_mapping"] = mapping
                conn.execute(
                    """INSERT INTO region_scores
                           (region_id, metric, value, method, detail)
                       VALUES (?, 'chromatin_concordance', ?, ?, ?)
                       ON CONFLICT(region_id, metric, method)
                       DO UPDATE SET value = excluded.value,
                                     detail = excluded.detail,
                                     scored_at = datetime('now')""",
                    (region["id"], rec["concordance"], METHOD, json.dumps(rec)))
                print(f"[ok] {region['name']:30} concordance={rec['concordance']:+.3f}"
                      f" (IFN {rec['ifn_h3k9me3']:.3f} vs mock {rec['mock_h3k9me3']:.3f},"
                      f" summit {rec['nearest_summit_bp']} bp)")
            if args.gate:
                compute_tiers(conn)
            finish_run(conn, run_id, ok=True)
        except Exception as exc:  # noqa: BLE001
            finish_run(conn, run_id, ok=False, log=str(exc))
            raise


ATRX_JSON = PROJECT_ROOT / "data" / "reference" / "GSE293672" / "atrx_scores.json"
ATRX_METHOD = "GSE293672-atrx-chip"

# ATRX scores are computed on the Baines-lab repeat-deleted HSV-1F build
# (scripts/score_atrx.py, WSL) and mapped back to HG52 regions by name.
# Both repeat copies receive the single-copy-build value.
ATRX_REGION_NAMES = {
    "oriL": ["oriL"],
    "oriS": ["oriS (IRS)", "oriS (TRS)"],
    "ICP0 (RL2) promoter": ["IE promoter: RL2", "IE promoter: RL2 (copy 2)"],
    "ICP4 (RS1) promoter": ["IE promoter: RS1", "IE promoter: RS1 (copy 2)"],
    "ICP27 (UL54) promoter": ["IE promoter: UL54"],
    "LAT transcript": ["LAT transcript (copy 1)", "LAT transcript (copy 2)"],
}


def load_atrx_scores(conn, json_path: Path = ATRX_JSON) -> int:
    """Load ATRX log2-enrichment into region_scores for HG52 lock regions."""
    if not json_path.exists():
        return 0
    scores = json.loads(json_path.read_text())
    n = 0
    for locus, region_names in ATRX_REGION_NAMES.items():
        if locus not in scores:
            continue
        value = scores[locus]["atrx_vs_input_log2"]
        for name in region_names:
            row = conn.execute(
                """SELECT r.id FROM regulatory_regions r
                   JOIN sequences s ON s.id = r.sequence_id
                   WHERE s.accession = 'NC_001798.2' AND r.name = ?""",
                (name,)).fetchone()
            if row is None:
                continue
            conn.execute(
                """INSERT INTO region_scores
                       (region_id, metric, value, method, detail)
                   VALUES (?, 'atrx_enrichment', ?, ?, ?)
                   ON CONFLICT(region_id, metric, method)
                   DO UPDATE SET value = excluded.value,
                                 detail = excluded.detail,
                                 scored_at = datetime('now')""",
                (row["id"], value, ATRX_METHOD,
                 json.dumps({**scores[locus],
                             "context": "lytic 1.5hpi HEp-2, HSV-1F; ATRX role "
                                        "is context-dependent (see docs)"})))
            n += 1
    return n


def compute_tiers(conn) -> None:
    """Advancement gate: tier 1 clears all four criteria; tier 2 = backup."""
    rows = conn.execute(
        """SELECT r.id, r.target_class,
                  MAX(CASE WHEN rs.metric='conservation_hsv2' THEN rs.value END) cons,
                  MAX(CASE WHEN rs.metric='human_motif_distance'
                            AND rs.method='hg38-k24-bloom' THEN rs.value END) hdist,
                  MAX(CASE WHEN rs.metric='chromatin_concordance'
                            AND rs.method='GSE306427-h3k9me3' THEN rs.value END) conc,
                  MAX(CASE WHEN rs.metric='chromatin_concordance'
                            AND rs.method='GSE306427-h3k9me3' THEN rs.detail END) conc_detail
           FROM regulatory_regions r
           JOIN sequences s ON s.id = r.sequence_id
           LEFT JOIN region_scores rs ON rs.region_id = r.id
           WHERE s.accession = 'NC_001798.2' AND r.target_class = 'lock'
           GROUP BY r.id""").fetchall()
    for row in rows:
        det = json.loads(row["conc_detail"]) if row["conc_detail"] else {}
        rep_ok = det.get("replicate_consistent", False)
        igg_ok = det.get("igg_max_norm", 99.0) <= GATE_IGG_MAX
        passes = (row["cons"] is not None and row["cons"] >= GATE_CONS_HSV2
                  and row["hdist"] is not None and row["hdist"] >= GATE_HDIST
                  and row["conc"] is not None and row["conc"] >= GATE_CONCORDANCE
                  and rep_ok and igg_ok)
        tier = 1 if passes else 2
        conn.execute(
            """INSERT INTO region_scores (region_id, metric, value, method, detail)
               VALUES (?, 'advancement_tier', ?, 'gate-v1', ?)
               ON CONFLICT(region_id, metric, method)
               DO UPDATE SET value = excluded.value, detail = excluded.detail,
                             scored_at = datetime('now')""",
            (row["id"], float(tier), json.dumps({
                "cons_hsv2": row["cons"], "hdist": row["hdist"],
                "concordance": row["conc"],
                "replicate_consistent": rep_ok, "igg_ok": igg_ok,
                "gates": {"cons": GATE_CONS_HSV2, "hdist": GATE_HDIST,
                          "concordance": GATE_CONCORDANCE,
                          "igg_max": GATE_IGG_MAX}})))
        name = conn.execute("SELECT name FROM regulatory_regions WHERE id = ?",
                            (row["id"],)).fetchone()["name"]
        print(f"[tier {tier}] {name}")


if __name__ == "__main__":
    main()
