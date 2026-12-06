"""Phase 4 — score candidate designs on the five ranking dimensions.

What is real vs placeholder is explicit in the method tags:

  human_offtarget       REAL — hg38 24-mer bloom screen of the design itself
                        (value = fraction of design k-mers present in human;
                        higher = worse)
  hsv_repression        REAL PROXY — stage weight x recognition-sequence
                        conservation: fraction of the design's 24-mers present
                        in every HSV-2 isolate genome (min across isolates).
                        Directly measures "the lock recognises all isolates".
  escape_probability    PARAMETRIC — per-lock baseline from escape_simulations
                        scaled down for highly conserved designs
  neuronal_toxicity     PRIOR — flat 0.1; no sequence-based predictor exists
                        for 120 bp DNA. Held for structure; drives no ranking.
  manufacturability     HEURISTIC — length/GC/homopolymer synthesis penalty

Each row's method tag says which; rank.py treats them uniformly but the
dossier must report the tags.
"""

from __future__ import annotations

import argparse
import json
import re

from .db import PROJECT_ROOT, connect, finish_run, start_run
from .human_screen import BLOOM_PATH, BloomFilter, canonical_kmers
from .scoring import read_fasta

STAGE_WEIGHT = {"initiation": 1.0, "amplification": 0.9, "cascade": 0.8}

LOCK_NAME_BY_REGION = {
    "IE promoter: RL2": "ICP0 (RL2) promoter",
    "IE promoter: RL2 (copy 2)": "ICP0 (RL2) promoter",
    "IE promoter: RS1": "ICP4 (RS1) promoter + oriS",
    "IE promoter: RS1 (copy 2)": "ICP4 (RS1) promoter + oriS",
    "oriS (IRS)": "ICP4 (RS1) promoter + oriS",
    "oriS (TRS)": "ICP4 (RS1) promoter + oriS",
    "IE promoter: UL54": "ICP27 (UL54) promoter",
}


def offtarget_score(seq: str, bf: BloomFilter) -> tuple[float, dict]:
    kmers = list(canonical_kmers(seq))
    hits = sum(1 for k in kmers if k in bf)
    frac = hits / len(kmers) if kmers else 0.0
    return frac, {"k": 24, "total": len(kmers), "human_hits": hits}


def isolate_kmer_conservation(seq: str, isolate_genomes: dict[str, set]) -> dict:
    """Fraction of the design's 24-mers present in each isolate; min is the
    value that matters (the lock must recognise the worst isolate)."""
    kmers = set(canonical_kmers(seq))
    per_iso = {iso: len(kmers & kset) / len(kmers) if kmers else 0.0
               for iso, kset in isolate_genomes.items()}
    return {"per_isolate": {k: round(v, 4) for k, v in per_iso.items()},
            "min": min(per_iso.values()) if per_iso else 0.0}


def manufacturability(seq: str) -> tuple[float, dict]:
    gc = (seq.count("G") + seq.count("C")) / len(seq)
    homopoly = max((len(m.group(0)) for m in re.finditer(r"(.)\1*", seq)),
                   default=0)
    score = 1.0
    if len(seq) > 300:
        score -= 0.2
    if gc > 0.75 or gc < 0.35:
        score -= 0.3                       # HSV is GC-rich; real penalty
    elif gc > 0.68:
        score -= 0.1
    if homopoly >= 6:
        score -= 0.2
    return max(0.0, score), {"length": len(seq), "gc": round(gc, 3),
                             "longest_homopolymer": homopoly}


def main() -> None:
    parser = argparse.ArgumentParser(description="Score candidate designs")
    args = parser.parse_args()

    bf = BloomFilter.load(BLOOM_PATH)

    with connect() as conn:
        run_id = start_run(conn, phase=4, script="design_scoring.py", params={})
        try:
            # HSV-2 isolate genome k-mer sets (recognition conservation).
            isolate_genomes: dict[str, set] = {}
            for row in conn.execute(
                    "SELECT isolate, seq_path FROM sequences"
                    " WHERE species = 'HSV-2'"):
                genome = read_fasta(PROJECT_ROOT / row["seq_path"])
                isolate_genomes[row["isolate"] or row["seq_path"]] = set(
                    canonical_kmers(genome))

            designs = conn.execute(
                """SELECT d.id, d.name, d.sequence, r.name AS region_name,
                          r.lock_stage
                   FROM designs d
                   JOIN regulatory_regions r ON r.id = d.target_region_id"""
            ).fetchall()

            for d in designs:
                seq = d["sequence"]
                scores: list[tuple[str, float, str, dict]] = []

                ot, ot_det = offtarget_score(seq, bf)
                scores.append(("human_offtarget", ot, "hg38-k24-bloom", ot_det))

                cons = isolate_kmer_conservation(seq, isolate_genomes)
                stage_w = STAGE_WEIGHT.get(d["lock_stage"], 0.7)
                scores.append(("hsv_repression", stage_w * cons["min"],
                               "proxy-v1",
                               {"stage_weight": stage_w, **cons}))

                lock = LOCK_NAME_BY_REGION.get(d["region_name"])
                base = None
                if lock:
                    row = conn.execute(
                        """SELECT p_functional_escape FROM escape_simulations
                           WHERE target_name = ? AND scenario = 'snv_one_copy'
                             AND method = 'parametric-v1'""",
                        (lock,)).fetchone()
                    base = row["p_functional_escape"] if row else None
                if base is not None:
                    esc = base * (2.0 - cons["min"])   # conserved -> less escape
                    scores.append(("escape_probability", esc,
                                   "escape-parametric-v1",
                                   {"lock": lock, "base": base,
                                    "conservation_min": cons["min"]}))

                scores.append(("neuronal_toxicity", 0.1, "prior-v1",
                               {"note": "flat prior; no sequence-based "
                                        "predictor for short DNA"}))

                mfg, mfg_det = manufacturability(seq)
                scores.append(("manufacturability", mfg, "heuristic-v1",
                               mfg_det))

                for dim, value, method, detail in scores:
                    conn.execute(
                        """INSERT INTO design_scores
                               (design_id, dimension, value, method, detail)
                           VALUES (?, ?, ?, ?, ?)
                           ON CONFLICT(design_id, dimension, method)
                           DO UPDATE SET value = excluded.value,
                                         detail = excluded.detail,
                                         scored_at = datetime('now')""",
                        (d["id"], dim, value, method, json.dumps(detail)))
                print(f"[ok] {d['name']}: " + ", ".join(
                    f"{dim}={v:.4f}" for dim, v, _, _ in scores))
            finish_run(conn, run_id, ok=True, log=f"{len(designs)} designs")
        except Exception as exc:  # noqa: BLE001
            finish_run(conn, run_id, ok=False, log=str(exc))
            raise


if __name__ == "__main__":
    main()
