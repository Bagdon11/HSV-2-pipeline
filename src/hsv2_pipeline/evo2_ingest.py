"""Ingest EVO 2 real-model scores from data/processed/evo2_scores.jsonl
(produced by scripts/evo2_score_regions.py in WSL) into region_scores.

Metrics written (method='evo2_1b_base'):
  evo2_ll         per-base log-likelihood of the region
  evo2_ablation   promoter ablation delta (downstream-gene context)
"""

from __future__ import annotations

import json
from pathlib import Path

from .db import PROJECT_ROOT, connect, finish_run, start_run

import argparse

DEFAULT_JSONL = PROJECT_ROOT / "data" / "processed" / "evo2_scores.jsonl"
DEFAULT_METHOD = "evo2_1b_base"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--jsonl", type=Path, default=DEFAULT_JSONL)
    ap.add_argument("--method", default=DEFAULT_METHOD,
                    help="method tag, e.g. evo2_7b for cloud results")
    args = ap.parse_args()
    JSONL = args.jsonl
    METHOD = args.method
    if not JSONL.exists():
        raise SystemExit(f"missing {JSONL} — run the WSL/cloud scorer first")
    rows = []
    for line in JSONL.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            rows.append(json.loads(line))
        except json.JSONDecodeError:
            continue  # progress-bar junk

    with connect() as conn:
        run_id = start_run(conn, phase=2, script="evo2_ingest.py",
                           params={"source": str(JSONL), "n": len(rows)})
        try:
            n = 0
            for row in rows:
                if "region_id" not in row:
                    continue
                conn.execute(
                    """INSERT INTO region_scores (region_id, metric, value, method, model_version)
                       VALUES (?, 'evo2_ll', ?, ?, ?)
                       ON CONFLICT(region_id, metric, method)
                       DO UPDATE SET value=excluded.value, scored_at=datetime('now')""",
                    (row["region_id"], row["ll"], METHOD, METHOD))
                if row.get("ablation") is not None:
                    conn.execute(
                        """INSERT INTO region_scores (region_id, metric, value, method, model_version)
                           VALUES (?, 'evo2_ablation', ?, ?, ?)
                           ON CONFLICT(region_id, metric, method)
                           DO UPDATE SET value=excluded.value, scored_at=datetime('now')""",
                        (row["region_id"], row["ablation"], METHOD, METHOD))
                n += 1
            finish_run(conn, run_id, ok=True, log=f"{n} regions")
            print(f"[ok] ingested {n} regions from {METHOD}")
        except Exception as exc:  # noqa: BLE001
            finish_run(conn, run_id, ok=False, log=str(exc))
            raise


if __name__ == "__main__":
    main()
