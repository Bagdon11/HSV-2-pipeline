"""Ingest mutation-sensitivity scan results into escape-relevant metrics.

Reads data/processed/evo2_mscan.jsonl (from scripts/evo2_mutation_scan.py in
WSL) and computes per-lock-window summaries that inform escape_simulations:

  - constrained fraction: share of single-base variants whose |delta| exceeds
    a threshold (the model notices them) — a measured stand-in for the
    parametric f_tolerated
  - writes per-window summary to region_scores as metric 'evo2_mut_constraint'
    (method 'evo2-mscan-v1', model_version 'evo2_1b_base')
  - full per-position detail lands in a JSON blob (avoid 1700 rows/region)
"""

from __future__ import annotations

import json
import statistics
from collections import defaultdict
from pathlib import Path

from .db import PROJECT_ROOT, connect, finish_run, start_run

JSONL = PROJECT_ROOT / "data" / "processed" / "evo2_mscan.jsonl"
METHOD = "evo2-mscan-v1"
THRESHOLD = 0.01          # |delta| above which a variant counts as noticed


def main() -> None:
    if not JSONL.exists():
        raise SystemExit(f"missing {JSONL} — run scripts/run_mscan.sh first")

    per_target: dict[str, list[float]] = defaultdict(list)
    for line in JSONL.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            row = json.loads(line)
        except json.JSONDecodeError:
            continue
        if "delta" in row:
            per_target[row["target"]].append(row["delta"])

    with connect() as conn:
        run_id = start_run(conn, phase=2, script="mscan_ingest.py",
                           params={"n_targets": len(per_target)})
        try:
            for target, deltas in per_target.items():
                rid = conn.execute(
                    """SELECT r.id FROM regulatory_regions r
                       JOIN sequences s ON s.id = r.sequence_id
                       WHERE s.accession='NC_001798.2' AND r.name=?""",
                    (target,)).fetchone()
                if rid is None:
                    continue
                absd = [abs(d) for d in deltas]
                constrained = sum(1 for d in absd if d > THRESHOLD) / len(absd)
                detail = {"n_variants": len(deltas),
                          "constrained_fraction": round(constrained, 4),
                          "median_abs_delta": round(statistics.median(absd), 5),
                          "max_abs_delta": round(max(absd), 5),
                          "threshold": THRESHOLD}
                conn.execute(
                    """INSERT INTO region_scores
                           (region_id, metric, value, method, model_version, detail)
                       VALUES (?, 'evo2_mut_constraint', ?, ?, 'evo2_1b_base', ?)
                       ON CONFLICT(region_id, metric, method)
                       DO UPDATE SET value=excluded.value, detail=excluded.detail,
                                     scored_at=datetime('now')""",
                    (rid["id"], constrained, METHOD, json.dumps(detail)))
                print(f"[ok] {target}: constrained fraction {constrained:.3f} "
                      f"({len(deltas)} variants)")
            finish_run(conn, run_id, ok=True)
        except Exception as exc:  # noqa: BLE001
            finish_run(conn, run_id, ok=False, log=str(exc))
            raise


if __name__ == "__main__":
    main()
