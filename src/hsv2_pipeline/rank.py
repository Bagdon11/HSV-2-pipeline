"""Phase 4 — score and rank candidate designs.

Five dimensions per design (written to design_scores):

  hsv_repression        predicted repression of the HSV target (higher better)
  human_offtarget       predicted off-target activity in the human genome
                        (higher = worse; inverted in the composite)
  neuronal_toxicity     predicted toxicity to sensory neurons (higher = worse)
  escape_probability    probability HSV escapes the lock by mutation
                        (higher = worse)
  manufacturability     delivery/synthesis feasibility (higher better)

Composite = weighted sum with the three risk dimensions inverted, then a
simple rank. Weights are stored with each ranking for reproducibility.
"""

from __future__ import annotations

import argparse
import json

from .db import connect, finish_run, start_run

DIMENSIONS = (
    "hsv_repression",
    "human_offtarget",
    "neuronal_toxicity",
    "escape_probability",
    "manufacturability",
)

# Dimensions where a higher value is *worse* and must be inverted.
RISK_DIMENSIONS = ("human_offtarget", "neuronal_toxicity", "escape_probability")

DEFAULT_WEIGHTS = {
    "hsv_repression": 1.0,
    "human_offtarget": 1.5,     # safety weighted above efficacy
    "neuronal_toxicity": 1.5,
    "escape_probability": 1.0,
    "manufacturability": 0.5,
}


def composite_score(scores: dict[str, float], weights: dict[str, float]) -> float:
    total = 0.0
    for dim, value in scores.items():
        w = weights.get(dim, 0.0)
        total += -w * value if dim in RISK_DIMENSIONS else w * value
    return total


def rank_designs(conn, weights: dict[str, float] | None = None) -> list[tuple[int, float]]:
    weights = weights or DEFAULT_WEIGHTS
    rows = conn.execute(
        """SELECT design_id, dimension, AVG(value) AS v
           FROM design_scores GROUP BY design_id, dimension"""
    ).fetchall()
    by_design: dict[int, dict[str, float]] = {}
    for row in rows:
        by_design.setdefault(row["design_id"], {})[row["dimension"]] = row["v"]

    composites = []
    for design_id, dims in by_design.items():
        if set(dims) < set(DIMENSIONS):
            continue  # only rank fully scored designs
        score = composite_score(dims, weights)
        conn.execute(
            "INSERT INTO rankings (design_id, composite, weights) VALUES (?, ?, ?)",
            (design_id, score, json.dumps(weights)),
        )
        composites.append((design_id, score))

    composites.sort(key=lambda t: t[1], reverse=True)
    for rank, (design_id, _) in enumerate(composites, start=1):
        conn.execute(
            "UPDATE rankings SET rank = ? WHERE design_id = ? AND rank IS NULL",
            (rank, design_id),
        )
        conn.execute("UPDATE designs SET status = 'ranked' WHERE id = ?", (design_id,))
    return composites


def main() -> None:
    parser = argparse.ArgumentParser(description="Rank scored designs")
    parser.add_argument("--weights", type=str, default=None,
                        help="JSON dict overriding DEFAULT_WEIGHTS")
    args = parser.parse_args()
    weights = json.loads(args.weights) if args.weights else None

    with connect() as conn:
        run_id = start_run(conn, phase=4, script="rank.py",
                           params={"weights": weights or DEFAULT_WEIGHTS})
        try:
            composites = rank_designs(conn, weights)
            for rank, (design_id, score) in enumerate(composites, start=1):
                print(f"#{rank}  design {design_id}  composite={score:.3f}")
            finish_run(conn, run_id, ok=True)
        except Exception as exc:  # noqa: BLE001
            finish_run(conn, run_id, ok=False, log=str(exc))
            raise


if __name__ == "__main__":
    main()
