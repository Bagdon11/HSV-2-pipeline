"""Phase 2d/4 — escape simulation per lock target.

The output is a *probability of functional escape*, not sequence conservation:
an escape mutation must (a) disrupt recognition-module binding AND (b) leave
the viral regulatory element functional. Conservation alone can't tell you
that; this parametric simulator makes every assumption explicit (stored in
the params JSON per row) and is designed to be re-informed by EVO 2
mutation-sensitivity scans later (method='parametric-v1' marks these as
model-driven, not measured).

Scenarios (per lock target):
  snv_one_copy              SNV escapes binding in one repeat copy
  snv_both_copies           independent SNVs escape in both copies
  gene_conversion_restore   intact copy reverts the escape mutation
  gene_conversion_spread    mutated copy converts the intact one
  partial_promoter          mutation reduces but doesn't abolish binding/
                            expression — usually NOT functional escape for a
                            repression lock, unless it restores expression

Cocktail escape requires simultaneous defeat of initiation + cascade +
amplification layers: P = product of per-lock escape probabilities.
"""

from __future__ import annotations

import argparse
import json
import math

from .db import connect, finish_run, start_run

METHOD = "parametric-v1"

DEFAULT_PARAMS = {
    # Mutation supply: HSV point-mutation rate ~1e-6/site/round; a
    # reactivation episode involves ~10-20 replication rounds -> ~1e-5.
    "mu_per_site_per_episode": 1e-5,
    # Recognition module needs ~20 bp exact core; SNV there disrupts binding
    # with high probability; SNV in the wider window rarely does.
    "core_bp": 20,
    "p_disrupt_core": 0.8,
    "p_disrupt_flank": 0.05,
    # Functional tolerance: approximated per-locus as 1 - xspec (fraction of
    # positions free to diverge between HSV-1 and HSV-2 over ~80 Myr).
    # One escaping copy of a diploid target yields partial phenotype.
    "p_one_copy_phenotype": 0.5,
    # Gene conversion asymmetry in HSV inverted repeats.
    "p_gc_restore": 0.7,
    "p_gc_spread": 0.1,
    # Partial-loss mutations rarely restore expression under repression.
    "p_partial_restores": 0.1,
}

# Lock targets: (name, copies, SQL name pattern for metric lookup)
LOCKS = [
    ("ICP0 (RL2) promoter", 2, "IE promoter: RL2"),
    ("ICP4 (RS1) promoter + oriS", 2, "IE promoter: RS1"),
    ("ICP27 (UL54) promoter", 1, "IE promoter: UL54"),
]


def simulate(window_bp: int, copies: int, f_tolerated: float,
             p: dict | None = None) -> dict[str, float]:
    """Five scenario probabilities of functional escape for one lock."""
    p = {**DEFAULT_PARAMS, **(p or {})}
    mu = p["mu_per_site_per_episode"]
    f_core = min(p["core_bp"] / window_bp, 1.0)
    p_disrupt = f_core * p["p_disrupt_core"] + (1 - f_core) * p["p_disrupt_flank"]
    p1 = mu * window_bp * p_disrupt * f_tolerated   # escape SNV in one copy

    if copies == 2:
        one_copy = p1 * p["p_one_copy_phenotype"]
        both = p1 ** 2
        restore = p1 * (1 - p["p_gc_restore"]) * p["p_one_copy_phenotype"]
        spread = p1 * p["p_gc_spread"]
    else:
        one_copy = p1
        both = p1               # single copy: same event
        restore = 0.0           # no partner copy to convert with
        spread = 0.0
    partial = p1 * p["p_partial_restores"]

    scenarios = {
        "snv_one_copy": one_copy,
        "snv_both_copies": both,
        "gene_conversion_restore": restore,
        "gene_conversion_spread": spread,
        "partial_promoter": partial,
    }
    escape = 1.0 - math.prod(1 - s for s in scenarios.values())
    scenarios["combined_lock"] = escape
    return scenarios


def coverage_weighted_escape(per_lock: dict[str, float],
                             coverages: list[float]) -> dict[str, float]:
    """Cocktail escape under incomplete delivery.

    Motivation: AAV serotypes distribute non-randomly across neuronal
    subsets (Aubert 2020, PMID 32811834) — no neuron is guaranteed all three
    locks. Per neuron receiving lock subset S (each lock independently at
    coverage c), escape = product of per-lock escape over S (empty S = free
    reactivation). Reported per coverage level; c=1 reproduces the ideal
    cocktail number.
    """
    locks = list(per_lock)
    out = {}
    for c in coverages:
        total = 0.0
        for mask in range(1 << len(locks)):
            prob_set = 1.0
            escape = 1.0
            for i, lock in enumerate(locks):
                if mask & (1 << i):
                    prob_set *= c
                    escape *= per_lock[lock]
                else:
                    prob_set *= (1 - c)
            total += prob_set * escape
        out[f"c={c:.2f}"] = total
    return out


def locus_stats(conn, name_pattern: str) -> tuple[int, float]:
    """(window_bp, xspec) for a canonical HG52 locus by name prefix."""
    row = conn.execute(
        """SELECT r.end_bp - r.start_bp AS len,
                  MAX(CASE WHEN rs.metric='conservation_hsv1_hsv2'
                            AND rs.method='biopython-local-1' THEN rs.value END) AS xspec
           FROM regulatory_regions r
           JOIN sequences s ON s.id = r.sequence_id
           LEFT JOIN region_scores rs ON rs.region_id = r.id
           WHERE s.accession = 'NC_001798.2' AND r.name = ?""",
        (name_pattern,)).fetchone()
    if row is None or row["len"] is None:
        raise ValueError(f"locus not found: {name_pattern}")
    return row["len"], row["xspec"] if row["xspec"] is not None else 0.8


def main() -> None:
    parser = argparse.ArgumentParser(description="Simulate functional escape per lock")
    args = parser.parse_args()

    with connect() as conn:
        run_id = start_run(conn, phase=4, script="escape.py",
                           params={"method": METHOD, **DEFAULT_PARAMS})
        try:
            per_lock: dict[str, float] = {}
            for name, copies, pattern in LOCKS:
                window_bp, xspec = locus_stats(conn, pattern)
                f_tolerated = max(0.05, 1.0 - xspec)
                params = {**DEFAULT_PARAMS, "window_bp": window_bp,
                          "copies": copies, "xspec": xspec,
                          "f_tolerated": f_tolerated}
                scenarios = simulate(window_bp, copies, f_tolerated)
                per_lock[name] = scenarios.pop("combined_lock")
                for scenario, prob in scenarios.items():
                    conn.execute(
                        """INSERT INTO escape_simulations
                               (target_name, scenario, p_functional_escape,
                                params, method)
                           VALUES (?, ?, ?, ?, ?)
                           ON CONFLICT(target_name, scenario, method)
                           DO UPDATE SET p_functional_escape =
                               excluded.p_functional_escape,
                               params = excluded.params,
                               created_at = datetime('now')""",
                        (name, scenario, prob, json.dumps(params), METHOD))
                print(f"[ok] {name}: P(functional escape) = "
                      f"{per_lock[name]:.3e}")
            cocktail = math.prod(per_lock.values())
            print(f"[ok] cocktail (all three layers must fail): "
                  f"P = {cocktail:.3e}")

            coverages = [0.50, 0.70, 0.90, 0.95, 0.99, 1.00]
            sweep = coverage_weighted_escape(per_lock, coverages)
            for label, prob in sweep.items():
                conn.execute(
                    """INSERT INTO escape_simulations
                           (target_name, scenario, p_functional_escape,
                            params, method)
                       VALUES ('cocktail', 'coverage_weighted', ?, ?, ?)
                       ON CONFLICT(target_name, scenario, method)
                       DO UPDATE SET p_functional_escape =
                           excluded.p_functional_escape,
                           params = excluded.params,
                           created_at = datetime('now')""",
                    (prob, json.dumps({"coverage": label,
                                       "per_lock": per_lock}),
                     "coverage-v1"))
                print(f"[ok] coverage {label}: P(escape) = {prob:.3e}")
            finish_run(conn, run_id, ok=True,
                       log=json.dumps({**per_lock, "cocktail": cocktail,
                                       "coverage_sweep": sweep}))
        except Exception as exc:  # noqa: BLE001
            finish_run(conn, run_id, ok=False, log=str(exc))
            raise


if __name__ == "__main__":
    main()
