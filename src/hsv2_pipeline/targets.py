"""Classify regulatory regions into the reactivation-stage model.

Locks act at or before the reactivation decision; payloads act after it.
The classification is rule-based on region names so it also covers mapped
copies on isolate genomes ('... [mapped from NC_001798.2]').

Stages (lock targets only):
  initiation     latency-to-lytic transition        — ICP0 (RL2) promoters
  cascade        immediate-early cascade             — ICP27 (UL54) promoter
  amplification  early lytic amplification           — ICP4 (RS1) promoters, oriS
                 (oriL is an amplification-stage candidate, secondary)

Payloads (act post-reactivation; reduce output, do not prevent it):
  structural/late replication genes — gB UL27, gD US6, gH UL22, gL UL1,
  pol UL30, ICP8 UL29, TK UL23, gG US4, ...

Excluded from targeting:
  LAT-associated (repressing LAT may destabilize latency + 20 bp human match)
  US1/ICP22 promoter (conservation 0.856 — too escape-prone)
  US12/ICP47 promoter (immune-evasion accessory; no HSV-1 mapping)
"""

from __future__ import annotations

import argparse

from .db import connect, finish_run, start_run

# (name predicate, target_class, lock_stage, reason)
RULES = [
    (lambda n: n.startswith("IE promoter: RL2"), "lock", "initiation",
     "ICP0: master reactivation transactivator; diploid copies 100% identical"),
    (lambda n: n == "IE promoter: UL54", "lock", "cascade",
     "ICP27: IE cascade timing; lock component, insufficient alone "
     "(HSV-1 promoter-replacement study showed delay without abolition)"),
    (lambda n: n.startswith("IE promoter: RS1"), "lock", "amplification",
     "ICP4: essential IE switch; diploid, adjacent to oriS"),
    (lambda n: n.startswith("oriS"), "lock", "amplification",
     "origin of replication; diploid, 100% identical copies"),
    (lambda n: n.startswith("oriL"), "lock", "amplification",
     "second origin; single-copy, secondary amplification lock candidate"),
    (lambda n: n.startswith("IE promoter: US1"), "excluded", None,
     "ICP22 promoter: worst-conserved IE locus (0.856) — too escape-prone"),
    (lambda n: n.startswith("IE promoter: US12"), "excluded", None,
     "ICP47 promoter: immune-evasion accessory, not a reactivation node"),
    (lambda n: "LAT" in n, "excluded", None,
     "LAT locus: repression may destabilize latency; 20 bp human-similar stretch"),
]

PAYLOAD_GENES = {
    "UL27": "gB", "US6": "gD", "UL22": "gH", "UL1": "gL", "US4": "gG",
    "UL30": "DNA pol", "UL29": "ICP8", "UL23": "TK", "UL5": "helicase",
    "UL8": "helicase-primase", "UL52": "primase",
}


def classify(n: str) -> tuple[str | None, str | None, str | None]:
    for pred, tclass, stage, reason in RULES:
        if pred(n):
            return tclass, stage, reason
    if n.startswith("promoter: "):
        gene = n.removeprefix("promoter: ").split(" ")[0]
        if gene in PAYLOAD_GENES:
            return ("payload", None,
                    f"late/structural ({PAYLOAD_GENES[gene]}): acts after "
                    "reactivation begins; reduces output, cannot prevent it")
    return None, None, None


def main() -> None:
    parser = argparse.ArgumentParser(description="Classify regions into lock/payload/excluded")
    args = parser.parse_args()

    with connect() as conn:
        run_id = start_run(conn, phase=3, script="targets.py", params={})
        try:
            rows = conn.execute("SELECT id, name FROM regulatory_regions").fetchall()
            counts: dict[str, int] = {}
            for row in rows:
                tclass, stage, reason = classify(row["name"])
                conn.execute(
                    "UPDATE regulatory_regions SET target_class = ?,"
                    " lock_stage = ?, class_reason = ? WHERE id = ?",
                    (tclass, stage, reason, row["id"]))
                counts[tclass or "unclassified"] = counts.get(tclass or "unclassified", 0) + 1
            finish_run(conn, run_id, ok=True, log=str(counts))
            print(counts)
        except Exception as exc:  # noqa: BLE001
            finish_run(conn, run_id, ok=False, log=str(exc))
            raise


if __name__ == "__main__":
    main()
