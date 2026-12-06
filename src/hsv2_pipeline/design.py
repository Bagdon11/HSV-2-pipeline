"""Phase 3 — generate candidate epigenetic-lock designs.

Two generation methods:

  template-v1   recognition sequence taken directly from the HG52 target
                window (repeat-diploid targets get ONE design covering both
                copies, since the copies are 100% identical), plus declared
                geometry constraints. Honest stand-in while EVO 2 is
                unavailable; nothing about a template-v1 design pretends to
                be model-generated.
  evo2_*        EVO 2 prompted generation (needs the WSL GPU environment);
                prompt = repressive-element seed + real target context.

Targets are resolved by name on the HG52 reference and must be lock-classed
(see targets.py); initiation-stage locks must declare spread boundary + LAT
preservation. Presets encode the three-lock architecture:

  --preset lock-a   ICP27 (UL54) promoter — cascade layer
  --preset lock-b   oriS+ICP4 repeat core — amplification layer (one design,
                    both repeat copies)
  --preset lock-c   ICP0 (RL2) promoters — initiation layer (one design,
                    both copies; insulated, LAT-preserving)
"""

from __future__ import annotations

import argparse
import json

from .db import PROJECT_ROOT, connect, finish_run, start_run
from .evo2_client import DryRunClient, Evo2Client
from .scoring import extract_region, read_fasta

HG52 = "NC_001798.2"

# Canonical lock presets. spread_boundary_bp for lock-c is set to 2000 bp:
# well under the 5,306 bp RL2-copy-2 → LAP1 gap, leaving insulation margin.
PRESETS = {
    "lock-a": {"target_names": ["IE promoter: UL54"], "stage": "cascade",
               "spread_boundary_bp": 1500, "preserves_lat": True,
               "rationale": "ICP27 promoter repression — cascade-timing layer "
                            "(insufficient alone; combined with locks B/C)"},
    "lock-b": {"target_names": ["oriS (IRS)"], "stage": "amplification",
               "spread_boundary_bp": 2500, "preserves_lat": True,
               "rationale": "oriS+ICP4 repeat core — one element covers both "
                            "repeat copies (100% identical): 2 oriS + 2 ICP4 "
                            "promoters"},
    "lock-c": {"target_names": ["IE promoter: RL2"], "stage": "initiation",
               "spread_boundary_bp": 2000, "preserves_lat": True,
               "rationale": "ICP0 promoters (both diploid copies) — the "
                            "reactivation-decision lock; insulated from LAP1 "
                            "(5.3 kb away), LAT expression preserved"},
}


def build_prompt(target_context: str, repressive_motifs: list[str]) -> str:
    """Prompt = repressive-element seed followed by real target context."""
    return "".join(repressive_motifs) + target_context


def target_context(conn, region_id: int, flank: int = 1000) -> str:
    """The target window plus genomic flanks, strand-aware, from HG52."""
    row = conn.execute(
        """SELECT r.start_bp, r.end_bp, r.strand, s.seq_path
           FROM regulatory_regions r JOIN sequences s ON s.id = r.sequence_id
           WHERE r.id = ?""", (region_id,)).fetchone()
    genome = read_fasta(PROJECT_ROOT / row["seq_path"])
    start = max(0, row["start_bp"] - flank)
    end = min(len(genome), row["end_bp"] + flank)
    return extract_region(genome, start, end, row["strand"])


def resolve_target(conn, name: str) -> dict:
    row = conn.execute(
        """SELECT r.id, r.name, r.target_class, r.lock_stage
           FROM regulatory_regions r JOIN sequences s ON s.id = r.sequence_id
           WHERE s.accession = ? AND r.name = ?""", (HG52, name)).fetchone()
    if row is None:
        raise ValueError(f"no HG52 region named {name!r}")
    return check_target(conn, row["id"])


def check_target(conn, region_id: int) -> dict:
    """Reactivation-stage enforcement: designs may only target lock-classed
    regions. Payload and excluded regions are refused — locks act at/before
    the reactivation decision; payloads act after, and mixing the two has
    silently invalidated designs in other pipelines."""
    row = conn.execute(
        "SELECT id, name, target_class, lock_stage"
        " FROM regulatory_regions WHERE id = ?",
        (region_id,)).fetchone()
    if row is None:
        raise ValueError(f"region {region_id} does not exist")
    if row["target_class"] != "lock":
        raise ValueError(
            f"region {region_id} ({row['name']}) is target_class="
            f"{row['target_class']!r}; designs may only target 'lock' regions. "
            "Payload-stage genes (gB/gD/pol...) act after reactivation begins "
            "and cannot prevent it. See docs/multi_lock_strategy.md.")
    return dict(row)


def enforce_geometry(target: dict, spread_boundary_bp: int | None,
                     preserves_lat: bool | None) -> None:
    if target["lock_stage"] == "initiation":
        if spread_boundary_bp is None or not preserves_lat:
            raise ValueError(
                f"{target['name']} is an initiation-stage lock adjacent to "
                "the LAT locus: spread boundary and LAT preservation are "
                "mandatory so repression cannot spread into LAP1/LAT.")


REQUIRED_CASSETTE_KEYS = {"promoter", "polyA", "mirna_detarget",
                          "self_limiting", "effector", "insulators",
                          "enhancer_free_near_lat"}

# Default cassette per docs/cassette_design.md: compact, neuron-restricted,
# self-limiting, short-range effector, LAT-boundary-safe.
DEFAULT_CASSETTE = {
    "promoter": "hSyn",
    "polyA": "minimal synthetic polyA (~50 bp)",
    "mirna_detarget": ["miR-142-3p", "miR-122", "miR-1/206"],
    "self_limiting": {"feedback_mirna_site": True, "effector_degron": "PEST"},
    "effector": {"domain": "KRAB", "range_bp": 1500},
    "insulators": True,
    "enhancer_free_near_lat": True,
}


def validate_cassette(spec: dict, spread_boundary_bp: int | None) -> None:
    """Enforce docs/cassette_design.md. Hard failures, no warnings."""
    missing = REQUIRED_CASSETTE_KEYS - set(spec)
    if missing:
        raise ValueError(f"cassette_spec missing keys: {sorted(missing)}")
    eff = spec["effector"]
    if "domain" not in eff or "range_bp" not in eff:
        raise ValueError("effector requires 'domain' and 'range_bp'")
    if spread_boundary_bp is not None and eff["range_bp"] > spread_boundary_bp:
        raise ValueError(
            f"effector range {eff['range_bp']} bp exceeds spread boundary "
            f"{spread_boundary_bp} bp — repression would breach the declared "
            "boundary (LAT-adjacency rule).")
    if "miR-124" in spec["mirna_detarget"]:
        raise ValueError("miR-124 is neuronal — its target sites would silence "
                         "the cassette exactly where it must work.")
    if not spec["insulators"]:
        raise ValueError("insulators are mandatory (host silencing of the "
                         "payload + LAT protection: PMID 40022446).")
    if not spec["enhancer_free_near_lat"]:
        raise ValueError("enhancer_free_near_lat must be True.")


def store_design(conn, name: str, sequence: str, target_region_id: int | None,
                 method: str, params: dict, rationale: str,
                 spread_boundary_bp: int | None = None,
                 preserves_lat: bool | None = None,
                 cassette_spec: dict | None = None) -> int:
    if cassette_spec is not None:
        validate_cassette(cassette_spec, spread_boundary_bp)
    cur = conn.execute(
        """INSERT INTO designs (name, design_class, target_region_id, sequence,
                                length_bp, rationale, generation_method,
                                generation_params, spread_boundary_bp,
                                preserves_lat, cassette_spec)
           VALUES (?, 'repressive-element', ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
        (name, target_region_id, sequence, len(sequence), rationale, method,
         json.dumps(params), spread_boundary_bp,
         None if preserves_lat is None else int(preserves_lat),
         json.dumps(cassette_spec) if cassette_spec else None),
    )
    return int(cur.lastrowid)


def template_candidates(context: str, n: int, core_bp: int = 120) -> list[str]:
    """template-v1 candidates: sliding recognition windows over the target
    context. Window i starts at i * core_bp/2 (50% overlap). Sequence content
    is real HG52 DNA — the repression scaffold is added when EVO 2 runs."""
    cands = []
    step = max(1, core_bp // 2)
    for i in range(n):
        start = (i * step) % max(1, len(context) - core_bp)
        cands.append(context[start:start + core_bp])
    return cands


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate candidate lock designs")
    parser.add_argument("--preset", choices=list(PRESETS),
                        help="canonical lock target from the 3-lock architecture")
    parser.add_argument("--target-name", help="HG52 region name (non-preset)")
    parser.add_argument("--n", type=int, default=8, help="number of candidates")
    parser.add_argument("--n-tokens", type=int, default=4096)
    parser.add_argument("--temperature", type=float, default=1.0)
    parser.add_argument("--spread-boundary-bp", type=int, default=None)
    parser.add_argument("--preserves-lat", action="store_true", default=None)
    parser.add_argument("--evo2", action="store_true",
                        help="use the real EVO 2 model (default: template-v1)")
    args = parser.parse_args()

    if args.preset:
        preset = PRESETS[args.preset]
        target_names = preset["target_names"]
        spread = args.spread_boundary_bp or preset["spread_boundary_bp"]
        preserves = (args.preserves_lat
                     if args.preserves_lat is not None
                     else preset["preserves_lat"])
        rationale = preset["rationale"]
    elif args.target_name:
        target_names = [args.target_name]
        spread = args.spread_boundary_bp
        preserves = args.preserves_lat
        rationale = f"ad-hoc design against {args.target_name}"
    else:
        parser.error("one of --preset or --target-name is required")

    if args.evo2:
        client: Evo2Client = Evo2Client()
        client.load()
        method = client.model_name
    else:
        client = None
        method = "template-v1"

    with connect() as conn:
        run_params = {"preset": args.preset, "target_names": target_names,
                      "n": args.n, "method": method}
        run_id = start_run(conn, phase=3, script="design.py", params=run_params)
        try:
            for tname in target_names:
                target = resolve_target(conn, tname)
                enforce_geometry(target, spread, preserves)
                context = target_context(conn, target["id"])
                params = {**run_params, "spread_boundary_bp": spread,
                          "preserves_lat": preserves,
                          "context_bp": len(context)}
                if client is not None:
                    prompt = build_prompt(context, repressive_motifs=[])
                    seqs = [client.generate(prompt, n_tokens=args.n_tokens,
                                            temperature=args.temperature)
                            for _ in range(args.n)]
                else:
                    seqs = template_candidates(context, args.n)
                cassette = dict(DEFAULT_CASSETTE)
                cassette["effector"] = {
                    **DEFAULT_CASSETTE["effector"],
                    # effector range can never exceed the declared boundary
                    "range_bp": min(DEFAULT_CASSETTE["effector"]["range_bp"],
                                    spread or 1500)}
                for i, seq in enumerate(seqs):
                    design_id = store_design(
                        conn, name=f"{args.preset or 'lock'}-{run_id}-{i:03d}",
                        sequence=seq, target_region_id=target["id"],
                        method=method, params=params, rationale=rationale,
                        spread_boundary_bp=spread, preserves_lat=preserves,
                        cassette_spec=cassette)
                    print(f"[ok] design {design_id} ({tname}): {len(seq)} bp")
            finish_run(conn, run_id, ok=True)
        except Exception as exc:  # noqa: BLE001
            finish_run(conn, run_id, ok=False, log=str(exc))
            raise


if __name__ == "__main__":
    main()
