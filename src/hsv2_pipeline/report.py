"""Phase 5 — assemble the complete "no-lab" research dossier.

Renders docs/dossier.md entirely from the database, following
docs/dossier_outline.md. Every number carries its method tag; the
provenance table in section 5 states plainly which values are measured,
which are parametric, and which are priors.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from .db import PROJECT_ROOT, connect, finish_run, start_run

DOSSIER_PATH = PROJECT_ROOT / "docs" / "dossier.md"


def f(v, nd=3):
    return f"{v:.{nd}f}" if isinstance(v, (int, float)) else "—"


# ---------------------------------------------------------------------------

def stage_summary(conn) -> str:
    rows = conn.execute(
        """SELECT target_class, lock_stage, COUNT(*) n FROM regulatory_regions
           WHERE target_class IS NOT NULL GROUP BY target_class, lock_stage"""
    ).fetchall()
    lines = ["| Class | Stage | Regions |", "|---|---|---|"]
    for r in rows:
        lines.append(f"| {r['target_class']} | {r['lock_stage'] or '—'} | {r['n']} |")
    return "\n".join(lines)


def target_map_section(conn) -> str:
    rows = conn.execute(
        """SELECT r.name, r.region_type, r.lock_stage,
                  MAX(CASE WHEN rs.metric='conservation_hsv2' AND rs.method='biopython-local-1' THEN rs.value END) cons,
                  MAX(CASE WHEN rs.metric='conservation_hsv1_hsv2' AND rs.method='biopython-local-1' THEN rs.value END) xspec,
                  MAX(CASE WHEN rs.metric='human_motif_distance' AND rs.method='hg38-k24-bloom' THEN rs.value END) hdist,
                  MAX(CASE WHEN rs.metric='chromatin_concordance' AND rs.method='GSE306427-h3k9me3' THEN rs.value END) conc,
                  MAX(CASE WHEN rs.metric='atrx_enrichment' AND rs.method='GSE293672-atrx-chip' THEN rs.value END) atrx,
                  MAX(CASE WHEN rs.metric='advancement_tier' THEN rs.value END) tier
           FROM regulatory_regions r
           JOIN sequences s ON s.id = r.sequence_id
           LEFT JOIN region_scores rs ON rs.region_id = r.id
           WHERE s.accession='NC_001798.2' AND r.target_class = 'lock'
           GROUP BY r.id
           ORDER BY tier, cons * hdist DESC""").fetchall()
    lines = ["All lock-classed canonical loci (HG52 reference). Metrics: "
             "cons = min identity across 14 HSV-2 genomes; xspec = best HSV-1 "
             "identity; hdist = fraction of 24-mers absent from hg38; "
             "conc = IFN-induced H3K9me3 concordance; atrx = ATRX log2 "
             "enrichment; tier = advancement gate (2 = backup).",
             "",
             "| Locus | Stage | cons | xspec | hdist | conc | ATRX | tier |",
             "|---|---|---|---|---|---|---|---|"]
    for r in rows:
        lines.append(
            f"| {r['name']} | {r['lock_stage']} | {f(r['cons'])} | "
            f"{f(r['xspec'])} | {f(r['hdist'])} | {f(r['conc'], 2)} | "
            f"{f(r['atrx'], 2)} | {int(r['tier']) if r['tier'] else '—'} |")
    return "\n".join(lines)


def designs_section(conn) -> str:
    rows = conn.execute(
        """SELECT d.id, d.name, r.name AS target, r.lock_stage,
                  d.spread_boundary_bp, d.preserves_lat, d.generation_method,
                  rk.composite, rk.rank
           FROM designs d
           JOIN regulatory_regions r ON r.id = d.target_region_id
           LEFT JOIN rankings rk ON rk.design_id = d.id
           ORDER BY rk.rank""").fetchall()
    if not rows:
        return "_No designs yet._"

    dims = {}
    for row in conn.execute(
            "SELECT design_id, dimension, value, method FROM design_scores"):
        dims.setdefault(row["design_id"], {})[row["dimension"]] = (
            row["value"], row["method"])

    lines = ["Scores per dimension with method tags (see §5 provenance).",
             "",
             "| Rank | Design | Target (stage) | Repression | Off-target | Toxicity | Escape | Manuf. | Composite |",
             "|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        d = dims.get(r["id"], {})
        cells = []
        for dim in ("hsv_repression", "human_offtarget", "neuronal_toxicity",
                    "escape_probability", "manufacturability"):
            if dim in d:
                v, m = d[dim]
                txt = f"{v:.2e}" if 0 < abs(v) < 0.001 else f"{v:.3f}"
                cells.append(f"{txt} <sub>{m}</sub>")
            else:
                cells.append("—")
        lines.append(
            f"| {r['rank'] or '—'} | {r['name']} | {r['target']} "
            f"({r['lock_stage']}) | " + " | ".join(cells)
            + f" | {f(r['composite'])} |")
    return "\n".join(lines)


def offtarget_section(conn) -> str:
    rows = conn.execute(
        """SELECT d.name, ds.value, ds.detail
           FROM design_scores ds JOIN designs d ON d.id = ds.design_id
           WHERE ds.dimension = 'human_offtarget' AND ds.method = 'hg38-k24-bloom'
           ORDER BY ds.value DESC""").fetchall()
    lines = ["Per-design hg38 24-mer screen (fraction of design k-mers present "
             "in the human genome; Bloom filter — false positives only ever "
             "overstate similarity):",
             "",
             "| Design | Human k-mer fraction | Detail |", "|---|---|---|"]
    for r in rows:
        det = json.loads(r["detail"])
        lines.append(f"| {r['name']} | {r['value']:.4f} | "
                     f"{det['human_hits']}/{det['total']} k-mers |")
    lines += ["",
              "**Region-level flag:** the LAT transcript carries a 20 bp exact "
              "human match (region score `human_motif_distance`, HG52) — LAT-"
              "locus targeting is excluded partly for this reason. All "
              "lock-classed promoter/origin windows show ≤1 shared 24-mer."]
    return "\n".join(lines)


def plan_section(conn) -> str:
    top = conn.execute(
        """SELECT d.name, r.name AS target, r.lock_stage, rk.composite
           FROM rankings rk
           JOIN designs d ON d.id = rk.design_id
           JOIN regulatory_regions r ON r.id = d.target_region_id
           ORDER BY rk.rank LIMIT 3""").fetchall()
    blocks = []
    for i, t in enumerate(top, 1):
        blocks.append(f"""### Experiment {i}: {t["name"]} ({t["target"]}, {t["lock_stage"]} stage)

1. **Claim (falsifiable):** delivery of a repressive element recognising the
   {t["target"]} window reduces HSV-2 reactivation frequency by ≥50% versus a
   scrambled-recognition control in a latent cell model.
2. **Assay:** established latency culture (e.g. iPSC-derived sensory neurons
   or the guinea-pig DRG ex-vivo explant model); deliver element; induce
   reactivation (e.g. PI3K inhibition / forskolin); monitor viral antigen +
   infectious titre.
3. **Readout:** fraction of cultures producing detectable virus at 72 h;
   secondary: ICP0/ICP4/ICP27 transcript levels by RT-qPCR at 24 h.
4. **Controls:** scrambled recognition sequence (no viral binding);
   uninfected neurons + element (toxicity); latent cultures with no
   reactivation trigger (leakiness).
5. **Decision rule:** if reactivation frequency is not reduced ≥50% vs
   scrambled control, or if LAT transcript drops >30% (spread into LAP1),
   the design is rejected.""")
    blocks.append("""### Experiment 0 (data gap — highest value): latent HSV-2 chromatin map

The pivotal missing dataset: **H3K9me3 and ATRX ChIP over latent HSV-2 in a
human neuronal model does not exist publicly** (GEO exhaustion map,
2026-11-02). Generating it directly tests every tier-2 assignment and either
promotes locks to tier 1 or kills the chromatin-concordance criterion.""")
    return "\n\n".join(blocks)


def risk_section(conn) -> str:
    methods = conn.execute(
        """SELECT DISTINCT method FROM region_scores
           UNION SELECT DISTINCT method FROM design_scores
           UNION SELECT DISTINCT method FROM escape_simulations
           ORDER BY method""").fetchall()
    kind = {"biopython-local-1": "measured (alignment)",
            "hg38-k24-bloom": "measured (screen)",
            "GSE306427-h3k9me3": "measured (public ChIP)",
            "GSE293672-atrx-chip": "measured (public ChIP)",
            "parametric-v1": "parametric model (assumptions explicit)",
            "escape-parametric-v1": "parametric model",
            "proxy-v1": "proxy from measured data",
            "heuristic-v1": "heuristic",
            "prior-v1": "flat prior (no predictor)",
            "evo2-dryrun": "PLACEHOLDER — deterministic stand-in, not a model",
            "gate-v1": "derived rule"}
    lines = ["Summary of [risk_assessment.md](risk_assessment.md): non-cutting "
             "repression designs, no viral genes or replication machinery "
             "created, intended effect is viral loss-of-function, no-lab "
             "posture. Mechanism framing: **IFN mimicry, not IFN activation** "
             "(local H3K9me3/ATRX repression at viral nodes, not systemic "
             "interferon).",
             "",
             "### Method provenance (what to trust how much)", "",
             "| Method tag | Kind |", "|---|---|"]
    for m in methods:
        lines.append(f"| {m['method']} | {kind.get(m['method'], 'derived')} |")
    return "\n".join(lines)


def provenance_section(conn) -> str:
    rows = conn.execute(
        "SELECT phase, script, started_at, status FROM runs ORDER BY id DESC LIMIT 25"
    ).fetchall()
    lines = ["| Phase | Script | Started (UTC) | Status |", "|---|---|---|---|"]
    for r in rows:
        lines.append(f"| {r['phase']} | {r['script']} | {r['started_at']} | {r['status']} |")
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(description="Render the research dossier")
    parser.add_argument("--out", type=Path, default=DOSSIER_PATH)
    args = parser.parse_args()

    with connect() as conn:
        run_id = start_run(conn, phase=5, script="report.py",
                           params={"out": str(args.out)})
        try:
            doc = f"""# HSV-2 Latency-Control Design Dossier

*Generated from db/hsv2.db by report.py. Structure: docs/dossier_outline.md.
All quantities carry method tags; see §5 provenance table before citing.*

## 0. Reactivation-stage model

{stage_summary(conn)}

Locks act at/before the reactivation decision; payloads act after; the two
are never mixed (enforced at design time). Multi-lock architecture:
[docs/multi_lock_strategy.md](multi_lock_strategy.md).

## 1. Ranked target map of HSV-2 latency-control regions

{target_map_section(conn)}

## 2. Candidate non-cutting epigenetic-lock designs

{designs_section(conn)}

## 3. Off-target predictions against the human genome

{offtarget_section(conn)}

## 4. Falsifiable experimental plan

{plan_section(conn)}

## 5. Risk assessment and method provenance

{risk_section(conn)}

---

## Appendix: run provenance

{provenance_section(conn)}
"""
            args.out.write_text(doc, encoding="utf-8")
            print(f"[ok] dossier written to {args.out}")
            finish_run(conn, run_id, ok=True)
        except Exception as exc:  # noqa: BLE001
            finish_run(conn, run_id, ok=False, log=str(exc))
            raise


if __name__ == "__main__":
    main()
