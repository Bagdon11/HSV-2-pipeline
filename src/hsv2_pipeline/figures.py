"""Generate paper figures from the database.

Fig 1: HG52 genome architecture with lock positions
Fig 2: target map scatter (conservation vs human distance)
Fig 3: chromatin evidence per lock (H3K9me3 concordance + ATRX)
Fig 4: EVO 2 ablation concordance (1b vs 7b)
Fig 5: escape probability vs delivery coverage

Output: docs/figures/figN_*.png
"""

from __future__ import annotations

import json
import sqlite3
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .db import DB_PATH, PROJECT_ROOT

FIGDIR = PROJECT_ROOT / "docs" / "figures"
FIGDIR.mkdir(exist_ok=True)

HG52_LEN = 154675

LOCKS = [
    ("ICP0 (RL2)", 1802, 2302, "initiation"),
    ("ICP27 (UL54)", 114123, 114623, "cascade"),
    ("ICP4 (RS1) IRS", 132102, 132602, "amplification"),
    ("oriS (IRS)", 132441, 133184, "amplification"),
    ("oriS (TRS)", 148509, 149243, "amplification"),
    ("ICP4 (RS1) TRS", 149139, 149639, "amplification"),
    ("oriL", 62646, 63282, "amplification"),
]

STAGE_COLOR = {"initiation": "#d62728", "cascade": "#ff7f0e",
               "amplification": "#1f77b4"}


def fig1_genome_map(conn) -> None:
    fig, ax = plt.subplots(figsize=(10, 2.5))
    ax.axhline(0.5, color="lightgrey", lw=8, zorder=1)
    for name, s, e, stage in LOCKS:
        ax.axvspan(s, e, ymin=0.25, ymax=0.75,
                   color=STAGE_COLOR[stage], alpha=0.85, zorder=2)
        ax.text((s + e) / 2, 0.72, name, rotation=45, ha="left",
                va="bottom", fontsize=8)
    ax.set_xlim(0, HG52_LEN)
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    ax.set_xlabel("HG52 genome position (bp)")
    ax.set_title("HSV-2 HG52 genome: lock target positions")
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in STAGE_COLOR.values()]
    ax.legend(handles, STAGE_COLOR.keys(), loc="upper right", fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGDIR / "fig1_genome_map.png", dpi=200)
    plt.close(fig)


def fig2_target_map(conn) -> None:
    rows = conn.execute(
        """SELECT r.name, r.target_class, r.lock_stage,
                  MAX(CASE WHEN rs.metric='conservation_hsv2' AND rs.method='biopython-local-1' THEN rs.value END) cons,
                  MAX(CASE WHEN rs.metric='human_motif_distance' AND rs.method='hg38-k24-bloom' THEN rs.value END) hdist
           FROM regulatory_regions r
           JOIN sequences s ON s.id=r.sequence_id
           LEFT JOIN region_scores rs ON rs.region_id=r.id
           WHERE s.accession='NC_001798.2' AND r.target_class IS NOT NULL
           GROUP BY r.id""").fetchall()
    fig, ax = plt.subplots(figsize=(7, 6))
    for cls, marker, label in [("lock", "o", "lock"), ("payload", "s", "payload"),
                               ("excluded", "^", "excluded")]:
        sub = [r for r in rows if r["target_class"] == cls]
        if not sub:
            continue
        xs = [r["hdist"] for r in sub if r["hdist"] is not None and r["cons"] is not None]
        ys = [r["cons"] for r in sub if r["hdist"] is not None and r["cons"] is not None]
        names = [r["name"] for r in sub if r["hdist"] is not None and r["cons"] is not None]
        ax.scatter(xs, ys, marker=marker, alpha=0.6, s=30, label=label)
        for x, y, n in zip(xs, ys, names):
            if n.startswith("IE promoter"):
                ax.annotate(n.replace("IE promoter: ", ""), (x, y),
                            textcoords="offset points", xytext=(4, 4), fontsize=7)
    ax.axvline(0.97, ls="--", c="grey", lw=1)
    ax.axhline(0.97, ls="--", c="grey", lw=1)
    ax.set_xlabel("human-motif distance (fraction of 24-mers absent from hg38)")
    ax.set_ylabel("min identity across HSV-2 isolates")
    ax.set_title("Target map: conservation vs human dissimilarity")
    ax.legend()
    fig.tight_layout()
    fig.savefig(FIGDIR / "fig2_target_map.png", dpi=200)
    plt.close(fig)


def fig3_chromatin(conn) -> None:
    rows = conn.execute(
        """SELECT r.name,
                  MAX(CASE WHEN rs.metric='chromatin_concordance' AND rs.method='GSE306427-h3k9me3' THEN rs.value END) conc,
                  MAX(CASE WHEN rs.metric='atrx_enrichment' AND rs.method='GSE293672-atrx-chip' THEN rs.value END) atrx
           FROM regulatory_regions r
           JOIN sequences s ON s.id=r.sequence_id
           LEFT JOIN region_scores rs ON rs.region_id=r.id
           WHERE s.accession='NC_001798.2' AND r.target_class='lock'
           GROUP BY r.id HAVING conc IS NOT NULL OR atrx IS NOT NULL
           ORDER BY r.name""").fetchall()
    names = [r["name"].replace("IE promoter: ", "") for r in rows]
    conc = [r["conc"] for r in rows]
    atrx = [r["atrx"] for r in rows]

    x = np.arange(len(names))
    fig, ax = plt.subplots(figsize=(9, 4))
    ax.bar(x - 0.2, [c if c is not None else 0 for c in conc], width=0.4,
           label="H3K9me3 concordance (IFN vs mock)", color="#1f77b4")
    ax.bar(x + 0.2, [a if a is not None else 0 for a in atrx], width=0.4,
           label="ATRX log2 enrichment (lytic)", color="#d62728")
    ax.axhline(0, color="black", lw=0.5)
    ax.axhline(0.3, ls="--", color="grey", lw=1, label="advancement gate (concordance)")
    ax.set_xticks(x)
    ax.set_xticklabels(names, rotation=45, ha="right", fontsize=8)
    ax.set_ylabel("score")
    ax.set_title("Chromatin evidence at lock loci")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGDIR / "fig3_chromatin.png", dpi=200)
    plt.close(fig)


def fig4_model_concordance(conn) -> None:
    rows = conn.execute(
        """SELECT r.name, r.target_class,
                  MAX(CASE WHEN rs.metric='evo2_ablation' AND rs.method='evo2_1b_base' THEN rs.value END) a1,
                  MAX(CASE WHEN rs.metric='evo2_ablation' AND rs.method='evo2_7b' THEN rs.value END) a7
           FROM regulatory_regions r
           JOIN sequences s ON s.id=r.sequence_id
           LEFT JOIN region_scores rs ON rs.region_id=r.id
           WHERE s.accession='NC_001798.2' AND r.region_type='promoter'
           GROUP BY r.id HAVING a1 IS NOT NULL AND a7 IS NOT NULL""").fetchall()
    xs = [r["a1"] for r in rows]
    ys = [r["a7"] for r in rows]
    names = [r["name"].replace("IE promoter: ", "").replace("promoter: ", "") for r in rows]
    is_lock = [r["target_class"] == "lock" for r in rows]

    fig, ax = plt.subplots(figsize=(6, 6))
    # non-lock promoters: grey background
    ax.scatter([x for x, l in zip(xs, is_lock) if not l],
               [y for y, l in zip(ys, is_lock) if not l],
               alpha=0.4, s=20, c="lightgrey", label="other promoters")
    # lock targets: colored by stage
    for stage, color in [("initiation", "#d62728"), ("cascade", "#ff7f0e"),
                         ("amplification", "#1f77b4")]:
        sub = [(x, y, n) for x, y, n, l in zip(xs, ys, names, is_lock)
               if l and stage in n.lower()]
        if not sub:
            # fall back to name match
            sub = [(x, y, n) for x, y, n, l in zip(xs, ys, names, is_lock)
                   if l and n in ("RL2", "UL54", "RS1")]
        # simpler: just color all locks the same for clarity
    lock_x = [x for x, l in zip(xs, is_lock) if l]
    lock_y = [y for y, l in zip(ys, is_lock) if l]
    lock_n = [n for n, l in zip(names, is_lock) if l]
    ax.scatter(lock_x, lock_y, s=60, c="#d62728", zorder=3,
               label="lock targets", edgecolors="black", linewidth=0.5)
    for x, y, n in zip(lock_x, lock_y, lock_n):
        ax.annotate(n, (x, y), textcoords="offset points", xytext=(6, 6),
                    fontsize=8, fontweight="bold")
    # notable outliers
    for x, y, n in zip(xs, ys, names):
        if n in ("RL1", "US1", "US10") and n not in lock_n:
            ax.annotate(n, (x, y), textcoords="offset points", xytext=(4, 4),
                        fontsize=7, style="italic")

    lim = max(max(xs), max(ys)) * 1.1
    ax.plot([0, lim], [0, lim], ls="--", c="grey", lw=1, label="1:1 parity")
    ax.set_xlabel("evo2_1b_base ablation delta")
    ax.set_ylabel("evo2_7b ablation delta")
    ax.set_title("Model-scale concordance: promoter ablation")
    ax.legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(FIGDIR / "fig4_model_concordance.png", dpi=200)
    plt.close(fig)


def fig5_escape_coverage(conn) -> None:
    rows = conn.execute(
        """SELECT scenario, p_functional_escape FROM escape_simulations
           WHERE target_name='cocktail' AND scenario GLOB 'coverage_[0-9]*'
           ORDER BY CAST(REPLACE(scenario, 'coverage_', '') AS REAL)""").fetchall()
    covs = [float(r["scenario"].replace("coverage_", "")) for r in rows]
    probs = [r["p_functional_escape"] for r in rows]
    if not covs:
        return
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(covs, probs, marker="o", markersize=5, lw=1.5, color="#d62728")
    ax.set_yscale("log")
    ax.set_xlabel("delivery coverage (fraction of reservoir neurons)")
    ax.set_ylabel("P(functional escape)")
    ax.set_title("Cocktail escape vs delivery coverage")
    ax.grid(True, which="both", ls="--", lw=0.5, alpha=0.4)
    ax.set_xlim(0.45, 1.05)
    # annotate the practical threshold
    ax.axvline(0.9, ls=":", color="grey", lw=1)
    ax.text(0.91, probs[0] * 0.3, "90% coverage", fontsize=7, rotation=90)
    fig.tight_layout()
    fig.savefig(FIGDIR / "fig5_escape_coverage.png", dpi=200)
    plt.close(fig)


def main() -> None:
    conn = sqlite3.connect(DB_PATH)
    conn.row_factory = sqlite3.Row
    fig1_genome_map(conn)
    fig2_target_map(conn)
    fig3_chromatin(conn)
    fig4_model_concordance(conn)
    fig5_escape_coverage(conn)
    print(f"[ok] 5 figures written to {FIGDIR}")


if __name__ == "__main__":
    main()
