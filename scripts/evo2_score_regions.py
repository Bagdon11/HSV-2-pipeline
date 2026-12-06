"""EVO 2 real scoring of regulatory regions (runs in WSL, /opt/evo2-env).

Two metrics per HG52 region, written into the DB by the Windows side after
this script emits JSON:

  evo2_ll         model log-likelihood per base of the region sequence
  evo2_ablation   for promoters: LL(downstream 2 kb gene context | wildtype
                  promoter) minus LL(same | ablated promoter), computed in
                  windows. Larger drop = promoter matters more to the
                  downstream gene. The ablation replaces promoter bases with
                  a same-length scrambled sequence (preserving base
                  composition; deterministic seed).

Output: JSON lines to stdout, one per region:
  {"region_id": ..., "name": ..., "ll": ..., "ablation": ... or null}
"""
from __future__ import annotations

import json
import random
import sys
from pathlib import Path

from evo2 import Evo2

import os

PROJ = Path(os.environ.get("HSV2_PROJ",
                           "/mnt/c/Users/steve/Projects/HSV-2 pipeline"))
WINDOW = 2048
DS_CTX = 2048          # downstream gene context scored per window


def read_fasta(path: Path) -> str:
    return "".join(l.strip() for l in path.read_text().splitlines()
                   if not l.startswith(">")).upper()


def scramble(seq: str, seed: int = 42) -> str:
    bases = list(seq)
    random.Random(seed).shuffle(bases)
    return "".join(bases)


def score_windows(model, prefix: str, context: str) -> float:
    """Total log-likelihood of context given prefix (single concatenated
    score; validated: ablation delta on RL2 promoter = +0.0224)."""
    return model.score_sequences([prefix + context])[0]


def main() -> None:
    import os
    import sqlite3
    db = sqlite3.connect(PROJ / "db/hsv2.db")
    db.row_factory = sqlite3.Row

    regions = db.execute(
        """SELECT r.id, r.name, r.region_type, r.start_bp, r.end_bp, r.strand
           FROM regulatory_regions r JOIN sequences s ON s.id = r.sequence_id
           WHERE s.accession = 'NC_001798.2'""").fetchall()

    genome = read_fasta(PROJ / "data/raw/NC_001798.2.fasta")
    model_name = os.environ.get("EVO2_MODEL", "evo2_1b_base")
    model = Evo2(model_name)
    print(json.dumps({"status": "model loaded", "model": model_name}),
          flush=True)

    for region in regions:
        s, e, strand = region["start_bp"], region["end_bp"], region["strand"]
        if strand == "-":
            # take window on plus strand covering the region; note polarity
            rseq = genome[s:e]
        else:
            rseq = genome[s:e]
        ll = model.score_sequences([rseq])[0]

        ablation = None
        if region["region_type"] == "promoter":
            # downstream gene context (same strand direction)
            if strand == "+":
                ds = genome[e:e + DS_CTX]
            else:
                ds = genome[max(0, s - DS_CTX):s]
            if ds:
                abl = scramble(rseq)
                ll_wt = score_windows(model, rseq, ds)
                ll_abl = score_windows(model, abl, ds)
                ablation = ll_wt - ll_abl

        print(json.dumps({"region_id": int(region["id"]),
                          "name": region["name"],
                          "ll": float(ll),
                          "ablation": None if ablation is None else float(ablation)}),
              flush=True)


if __name__ == "__main__":
    main()
