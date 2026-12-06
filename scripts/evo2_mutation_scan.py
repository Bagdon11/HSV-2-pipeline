"""Mutation-sensitivity scan of the three lock windows (runs in WSL).

For each lock window (ICP27 / ICP4+oriS / ICP0 promoters on HG52), score every
single-base variant against evo2_1b_base and emit per-position deltas.
Output feeds escape.py's escape_simulations (method 'evo2-measured-v1').

Output: JSONL lines {"target": name, "pos": int, "ref": str, "alt": str,
                     "delta": float} to stdout.
"""
from __future__ import annotations

import json
import os
import sqlite3
from pathlib import Path

from evo2 import Evo2

PROJ = Path(os.environ.get("HSV2_PROJ",
                           "/mnt/c/Users/steve/Projects/HSV-2 pipeline"))
BASES = "ACGT"


def read_fasta(path: Path) -> str:
    return "".join(l.strip() for l in path.read_text().splitlines()
                   if not l.startswith(">")).upper()


def main() -> None:
    db = sqlite3.connect(PROJ / "db/hsv2.db")
    db.row_factory = sqlite3.Row
    targets = db.execute(
        """SELECT r.id, r.name, r.start_bp, r.end_bp
           FROM regulatory_regions r JOIN sequences s ON s.id = r.sequence_id
           WHERE s.accession = 'NC_001798.2' AND r.name IN
             ('IE promoter: UL54', 'oriS (IRS)', 'IE promoter: RL2')""").fetchall()

    genome = read_fasta(PROJ / "data/raw/NC_001798.2.fasta")
    model = Evo2(os.environ.get("EVO2_MODEL", "evo2_1b_base"))
    print(json.dumps({"status": "model loaded"}), flush=True)

    for t in targets:
        seq = genome[t["start_bp"]:t["end_bp"]]
        base_ll = float(model.score_sequences([seq])[0])
        # Batch all 3N single mutants into one call — vastly faster than
        # per-variant scoring on a small GPU.
        variants = []
        meta = []
        for pos in range(len(seq)):
            for alt in BASES:
                if alt != seq[pos]:
                    variants.append(seq[:pos] + alt + seq[pos + 1:])
                    meta.append((pos, seq[pos], alt))
        for i in range(0, len(variants), 64):
            lls = model.score_sequences(variants[i:i + 64])
            for (pos, ref, alt), ll in zip(meta[i:i + 64], lls):
                print(json.dumps({"target": t["name"], "pos": pos,
                                  "ref": ref, "alt": alt,
                                  "delta": base_ll - float(ll)}), flush=True)


if __name__ == "__main__":
    main()
