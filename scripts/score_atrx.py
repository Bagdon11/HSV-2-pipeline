"""Score ATRX occupancy at lock windows from GSE293672 strain-F bigWigs.

Runs inside WSL (/opt/evo2-env has pyBigWig): reads the HSV1F bigWigs,
writes atrx_scores.json next to them for the Windows-side pipeline.
"""
import json
import math
import statistics as st
from pathlib import Path

import pyBigWig

D = Path("/mnt/c/Users/steve/Projects/HSV-2 pipeline/data/reference/GSE293672")

WINDOWS = {  # Baines-lab repeat-deleted HSV-1F build (136,446 bp);
    # mapped from KX946970.1 by seeded alignment, id 0.986-0.998
    # (LAT 0.78 — divergent; low-confidence, kept for context only).
    # Validated against their GFF: UL54 gene starts 104,260.
    "oriL": (52970, 53615),
    "oriS": (122376, 122920),              # single retained repeat copy
    "ICP0 (RL2) promoter": (114911, 115411),
    "ICP4 (RS1) promoter": (122107, 122606),
    "ICP27 (UL54) promoter": (103898, 104398),
    "LAT transcript": (118700, 127471),
}
TRACKS = {
    "Input": ["GSM8888244_Input_1_HSV1F_RPGC.bw", "GSM8888245_Input_2_HSV1F_RPGC.bw",
              "GSM8888246_Input_3_HSV1F_RPGC.bw"],
    "IgG": ["GSM8888247_IgG_1_HSV1F_RPGC.bw", "GSM8888248_IgG_2_HSV1F_RPGC.bw",
            "GSM8888249_IgG_3_HSV1F_RPGC.bw"],
    "ATRX": ["GSM8888250_ATRX_1_HSV1F_RPGC.bw", "GSM8888251_ATRX_2_HSV1F_RPGC.bw",
             "GSM8888252_ATRX_3_HSV1F_RPGC.bw"],
}


def main() -> None:
    out: dict[str, dict] = {}
    for mark, files in TRACKS.items():
        for rep, fn in enumerate(files, 1):
            bw = pyBigWig.open(str(D / fn))
            chroms = bw.chroms()
            cname = "HSV1F"
            gmean = bw.stats(cname, 0, chroms[cname], type="mean")[0] or 0.0
            for locus, (lo, hi) in WINDOWS.items():
                v = bw.stats(cname, lo, hi, type="mean")[0] or 0.0
                out.setdefault(locus, {})[f"{mark}{rep}"] = (
                    round(v / gmean, 4) if gmean else 0.0)
            bw.close()

    res = {}
    for locus, vals in out.items():
        atrx = [vals[f"ATRX{r}"] for r in (1, 2, 3)]
        inp = [vals[f"Input{r}"] for r in (1, 2, 3)]
        res[locus] = {
            "atrx_norm_per_rep": atrx,
            "input_norm_per_rep": inp,
            "igg_norm_per_rep": [vals[f"IgG{r}"] for r in (1, 2, 3)],
            "atrx_vs_input_log2": round(st.fmean(
                math.log2((a + 0.01) / (i + 0.01)) for a, i in zip(atrx, inp)), 3),
            "atrx_reps_consistent": all(a > i for a, i in zip(atrx, inp)),
        }
    (D / "atrx_scores.json").write_text(json.dumps(res, indent=2))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
