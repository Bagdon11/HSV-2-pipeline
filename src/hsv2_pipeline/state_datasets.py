"""Phase 1b — register state-linked external evidence datasets (GEO/SRA).

Genome sequences can't be 'latent' or 'lytic' on their own — but sequencing
experiments can. This module registers curated GEO series in which HSV was in
a documented biological state (latency, lytic infection, reactivation, or
chromatin studies of the lytic-latent balance), fetching titles/summaries
from NCBI so nothing is transcribed by hand.

Phase 2 uses these to sanity-check EVO 2 scores (e.g. regions predicted
important should match loci differentially regulated in latent-vs-reactivated
datasets), and Phase 5 cites them in the dossier.
"""

from __future__ import annotations

import argparse
import json
import urllib.parse
import urllib.request

from .db import connect, finish_run, start_run

# Curated from NCBI GEO searches on 2026-11-02; every accession verified live
# by this script before insertion.
CURATED = [
    # --- HSV-2: reactivation / lytic state in vivo -----------------------
    {"accession": "GSE18527", "species": "HSV-2", "state_context": "reactivation",
     "relevance": "Human genital skin biopsies during mucocutaneous HSV-2 reactivation — "
                  "in-vivo lytic/reactivation ground truth."},
    {"accession": "GSE172423", "species": "HSV-2", "state_context": "reactivation",
     "relevance": "Human biopsies at lesion, 2- and 8-weeks post-healing — "
                  "reactivation time-course including resolution."},
    {"accession": "GSE261599", "species": "HSV-2", "state_context": "latent",
     "relevance": "Guinea-pig HSV-2 latency/recurrence model under therapeutic "
                  "vaccination — the canonical HSV-2 latent-state animal model."},
    {"accession": "GSE229390", "species": "HSV-2", "state_context": "lytic",
     "relevance": "Bulk RNA-seq of HSV-2-infected CD4 T cells — productive "
                  "infection state in human cells."},
    # --- HSV-1: chromatin control of the lytic-latent balance ------------
    {"accession": "GSE299792", "species": "HSV-1", "state_context": "chromatin",
     "relevance": "FOX-family activating/repressive factors regulating HSV-1 "
                  "chromatin and the lytic-latent balance — directly informs "
                  "epigenetic-lock design."},
    {"accession": "GSE302607", "species": "HSV-1", "state_context": "chromatin",
     "relevance": "SETD8 H4K20-monomethylation limiting global accessibility of "
                  "infecting HSV-1 genomes — a natural 'lock' mechanism to emulate."},
    {"accession": "GSE306427", "species": "HSV-1", "state_context": "latent",
     "relevance": "HSV-1 neuronal latency with increased H3K9me3 and restricted "
                  "chromatin — the repressive state our designs must induce."},
    {"accession": "GSE326523", "species": "HSV-1", "state_context": "latent",
     "relevance": "Brainstems of latently infected mice — latent-state host "
                  "environment data."},
    {"accession": "GSE95713", "species": "HSV-1", "state_context": "reactivation",
     "relevance": "Glutamine supplementation suppressing HSV reactivation in "
                  "mice — metabolic modulation of the latent-lytic switch."},
    # --- added 2026-11-02: chromatin-machinery datasets --------------------
    {"accession": "GSE293672", "species": "HSV-1", "state_context": "chromatin",
     "relevance": "ATRX ChIP-seq on repeat-deleted HSV-1F (lytic, 1.5hpi HEp-2). "
                  "ATRX occupies ICP0 promoter (+2.8 log2 vs input), ICP4 promoter "
                  "(+1.7) and oriS (+1.4), all replicate-consistent; NOT at ICP27 "
                  "promoter or oriL. Note: this study reports ATRX *promoting* IE "
                  "transcription in early lytic — context-dependent vs its "
                  "restriction role in latency (GSE306427). Companion PRO-seq: "
                  "GSE293673/74/75. Tracks analysed: data/reference/GSE293672."},
    {"accession": "GSE263436", "species": "HSV-1", "state_context": "chromatin",
     "relevance": "HUSH-SETDB1-MORC2 repressor complex restricts herpesvirus "
                  "infection — SETDB1 is the H3K9me3 writer our lock mechanism "
                  "mimics. Mechanism-class support."},
    {"accession": "GSE128258", "species": "HSV-1", "state_context": "chromatin",
     "relevance": "CTCF/CTRL2 controls heterochromatin deposition and latency "
                  "establishment — insulator biology directly relevant to the "
                  "Lock C LAT-insulation constraint."},
    # --- added 2026-11-02 (exhaustive sweep; see README 'Data exhaustion map') --
    {"accession": "GSE325506", "species": "HSV-1", "state_context": "chromatin",
     "relevance": "HSV-1 Hi-C — viral genome 3D conformation; informs chromatin-"
                  "spread boundary prediction for insulated lock designs."},
    {"accession": "GSE285909", "species": "HSV-1", "state_context": "chromatin",
     "relevance": "FOXF1 effects on HSV-1 viral AND host chromatin accessibility "
                  "(Neuro-2a) — viral-genome accessibility readout of a repressive "
                  "host factor."},
    {"accession": "GSE240221", "species": "HSV-1", "state_context": "chromatin",
     "relevance": "Onecut-family effects on HSV-1/host chromatin accessibility "
                  "(Neuro-2a) — companion evidence to the FOX study (GSE299792)."},
    {"accession": "GSE100611", "species": "HSV-1", "state_context": "lytic",
     "relevance": "ATAC-seq time course, HSV-1-infected primary human fibroblasts "
                  "— accessibility dynamics over the lytic cascade our locks must "
                  "pre-empt."},
    {"accession": "GSE272015", "species": "HSV-1", "state_context": "chromatin",
     "relevance": "Herpesviruses mimic zygotic genome activation — chromatin-mark "
                  "profiling on viral genomes during early infection."},
]


def esummary_gds(gse_number: str) -> dict:
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?"
           + urllib.parse.urlencode({"db": "gds", "id": gse_number, "retmode": "json"}))
    # GEO esummary accepts the numeric part only
    with urllib.request.urlopen(url, timeout=60) as resp:
        data = json.loads(resp.read())["result"]
    uids = data.get("uids", [])
    return data[uids[0]] if uids else {}


def gse_uid(accession: str) -> str | None:
    """Resolve 'GSE18527' to its gds UID (esummary needs the UID)."""
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
           + urllib.parse.urlencode({"db": "gds", "term": f"{accession}[ACCN]",
                                     "retmode": "json"}))
    with urllib.request.urlopen(url, timeout=60) as resp:
        ids = json.loads(resp.read())["esearchresult"]["idlist"]
    return ids[0] if ids else None


def main() -> None:
    parser = argparse.ArgumentParser(description="Register state-linked evidence datasets")
    parser.add_argument("--dry-run", action="store_true",
                        help="Print what would be registered, touch nothing")
    args = parser.parse_args()

    with connect() as conn:
        run_id = start_run(conn, phase=1, script="state_datasets.py",
                           params={"accessions": [d["accession"] for d in CURATED],
                                   "dry_run": args.dry_run})
        try:
            for entry in CURATED:
                acc = entry["accession"]
                uid = gse_uid(acc)
                if uid is None:
                    raise RuntimeError(f"{acc}: not found in GEO — curation error")
                meta = esummary_gds(uid)
                record = {
                    "accession": acc,
                    "species": entry["species"],
                    "host_model": meta.get("taxon"),
                    "state_context": entry["state_context"],
                    "assay": meta.get("gdstype") or None,
                    "title": meta.get("title"),
                    "summary": meta.get("summary"),
                    "n_samples": int(meta.get("n_samples") or 0),
                    "relevance": entry["relevance"],
                }
                if args.dry_run:
                    print(f"[dry] {acc}: {record['title']}")
                    continue
                conn.execute(
                    """INSERT INTO evidence_datasets
                           (accession, species, host_model, state_context, assay,
                            title, summary, n_samples, relevance)
                       VALUES (:accession, :species, :host_model, :state_context,
                               :assay, :title, :summary, :n_samples, :relevance)
                       ON CONFLICT(accession) DO UPDATE SET
                           title = excluded.title, summary = excluded.summary,
                           n_samples = excluded.n_samples,
                           relevance = excluded.relevance""",
                    record,
                )
                print(f"[ok] {acc} ({entry['state_context']}): {record['title'][:70]}")
            finish_run(conn, run_id, ok=True)
        except Exception as exc:  # noqa: BLE001
            finish_run(conn, run_id, ok=False, log=str(exc))
            raise


if __name__ == "__main__":
    main()
