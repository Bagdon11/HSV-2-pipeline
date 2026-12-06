"""HSV-2 latency-control research platform.

Phase map:
  1  ingest.py        build the labelled latent/lytic/reactivation-competent dataset
  2  scoring.py       EVO 2 master-switch scoring of regulatory regions
  3  design.py        generative candidate lock designs
  4  rank.py          multi-dimensional design scoring + ranking
  5  report.py        assemble the no-lab research dossier
"""

__version__ = "0.1.0"
