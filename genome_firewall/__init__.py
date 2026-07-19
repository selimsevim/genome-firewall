"""Genome Firewall - a research prototype for E. coli AMR response prediction.

Pipeline: uploaded FASTA -> syntactic validation -> AMRFinderPlus ->
AMR marker extraction -> vocabulary normalization -> one calibrated
logistic-regression model per antibiotic -> likely to fail / likely to work /
no-call -> evidence report -> mandatory laboratory-confirmation warning.

This tool never provides treatment or dosage advice, never claims clinical
validity, never identifies species, and never suggests organism modification.
"""

from __future__ import annotations

from . import config
from .schemas import (
    AMRFinderResult,
    AntibioticPrediction,
    GenomeReport,
    MarkerExtraction,
    QCReport,
)

__version__ = "0.2.0"

__all__ = [
    "config",
    "QCReport",
    "AMRFinderResult",
    "MarkerExtraction",
    "AntibioticPrediction",
    "GenomeReport",
]
