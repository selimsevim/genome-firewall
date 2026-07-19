"""Shared pytest fixtures and synthetic AMRFinderPlus data.

All tests run fully offline: no network, no Docker, no real AMRFinderPlus.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from genome_firewall import config  # noqa: E402
from genome_firewall.inference import load_bundle  # noqa: E402

# AMRFinderPlus 4.x TSV header (tab separated).
AMRFINDER_HEADER = "\t".join(
    [
        "Protein identifier",
        "Contig id",
        "Start",
        "Stop",
        "Strand",
        "Element symbol",
        "Element name",
        "Scope",
        "Element type",
        "Element subtype",
        "Class",
        "Subclass",
        "Method",
        "Target length",
        "Reference sequence length",
        "% Coverage of reference sequence",
        "% Identity to reference sequence",
        "Alignment length",
        "Accession of closest sequence",
        "Name of closest sequence",
        "HMM id",
        "HMM description",
    ]
)


def make_amrfinder_tsv(entries: list[tuple[str, str, str]]) -> str:
    """Build a valid AMRFinderPlus TSV.

    Args:
        entries: list of (element_symbol, element_type, element_subtype).
    """
    lines = [AMRFINDER_HEADER]
    for symbol, etype, esubtype in entries:
        row = ["NA"] * 22
        row[1] = "contig_1"
        row[5] = symbol
        row[6] = f"{symbol} description"
        row[7] = "core"
        row[8] = etype
        row[9] = esubtype
        row[10] = "BETA-LACTAM"
        row[12] = "EXACTX" if esubtype != "POINT" else "POINTX"
        lines.append("\t".join(row))
    return "\n".join(lines) + "\n"


@pytest.fixture(scope="session")
def bundle():
    """The trained model bundle (must exist; run src/train.py first)."""
    return load_bundle()


@pytest.fixture(scope="session")
def vocabulary(bundle):
    return list(bundle["vectorizer"].feature_names_)


@pytest.fixture()
def synthetic_tsv():
    """TSV with recognized AMR genes, a point mutation, an unknown gene, and
    VIRULENCE/STRESS rows that must be filtered out."""
    return make_amrfinder_tsv(
        [
            ("blaTEM-1", "AMR", "AMR"),
            ("tet(A)", "AMR", "AMR"),
            ("gyrA_S83L", "AMR", "POINT"),
            ("zzzFakeGene-1", "AMR", "AMR"),  # unknown to the model vocabulary
            ("blaTEM-1", "AMR", "AMR"),  # duplicate -> collapses
            ("stx2", "VIRULENCE", "VIRULENCE"),  # must be dropped
            ("golS", "STRESS", "STRESS"),  # must be dropped
        ]
    )


@pytest.fixture()
def tiny_fasta(tmp_path):
    """A small but valid FASTA file (>= MIN_TOTAL_BASES)."""
    seq = ("ACGTACGTAGCTAGCTAGCATCGATCGATCGTAGCTAGCTAGCTAGCATCGA" * 30)
    content = f">contig_1 test\n{seq}\n>contig_2 test\n{seq}\n"
    path = tmp_path / "tiny.fna"
    path.write_text(content)
    assert len(seq) * 2 >= config.MIN_TOTAL_BASES
    return path
