"""Syntactic FASTA validation and lightweight assembly QC (Phase 3).

This module performs *syntactic* checks only. It computes descriptive assembly
statistics (contig count, total bp, GC%, N%, N50, ...) that help a user judge
whether an upload looks like a plausible reconstructed bacterial genome.

It explicitly does NOT prove the genome is Escherichia coli and makes no
species claim. Species handling is a separate, honest user-confirmation gate
(see ``genome_firewall.inference`` and Phase 8).
"""

from __future__ import annotations

import hashlib
import logging
from pathlib import Path

from . import config
from .schemas import QCReport

logger = logging.getLogger(__name__)


def _sha256(path: Path) -> str:
    """Return the SHA-256 hex digest of a file, streamed in chunks."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def compute_n50(contig_lengths: list[int]) -> int:
    """Return the N50 of a list of contig lengths.

    N50 is the length ``L`` such that contigs of length >= ``L`` together cover
    at least half of the total assembly length.
    """
    if not contig_lengths:
        return 0
    ordered = sorted(contig_lengths, reverse=True)
    half = sum(ordered) / 2.0
    running = 0
    for length in ordered:
        running += length
        if running >= half:
            return length
    return ordered[-1]


def _parse_fasta(text: str) -> tuple[list[str], list[str]]:
    """Split raw FASTA text into (headers, sequences-per-record).

    Returns parallel lists; ``sequences[i]`` is the concatenated, upper-cased
    sequence for ``headers[i]`` with whitespace removed.
    """
    headers: list[str] = []
    sequences: list[str] = []
    current: list[str] = []
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if headers:
                sequences.append("".join(current))
                current = []
            headers.append(line[1:].strip())
        elif headers:
            current.append(line.upper())
    if headers:
        sequences.append("".join(current))
    return headers, sequences


def validate_fasta(path: str | Path, original_name: str | None = None) -> QCReport:
    """Validate a FASTA file and compute a structured QC report.

    Args:
        path: Path to the file on disk.
        original_name: Display name to record (e.g. the uploaded filename);
            falls back to the on-disk name. The extension check uses this name.

    Returns:
        A :class:`QCReport`. ``report.valid`` is ``False`` when any hard check
        fails, in which case ``report.errors`` explains why and prediction must
        not proceed.
    """
    path = Path(path)
    display_name = original_name or path.name

    report = QCReport(
        valid=False,
        filename=display_name,
        checksum_sha256="",
        file_bytes=0,
    )

    if not path.exists() or not path.is_file():
        report.errors.append("File does not exist.")
        return report

    file_bytes = path.stat().st_size
    report.file_bytes = file_bytes

    # Extension check uses the display name so uploads keep their real suffix.
    suffix = Path(display_name).suffix.lower()
    if suffix not in config.ALLOWED_FASTA_EXTENSIONS:
        allowed = ", ".join(sorted(config.ALLOWED_FASTA_EXTENSIONS))
        report.errors.append(
            f"Unsupported file extension '{suffix or '(none)'}'. "
            f"Allowed: {allowed}."
        )
        return report

    if file_bytes == 0:
        report.errors.append("File is empty.")
        return report

    if file_bytes > config.MAX_FASTA_BYTES:
        limit_mb = config.MAX_FASTA_BYTES / (1024 * 1024)
        report.errors.append(
            f"File is {file_bytes / (1024 * 1024):.1f} MB, exceeding the "
            f"{limit_mb:.0f} MB limit."
        )
        return report

    report.checksum_sha256 = _sha256(path)

    # Reject binary / undecodable content.
    raw = path.read_bytes()
    if b"\x00" in raw:
        report.errors.append("File contains null bytes (looks binary).")
        return report
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError:
        report.errors.append("File is not valid UTF-8 text.")
        return report

    if not text.lstrip().startswith(">"):
        report.errors.append("No FASTA header found (must start with '>').")
        return report

    headers, sequences = _parse_fasta(text)
    if not headers:
        report.errors.append("No FASTA records found.")
        return report

    contig_lengths: list[int] = []
    total_bases = 0
    valid_count = 0
    invalid_count = 0
    n_count = 0
    gc_count = 0

    for seq in sequences:
        contig_lengths.append(len(seq))
        for base in seq:
            total_bases += 1
            if base in config.VALID_NUCLEOTIDES:
                valid_count += 1
                if base == "N":
                    n_count += 1
                elif base in ("G", "C"):
                    gc_count += 1
            else:
                invalid_count += 1

    report.num_records = len(headers)
    report.total_bases = total_bases

    if total_bases == 0:
        report.errors.append("FASTA records contain no sequence data.")
        return report

    invalid_fraction = invalid_count / total_bases
    if invalid_fraction > config.MAX_INVALID_CHAR_FRACTION:
        report.errors.append(
            f"{invalid_fraction:.1%} of characters are not valid nucleotides "
            f"(limit {config.MAX_INVALID_CHAR_FRACTION:.0%})."
        )
        return report

    if total_bases < config.MIN_TOTAL_BASES:
        report.errors.append(
            f"Only {total_bases} bp of sequence; need at least "
            f"{config.MIN_TOTAL_BASES} bp."
        )
        return report

    # Descriptive statistics. GC% and N% are computed over valid nucleotides.
    non_n_valid = valid_count - n_count
    report.gc_percent = round(100.0 * gc_count / non_n_valid, 2) if non_n_valid else 0.0
    report.n_percent = round(100.0 * n_count / valid_count, 2) if valid_count else 0.0
    report.shortest_contig = min(contig_lengths)
    report.longest_contig = max(contig_lengths)
    report.n50 = compute_n50(contig_lengths)

    if 0 < invalid_count:
        report.warnings.append(
            f"{invalid_count} non-standard characters ignored in statistics."
        )
    if report.n_percent > 10.0:
        report.warnings.append(
            f"High ambiguous-base content (N = {report.n_percent}%); assembly "
            "may be low quality."
        )

    report.valid = True
    logger.info(
        "FASTA validated: %s (%d records, %d bp, GC %.1f%%)",
        display_name,
        report.num_records,
        report.total_bases,
        report.gc_percent,
    )
    return report
