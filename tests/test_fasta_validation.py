"""FASTA validation and rejection tests (Phase 3 / 14)."""

from __future__ import annotations

from genome_firewall import config
from genome_firewall.fasta_validation import compute_n50, validate_fasta


def test_valid_fasta_passes(tiny_fasta):
    report = validate_fasta(tiny_fasta)
    assert report.valid
    assert report.num_records == 2
    assert report.total_bases > config.MIN_TOTAL_BASES
    assert 0 <= report.gc_percent <= 100
    assert report.n50 > 0
    assert report.checksum_sha256


def test_rejects_bad_extension(tmp_path):
    path = tmp_path / "genome.txt"
    path.write_text(">c1\nACGTACGT\n")
    report = validate_fasta(path)
    assert not report.valid
    assert any("extension" in e.lower() for e in report.errors)


def test_rejects_empty_file(tmp_path):
    path = tmp_path / "empty.fna"
    path.write_text("")
    report = validate_fasta(path)
    assert not report.valid
    assert any("empty" in e.lower() for e in report.errors)


def test_rejects_binary(tmp_path):
    path = tmp_path / "binary.fna"
    path.write_bytes(b">c1\n\x00\x01\x02\x03binary\n")
    report = validate_fasta(path)
    assert not report.valid
    assert any("binary" in e.lower() or "null" in e.lower() for e in report.errors)


def test_rejects_missing_header(tmp_path):
    path = tmp_path / "noheader.fna"
    path.write_text("ACGTACGTACGT\nACGTACGT\n")
    report = validate_fasta(path)
    assert not report.valid
    assert any("header" in e.lower() for e in report.errors)


def test_rejects_no_sequence(tmp_path):
    path = tmp_path / "noseq.fna"
    path.write_text(">c1 only header\n>c2 another\n")
    report = validate_fasta(path)
    assert not report.valid


def test_rejects_excessive_invalid_chars(tmp_path):
    path = tmp_path / "junk.fna"
    path.write_text(">c1\n" + ("XZQJXZQJ" * 300) + "\n")
    report = validate_fasta(path)
    assert not report.valid
    assert any("valid nucleotide" in e.lower() for e in report.errors)


def test_rejects_oversized(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "MAX_FASTA_BYTES", 100)
    path = tmp_path / "big.fna"
    path.write_text(">c1\n" + ("ACGT" * 1000) + "\n")
    report = validate_fasta(path)
    assert not report.valid
    assert any("limit" in e.lower() or "exceed" in e.lower() for e in report.errors)


def test_accepts_iupac_ambiguity(tmp_path):
    path = tmp_path / "iupac.fna"
    path.write_text(">c1\n" + ("ACGTNRYSWKMBDHV" * 100) + "\n")
    report = validate_fasta(path)
    assert report.valid
    assert report.n_percent > 0


def test_original_name_used_for_extension(tmp_path):
    # A file on disk without a FASTA suffix but an uploaded .fna name.
    path = tmp_path / "tmpupload"
    path.write_text(">c1\n" + ("ACGT" * 400) + "\n")
    report = validate_fasta(path, original_name="genome.fna")
    assert report.valid
    assert report.filename == "genome.fna"


def test_n50_computation():
    assert compute_n50([]) == 0
    assert compute_n50([100]) == 100
    # lengths 50,40,30,20,10 total=150 half=75 -> 50 then 90>=75 => 40
    assert compute_n50([50, 40, 30, 20, 10]) == 40
