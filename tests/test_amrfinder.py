"""Mocked AMRFinderPlus execution and cleanup tests (Phase 4 / 14).

No real AMRFinderPlus, Docker, or network is used.
"""

from __future__ import annotations

import subprocess
import tempfile
from pathlib import Path

from genome_firewall import amrfinder
from tests.conftest import make_amrfinder_tsv


def _fake_run_factory(tsv_text: str):
    """Return a fake _run that answers --version and writes TSV for analysis."""

    def fake_run(cmd, timeout):
        if "--version" in cmd:
            return subprocess.CompletedProcess(
                cmd,
                0,
                stdout="Software version: 3.12.8\nDatabase version: 2024-01-31.1\n",
                stderr="",
            )
        # Analysis command: write the TSV to the -o output path.
        out_path = cmd[cmd.index("-o") + 1]
        Path(out_path).write_text(tsv_text)
        return subprocess.CompletedProcess(cmd, 0, stdout="done", stderr="")

    return fake_run


def test_run_amrfinder_success_local(monkeypatch, tiny_fasta):
    tsv = make_amrfinder_tsv([("blaTEM-1", "AMR", "AMR"), ("tet(A)", "AMR", "AMR")])
    monkeypatch.setattr(amrfinder, "_local_binary", lambda: "/usr/bin/amrfinder")
    monkeypatch.setattr(amrfinder, "_run", _fake_run_factory(tsv))

    result = amrfinder.run_amrfinder(tiny_fasta, backend="local")
    assert result.success
    assert result.backend == "local"
    assert "blaTEM-1" in result.tsv_text
    assert result.amrfinder_version == "3.12.8"
    assert result.database_version == "2024-01-31.1"
    assert result.input_checksum
    assert result.timestamp


def test_run_amrfinder_no_backend(tiny_fasta):
    result = amrfinder.run_amrfinder(tiny_fasta, backend="none")
    assert not result.success
    assert result.backend == "none"
    assert result.error
    assert result.tsv_text == ""  # never mock data


def test_run_amrfinder_nonzero_exit(monkeypatch, tiny_fasta):
    def fake_run(cmd, timeout):
        if "--version" in cmd:
            return subprocess.CompletedProcess(cmd, 0, stdout="3.12.8", stderr="")
        return subprocess.CompletedProcess(cmd, 1, stdout="", stderr="boom")

    monkeypatch.setattr(amrfinder, "_local_binary", lambda: "/usr/bin/amrfinder")
    monkeypatch.setattr(amrfinder, "_run", fake_run)
    result = amrfinder.run_amrfinder(tiny_fasta, backend="local")
    assert not result.success
    assert "code 1" in (result.error or "")


def test_run_amrfinder_timeout(monkeypatch, tiny_fasta):
    def fake_run(cmd, timeout):
        if "--version" in cmd:
            return subprocess.CompletedProcess(cmd, 0, stdout="3.12.8", stderr="")
        raise subprocess.TimeoutExpired(cmd, timeout)

    monkeypatch.setattr(amrfinder, "_local_binary", lambda: "/usr/bin/amrfinder")
    monkeypatch.setattr(amrfinder, "_run", fake_run)
    result = amrfinder.run_amrfinder(tiny_fasta, backend="local", timeout=5)
    assert not result.success
    assert "timed out" in (result.error or "").lower()


def test_temp_dir_cleanup(monkeypatch, tiny_fasta):
    tsv = make_amrfinder_tsv([("blaTEM-1", "AMR", "AMR")])
    monkeypatch.setattr(amrfinder, "_local_binary", lambda: "/usr/bin/amrfinder")
    monkeypatch.setattr(amrfinder, "_run", _fake_run_factory(tsv))

    tmp_root = Path(tempfile.gettempdir())
    before = set(tmp_root.glob("genome_firewall_amr_*"))
    amrfinder.run_amrfinder(tiny_fasta, backend="local")
    after = set(tmp_root.glob("genome_firewall_amr_*"))
    assert before == after, "temporary AMRFinderPlus work directory was not cleaned up"


def test_parse_versions():
    sw, db = amrfinder._parse_versions("Software version: 4.0.19\nDatabase version: 2024-05-02.1")
    assert sw == "4.0.19"
    assert db == "2024-05-02.1"


def test_analysis_command_shape():
    work = Path("/tmp/work")
    cmd = amrfinder._analysis_command("docker", work)
    assert "amrfinder" in cmd
    assert "--organism" in cmd
    assert amrfinder.config.AMRFINDER_ORGANISM in cmd
    assert "-o" in cmd
