"""End-to-end integration test with a synthetic FASTA and mocked AMRFinderPlus.

No network, no Docker, no real AMRFinderPlus (Phase 14).
"""

from __future__ import annotations

import subprocess
from pathlib import Path

from genome_firewall import amrfinder, config, pipeline
from tests.conftest import make_amrfinder_tsv


def _mock_amrfinder(monkeypatch, tsv_text: str) -> None:
    def fake_run(cmd, timeout):
        if "--version" in cmd:
            return subprocess.CompletedProcess(
                cmd, 0, stdout="Software version: 3.12.8\nDatabase version: 2024-01-31.1\n", stderr=""
            )
        out_path = cmd[cmd.index("-o") + 1]
        Path(out_path).write_text(tsv_text)
        return subprocess.CompletedProcess(cmd, 0, stdout="ok", stderr="")

    monkeypatch.setattr(amrfinder, "_local_binary", lambda: "/usr/bin/amrfinder")
    monkeypatch.setattr(amrfinder, "_run", fake_run)


def test_full_pipeline_confirmed(monkeypatch, tiny_fasta):
    tsv = make_amrfinder_tsv(
        [
            ("blaTEM-1", "AMR", "AMR"),
            ("tet(A)", "AMR", "AMR"),
            ("gyrA_S83L", "AMR", "POINT"),
            ("parC_S80I", "AMR", "POINT"),
            ("stx2", "VIRULENCE", "VIRULENCE"),  # must be dropped
        ]
    )
    _mock_amrfinder(monkeypatch, tsv)

    stages: list[str] = []
    report = pipeline.analyze_fasta(
        tiny_fasta,
        original_name="tiny.fna",
        species_confirmed=True,
        on_stage=stages.append,
    )
    d = report.to_dict()

    assert stages == list(pipeline.STAGES)  # all four stages ran in order
    assert d["qc"]["valid"]
    assert d["amrfinder"]["success"]
    assert d["amrfinder"]["amrfinder_version"] == "3.12.8"
    assert "stx2" not in d["markers"]["detected_markers"]
    assert "blaTEM-1" in d["markers"]["known_model_markers"]
    # Strong resistance markers -> confident calls.
    for pred in d["predictions"]:
        assert pred["predicted_response"] == config.RESPONSE_FAIL
        assert not pred["no_call"]


def test_full_pipeline_species_not_confirmed(monkeypatch, tiny_fasta):
    tsv = make_amrfinder_tsv([("blaTEM-1", "AMR", "AMR")])
    _mock_amrfinder(monkeypatch, tsv)
    report = pipeline.analyze_fasta(tiny_fasta, species_confirmed=False)
    for pred in report.predictions:
        assert pred["no_call"]
        assert pred["no_call_reason"] == config.NoCallReason.SPECIES_NOT_CONFIRMED


def test_full_pipeline_invalid_fasta_skips_amrfinder(monkeypatch, tmp_path):
    # An invalid FASTA must never reach AMRFinderPlus.
    def boom(cmd, timeout):
        raise AssertionError("AMRFinderPlus must not run on an invalid FASTA")

    monkeypatch.setattr(amrfinder, "_local_binary", lambda: "/usr/bin/amrfinder")
    monkeypatch.setattr(amrfinder, "_run", boom)

    bad = tmp_path / "bad.fna"
    bad.write_text("not a fasta at all")
    report = pipeline.analyze_fasta(bad, species_confirmed=True)
    d = report.to_dict()
    assert not d["qc"]["valid"]
    for pred in d["predictions"]:
        assert pred["no_call_reason"] == config.NoCallReason.FASTA_QC_FAILED


def test_full_pipeline_no_backend_is_no_call(monkeypatch, tiny_fasta):
    # No AMRFinderPlus backend -> AMRFINDER_FAILED, never mock data.
    monkeypatch.setattr(amrfinder, "detect_backend", lambda: "none")
    monkeypatch.setattr(amrfinder, "_local_binary", lambda: None)
    monkeypatch.setattr(amrfinder, "_docker_available", lambda: False)
    report = pipeline.analyze_fasta(tiny_fasta, species_confirmed=True)
    for pred in report.predictions:
        assert pred["no_call"]
        assert pred["no_call_reason"] == config.NoCallReason.AMRFINDER_FAILED
