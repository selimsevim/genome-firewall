"""Optional explanation-layer tests (Phase 16 / 14).

These never call OpenAI; they verify the deterministic fallback and that the
app functions without an API key.
"""

from __future__ import annotations

from genome_firewall import config, explain, inference


def test_openai_not_available_without_key(monkeypatch):
    monkeypatch.delenv("OPENAI_API_KEY", raising=False)
    assert explain.openai_available() is False


def test_static_explanation_mentions_warning(bundle):
    rep = inference.predict_from_markers(["blaTEM-1", "tet(A)"], bundle=bundle).to_dict()
    text = explain.static_explanation(rep)
    assert config.LAB_CONFIRMATION_WARNING in text
    for drug in config.SUPPORTED_DRUGS:
        assert drug in text


def test_llm_explanation_falls_back_without_key(monkeypatch, bundle):
    monkeypatch.delenv("OPENAI_API_KEY", raising=False)
    rep = inference.predict_from_markers(["blaTEM-1"], bundle=bundle).to_dict()
    # With no key, llm_explanation must return the static explanation, not raise.
    assert explain.llm_explanation(rep) == explain.static_explanation(rep)


def test_static_explanation_species_not_confirmed(bundle):
    rep = inference.predict_from_markers(
        ["blaTEM-1"], species_confirmed=False, bundle=bundle
    ).to_dict()
    text = explain.static_explanation(rep)
    assert "not confirmed" in text.lower()
