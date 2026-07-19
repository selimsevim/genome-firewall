"""Model-association evidence reporting (Phase 7).

For a logistic-regression model with binary presence/absence features, a present
feature contributes approximately its coefficient to the linear decision score.
We surface those coefficients purely as *statistical model associations* and
never as proven biological mechanisms.

There is no curated, drug-specific causal marker map in this prototype; a
positive coefficient does not establish that a marker causes resistance to a
particular antibiotic.
"""

from __future__ import annotations

from . import config

# Magnitude above which a present association is considered "strong" when
# judging conflicting evidence.
_STRONG_ASSOCIATION = 0.5

ASSOCIATION_DISCLAIMER = (
    "Feature weights are statistical model associations, not proven biological "
    "mechanisms. No curated drug-specific causal marker map is used."
)


def coefficient_map(model, feature_names: list[str]) -> dict[str, float]:
    """Return {feature_name: coefficient} for a fitted linear model."""
    coefs = model.coef_[0]
    return {name: float(coef) for name, coef in zip(feature_names, coefs)}


def present_associations(
    coefficients: dict[str, float],
    present_markers: list[str],
    top_n: int = config.TOP_ASSOCIATIONS,
) -> tuple[list[dict], list[dict]]:
    """Rank present markers by their signed model association.

    Args:
        coefficients: feature -> coefficient for one antibiotic model.
        present_markers: recognized markers detected in this genome.
        top_n: how many to return per direction.

    Returns:
        (positive, negative) lists of ``{"marker", "coefficient", "direction"}``
        dicts. ``positive`` pushes toward resistance, ``negative`` toward
        susceptibility, each sorted by magnitude (descending).
    """
    positive: list[dict] = []
    negative: list[dict] = []
    for marker in present_markers:
        coef = coefficients.get(marker, 0.0)
        if coef > 0:
            positive.append(
                {
                    "marker": marker,
                    "coefficient": round(coef, 4),
                    "direction": "toward_resistant",
                }
            )
        elif coef < 0:
            negative.append(
                {
                    "marker": marker,
                    "coefficient": round(coef, 4),
                    "direction": "toward_susceptible",
                }
            )
    positive.sort(key=lambda item: item["coefficient"], reverse=True)
    negative.sort(key=lambda item: item["coefficient"])
    return positive[:top_n], negative[:top_n]


def categorize_evidence(
    known_markers: list[str],
    positive: list[dict],
    negative: list[dict],
    no_call: bool,
    response: str,
) -> str:
    """Assign a human-readable evidence category for one antibiotic result."""
    if not known_markers:
        return config.EvidenceCategory.NO_MARKER

    if no_call:
        # A no-call with recognized markers means the evidence did not resolve.
        return config.EvidenceCategory.CONFLICTING

    if response == config.RESPONSE_FAIL:
        # A resistance call explained by a present positively-weighted marker.
        if positive:
            return config.EvidenceCategory.MARKER_AND_ASSOCIATION
        # Resistance driven by the model without a positive present marker.
        return config.EvidenceCategory.ASSOCIATION_ONLY

    # RESPONSE_WORK: flag the tension when a strong resistance-associated marker
    # was detected yet the model still predicts susceptibility.
    top_pos = positive[0]["coefficient"] if positive else 0.0
    if top_pos >= _STRONG_ASSOCIATION:
        return config.EvidenceCategory.CONFLICTING
    return config.EvidenceCategory.ASSOCIATION_ONLY
