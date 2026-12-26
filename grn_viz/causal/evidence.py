"""Epistemic evidence tiering and conflict auditing for GRN edges.

Clearly distinguishes interventional validation, curated literature, manual
assertions, binding priors, and observational statistical inference instead of
presenting all directed edges as equally causal.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from grn_viz.core.network import GRNNetwork
from grn_viz.core.schema import AggregatedEdge, ConsensusSign, EvidenceTier

TIER_BASE_SCORES: dict[EvidenceTier, float] = {
    EvidenceTier.INTERVENTIONAL: 1.00,
    EvidenceTier.CURATED_LITERATURE: 0.70,
    EvidenceTier.USER_MANUAL: 0.55,
    EvidenceTier.BINDING_PRIOR: 0.40,
    EvidenceTier.STATISTICAL_INFERRED: 0.25,
}


@dataclass(frozen=True)
class EdgeEvidenceSummary:
    """Interpretable causal/epistemic summary for one aggregated directed edge."""

    source: str
    target: str
    consensus_sign: ConsensusSign
    highest_tier: EvidenceTier
    db_count: int
    ref_count: int
    activation_count: int
    inhibition_count: int
    unknown_count: int
    sign_agreement: float | None  # act / (act + inh); None if no signed records
    has_conflict: bool
    strength_score: float  # Transparent heuristic in [0.0, 1.0]
    epistemic_label: str


def score_edge_evidence(edge: AggregatedEdge) -> EdgeEvidenceSummary:
    """Compute a transparent heuristic evidence summary for ``edge``.

    Formula:
    - Starts from ``TIER_BASE_SCORES[highest_tier]`` (up to ``1.0``).
    - Adds small diminishing bonuses for multi-database corroboration
      (up to ``+0.12``) and literature reference count (up to ``+0.12``).
    - Applies a ``0.65`` uncertainty penalty when activation and inhibition
      records conflict.
    - Clamped to ``[0.0, 1.0]``.
    """
    highest_tier = max(
        edge.evidence_tiers,
        key=lambda t: TIER_BASE_SCORES.get(t, 0.0),
    ) if edge.evidence_tiers else EvidenceTier.STATISTICAL_INFERRED

    base = TIER_BASE_SCORES.get(highest_tier, 0.25)
    db_count = len(edge.databases)
    ref_count = edge.total_references
    signed_total = edge.activation_count + edge.inhibition_count
    sign_agreement = (edge.activation_count / signed_total) if signed_total > 0 else None

    db_bonus = min(0.12, max(0, db_count - 1) * 0.06)
    ref_bonus = min(0.12, math.log1p(ref_count) * 0.05)
    raw_score = base + db_bonus + ref_bonus
    if edge.has_conflict:
        raw_score *= 0.65
    score = round(min(1.0, max(0.0, raw_score)), 3)

    if edge.has_conflict:
        label = f"Conflict (+{edge.activation_count} / -{edge.inhibition_count})"
    elif highest_tier == EvidenceTier.INTERVENTIONAL:
        label = "Interventional-validated"
    elif highest_tier == EvidenceTier.CURATED_LITERATURE:
        if db_count >= 2:
            label = "Curated (multi-DB)"
        elif ref_count >= 2:
            label = "Curated (multi-paper)"
        else:
            label = "Curated (single source)"
    elif highest_tier == EvidenceTier.USER_MANUAL:
        label = "User-curated"
    elif highest_tier == EvidenceTier.BINDING_PRIOR:
        label = "Binding prior (unsigned/non-causal alone)"
    else:
        label = "Inferred (observational)"

    return EdgeEvidenceSummary(
        source=edge.source,
        target=edge.target,
        consensus_sign=edge.consensus_sign,
        highest_tier=highest_tier,
        db_count=db_count,
        ref_count=ref_count,
        activation_count=edge.activation_count,
        inhibition_count=edge.inhibition_count,
        unknown_count=edge.unknown_count,
        sign_agreement=(round(sign_agreement, 3) if sign_agreement is not None else None),
        has_conflict=edge.has_conflict,
        strength_score=score,
        epistemic_label=label,
    )


def assess_network_evidence(network: GRNNetwork) -> list[EdgeEvidenceSummary]:
    """Return evidence summaries for all edges sorted by descending strength."""
    summaries = [score_edge_evidence(edge) for edge in network.aggregated_edges()]
    summaries.sort(key=lambda s: (-s.strength_score, -s.ref_count, s.source, s.target))
    return summaries


def summarize_conflicts(network: GRNNetwork) -> list[EdgeEvidenceSummary]:
    """Return all edges carrying conflicting activation and inhibition evidence."""
    conflicts = [
        score_edge_evidence(edge)
        for edge in network.aggregated_edges()
        if edge.has_conflict
    ]
    conflicts.sort(
        key=lambda s: (-(s.activation_count + s.inhibition_count), -s.ref_count, s.source, s.target)
    )
    return conflicts
