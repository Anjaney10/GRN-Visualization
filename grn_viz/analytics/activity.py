"""Lightweight decoupleR-style TF regulon activity scoring from DE log2FC tables."""

from __future__ import annotations

import math
from dataclasses import dataclass

from grn_viz.causal.inference import _betainc, benjamini_hochberg
from grn_viz.core.network import GRNNetwork
from grn_viz.core.schema import ConsensusSign


@dataclass(frozen=True)
class RegulonActivityRow:
    """Inferred regulator activity from its signed targets' differential expression."""

    regulator: str
    n_targets_matched: int
    activation_targets: int
    inhibition_targets: int
    weighted_mean_score: float
    t_stat: float
    p_value: float
    fdr: float
    inferred_state: str  # "active" | "repressed" | "neutral"


def _t_two_sided_pvalue(t_val: float, df: int) -> float:
    if df <= 0:
        return 1.0
    t_sq = t_val * t_val
    x = df / (df + t_sq)
    return max(0.0, min(1.0, _betainc(0.5 * df, 0.5, x)))


def score_regulon_activity(
    network: GRNNetwork,
    de_table: dict[str, tuple[float, float | None]],
    *,
    min_targets: int = 3,
    fdr_threshold: float = 0.05,
    conflict_mode: str = "exclude",
) -> list[RegulonActivityRow]:
    """Estimate TF/regulator activity via a pure-Python univariate signed model.

    For each regulator ``r`` with signed targets ``t_i`` having edge weight
    ``w_i in {+1, -1}`` (or net fraction when ``conflict_mode='net'``) and
    observed differential expression ``y_i = log2FC(t_i)``:
    - Computes the signed weighted mean ``score = sum(w_i * y_i) / sum(|w_i|)``
      and tests ``H0: mean(sign_i * y_i) = 0`` via a one-sample Student-*t* test
      with Benjamini-Hochberg FDR adjustment across all tested regulators.
    """
    if conflict_mode not in ("exclude", "net"):
        raise ValueError("conflict_mode must be 'exclude' or 'net'.")

    grouped: dict[str, list[tuple[float, float, int]]] = {}
    for edge in network.aggregated_edges():
        obs = de_table.get(edge.target.upper())
        if obs is None:
            continue
        logfc, _ = obs
        if edge.consensus_sign == ConsensusSign.ACTIVATION:
            w = 1.0
            sign_tag = 1
        elif edge.consensus_sign == ConsensusSign.INHIBITION:
            w = -1.0
            sign_tag = -1
        elif edge.consensus_sign == ConsensusSign.CONFLICT and conflict_mode == "net":
            denom = edge.activation_count + edge.inhibition_count
            w = (edge.activation_count - edge.inhibition_count) / denom if denom else 0.0
            if abs(w) < 1e-12:
                continue
            sign_tag = 1 if w > 0 else -1
        else:
            continue
        grouped.setdefault(edge.source, []).append((w, logfc, sign_tag))

    raw_rows: list[tuple[str, int, int, int, float, float, float]] = []
    for reg in sorted(grouped.keys()):
        items = grouped[reg]
        if len(items) < min_targets:
            continue
        act_cnt = sum(1 for _, _, s in items if s > 0)
        inh_cnt = sum(1 for _, _, s in items if s < 0)
        signed_vals = [w * y for w, y, _ in items]
        w_abs_sum = sum(abs(w) for w, _, _ in items)
        mean_score = sum(signed_vals) / w_abs_sum if w_abs_sum > 0 else 0.0

        n = len(signed_vals)
        sample_mean = sum(signed_vals) / n
        variance = sum((v - sample_mean) ** 2 for v in signed_vals) / max(1, n - 1)
        se = math.sqrt(variance / n) if variance > 0 else 0.0
        if se > 1e-12:
            t_stat = sample_mean / se
            p_val = _t_two_sided_pvalue(t_stat, n - 1)
        elif abs(sample_mean) > 1e-12:
            t_stat = math.copysign(100.0, sample_mean)
            p_val = 0.0
        else:
            t_stat = 0.0
            p_val = 1.0

        raw_rows.append((reg, n, act_cnt, inh_cnt, mean_score, t_stat, p_val))

    fdrs = benjamini_hochberg([r[6] for r in raw_rows])
    results: list[RegulonActivityRow] = []
    for (reg, n, act_cnt, inh_cnt, score, t_stat, p_val), q_val in zip(raw_rows, fdrs):
        if q_val <= fdr_threshold and score > 0:
            state = "active"
        elif q_val <= fdr_threshold and score < 0:
            state = "repressed"
        else:
            state = "neutral"
        results.append(
            RegulonActivityRow(
                regulator=reg,
                n_targets_matched=n,
                activation_targets=act_cnt,
                inhibition_targets=inh_cnt,
                weighted_mean_score=round(score, 4),
                t_stat=round(t_stat, 3),
                p_value=p_val,
                fdr=q_val,
                inferred_state=state,
            )
        )

    results.sort(key=lambda r: (r.fdr, -abs(r.weighted_mean_score), r.regulator))
    return results
