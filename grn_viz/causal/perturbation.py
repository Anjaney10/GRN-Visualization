"""In-silico signed perturbation propagation and KO/DE validation."""

from __future__ import annotations

import csv
import io
import math
from collections import deque
from dataclasses import dataclass

from grn_viz.core.network import GRNNetwork
from grn_viz.core.schema import (
    AggregatedEdge,
    ConsensusSign,
    EvidenceRecord,
    EvidenceTier,
    InteractionSign,
    Species,
)


@dataclass(frozen=True)
class PerturbationGeneResult:
    """Simulated steady-state shift for one gene under perturbation."""

    gene: str
    score: float
    direction: str  # "up" | "down" | "neutral"
    shortest_distance: int | None
    reached_via_conflict: bool


@dataclass(frozen=True)
class PerturbationReport:
    """Output of an in-silico knockout / overexpression simulation."""

    perturbations: dict[str, float]
    conflict_mode: str
    damping: float
    steps: int
    results: list[PerturbationGeneResult]


@dataclass(frozen=True)
class ValidationEntry:
    """Comparison of predicted vs observed differential expression for one target."""

    target: str
    predicted_sign: str  # "activation" | "inhibition" | "unknown" | "conflict"
    observed_log2fc: float
    observed_padj: float | None
    observed_direction: str  # "up" | "down" | "ns"
    status: str  # "concordant" | "discordant" | "untested_sign" | "not_significant"


@dataclass(frozen=True)
class ValidationReport:
    """Benchmark metrics comparing GRN predictions against a KO/KD DE table."""

    perturbed_gene: str
    perturbation_kind: str
    concordant: int
    discordant: int
    not_significant: int
    untested_sign: int
    sign_concordance: float | None
    entries: list[ValidationEntry]


def _edge_weight(edge: AggregatedEdge, conflict_mode: str) -> float:
    if edge.consensus_sign == ConsensusSign.ACTIVATION:
        return 1.0
    if edge.consensus_sign == ConsensusSign.INHIBITION:
        return -1.0
    if edge.consensus_sign == ConsensusSign.CONFLICT:
        if conflict_mode == "net":
            denom = edge.activation_count + edge.inhibition_count
            return (edge.activation_count - edge.inhibition_count) / denom if denom else 0.0
        return 0.0
    return 0.0


def simulate_perturbation(
    network: GRNNetwork,
    perturbations: dict[str, float],
    *,
    steps: int = 4,
    damping: float = 0.65,
    conflict_mode: str = "exclude",
    neutral_threshold: float = 1e-4,
) -> PerturbationReport:
    """Simulate signed knockout (``-1``) or overexpression (``+1``) propagation.

    Uses damped linear signal diffusion ``x_{t+1} = p + damping * W^T x_t`` where
    each node's outgoing weights are scaled by ``1 / max(1, out_degree)`` or
    incoming fan-in ``1 / max(1, in_degree)`` (here incoming-normalized so hubs
    don't explode feedback loops exponentially!).
    """
    if conflict_mode not in ("exclude", "net"):
        raise ValueError("conflict_mode must be 'exclude' or 'net'.")

    resolved_p: dict[str, float] = {}
    for raw_gene, val in perturbations.items():
        sym = network.resolve_symbol(raw_gene)
        if sym is not None:
            resolved_p[sym] = float(val)

    edges = network.aggregated_edges()
    in_active: dict[str, list[tuple[str, float, bool]]] = {}
    adj: dict[str, list[str]] = {}
    conflict_nodes: set[str] = set()

    for e in edges:
        adj.setdefault(e.source, []).append(e.target)
        if e.has_conflict:
            conflict_nodes.add(e.target)
        w = _edge_weight(e, conflict_mode)
        if abs(w) > 1e-12:
            in_active.setdefault(e.target, []).append((e.source, w, e.has_conflict))

    # Shortest directed distance from any perturbed seed gene.
    distances: dict[str, int] = {g: 0 for g in resolved_p}
    queue: deque[str] = deque(resolved_p.keys())
    while queue:
        node = queue.popleft()
        d = distances[node]
        for nxt in adj.get(node, ()):
            if nxt not in distances:
                distances[nxt] = d + 1
                queue.append(nxt)

    nodes = network.node_symbols()
    state: dict[str, float] = {n: resolved_p.get(n, 0.0) for n in nodes}
    for _ in range(max(1, steps)):
        next_state: dict[str, float] = {}
        for node in nodes:
            base = resolved_p.get(node, 0.0)
            incoming = in_active.get(node, ())
            if incoming:
                scale = 1.0 / len(incoming)
                propagated = sum(state.get(src, 0.0) * w for src, w, _ in incoming) * scale
            else:
                propagated = 0.0
            next_state[node] = base + damping * propagated
        state = next_state

    results: list[PerturbationGeneResult] = []
    for node in nodes:
        if node in resolved_p:
            continue
        score = state.get(node, 0.0)
        if abs(score) <= neutral_threshold:
            continue
        direction = "up" if score > 0 else "down"
        results.append(
            PerturbationGeneResult(
                gene=node,
                score=round(score, 4),
                direction=direction,
                shortest_distance=distances.get(node),
                reached_via_conflict=(node in conflict_nodes),
            )
        )

    results.sort(key=lambda r: (-abs(r.score), r.shortest_distance or 999, r.gene))
    return PerturbationReport(
        perturbations=resolved_p,
        conflict_mode=conflict_mode,
        damping=damping,
        steps=steps,
        results=results,
    )


def parse_de_table(text: str) -> dict[str, tuple[float, float | None]]:
    """Parse a differential expression TSV/CSV table into ``{gene: (log2fc, padj)}``."""
    cleaned = text.lstrip("\ufeff")
    if not cleaned.strip():
        raise ValueError("Differential expression table is empty.")
    first = "\n".join(cleaned.splitlines()[:5])
    delimiter = "\t" if first.count("\t") >= first.count(",") else ","
    reader = csv.reader(io.StringIO(cleaned, newline=""), delimiter=delimiter)
    rows = [[c.strip() for c in r] for r in reader if any(c.strip() for c in r)]
    if len(rows) < 2:
        raise ValueError("DE table must include a header row and at least one gene row.")

    headers = [h.lower() for h in rows[0]]

    def find_col(names: set[str]) -> int | None:
        for idx, h in enumerate(headers):
            if h in names:
                return idx
        return None

    gene_i = find_col({"gene", "symbol", "target", "gene_symbol", "id"})
    fc_i = find_col({"log2fc", "logfc", "log2foldchange", "fc", "lfc"})
    padj_i = find_col({"padj", "fdr", "qval", "qvalue", "adj.p.val", "pvalue", "pval"})
    if gene_i is None or fc_i is None:
        raise ValueError("DE table requires gene/symbol and log2fc/logfc columns.")

    out: dict[str, tuple[float, float | None]] = {}
    for row in rows[1:]:
        if gene_i >= len(row) or fc_i >= len(row):
            continue
        gene = row[gene_i]
        if not gene:
            continue
        try:
            fc = float(row[fc_i])
            if math.isnan(fc) or math.isinf(fc):
                continue
        except ValueError:
            continue
        padj: float | None = None
        if padj_i is not None and padj_i < len(row) and row[padj_i]:
            try:
                p_val = float(row[padj_i])
                if not math.isnan(p_val):
                    padj = p_val
            except ValueError:
                pass
        out[gene.upper()] = (fc, padj)
    return out


def validate_with_perturbation_data(
    network: GRNNetwork,
    perturbed_gene: str,
    de_table: dict[str, tuple[float, float | None]],
    *,
    perturbation_kind: str = "knockout",
    logfc_threshold: float = 0.5,
    padj_threshold: float = 0.05,
) -> ValidationReport:
    """Validate direct outgoing edges of ``perturbed_gene`` against KO/OE DE results.

    For a **knockout / knockdown**, an *activation* edge predicts target
    downregulation (``log2FC < 0``) while an *inhibition* edge predicts
    upregulation (``log2FC > 0``). Signs invert for **overexpression**.
    """
    if perturbation_kind not in ("knockout", "overexpression"):
        raise ValueError("perturbation_kind must be 'knockout' or 'overexpression'.")

    canonical = network.resolve_symbol(perturbed_gene)
    if canonical is None:
        return ValidationReport(perturbed_gene, perturbation_kind, 0, 0, 0, 0, None, [])

    p_sign = -1 if perturbation_kind == "knockout" else 1
    edges = [e for e in network.aggregated_edges() if e.source == canonical]

    entries: list[ValidationEntry] = []
    concordant = discordant = not_sig = untested = 0

    for edge in edges:
        obs = de_table.get(edge.target.upper())
        if obs is None:
            continue
        logfc, padj = obs
        is_sig = abs(logfc) >= logfc_threshold and (padj is None or padj <= padj_threshold)
        if not is_sig:
            obs_dir = "ns"
        else:
            obs_dir = "up" if logfc > 0 else "down"

        if edge.consensus_sign not in (ConsensusSign.ACTIVATION, ConsensusSign.INHIBITION):
            status = "untested_sign"
            untested += 1
        elif obs_dir == "ns":
            status = "not_significant"
            not_sig += 1
        else:
            edge_dir = 1 if edge.consensus_sign == ConsensusSign.ACTIVATION else -1
            expected = edge_dir * p_sign
            actual = 1 if obs_dir == "up" else -1
            if expected == actual:
                status = "concordant"
                concordant += 1
            else:
                status = "discordant"
                discordant += 1

        entries.append(
            ValidationEntry(
                target=edge.target,
                predicted_sign=edge.consensus_sign.value,
                observed_log2fc=round(logfc, 4),
                observed_padj=padj,
                observed_direction=obs_dir,
                status=status,
            )
        )

    tested = concordant + discordant
    acc = round(concordant / tested, 3) if tested > 0 else None
    return ValidationReport(
        perturbed_gene=canonical,
        perturbation_kind=perturbation_kind,
        concordant=concordant,
        discordant=discordant,
        not_significant=not_sig,
        untested_sign=untested,
        sign_concordance=acc,
        entries=entries,
    )


def promote_validated_records(
    report: ValidationReport,
    *,
    species: Species = Species.HUMAN,
    database_label: str = "Perturbation Validation",
) -> list[EvidenceRecord]:
    """Create new ``INTERVENTIONAL`` records for concordant DE-validated edges."""
    p_sign = -1 if report.perturbation_kind == "knockout" else 1
    out: list[EvidenceRecord] = []
    for entry in report.entries:
        if entry.status != "concordant":
            continue
        inferred_edge_dir = (1 if entry.observed_direction == "up" else -1) * p_sign
        effect = InteractionSign.ACTIVATION if inferred_edge_dir > 0 else InteractionSign.INHIBITION
        ctx = (
            f"{report.perturbation_kind} log2FC={entry.observed_log2fc:.3f}"
            + (f" | padj={entry.observed_padj:.2e}" if entry.observed_padj is not None else "")
        )
        out.append(
            EvidenceRecord(
                source=report.perturbed_gene,
                target=entry.target,
                effect=effect,
                database=database_label,
                species=species,
                evidence_tier=EvidenceTier.INTERVENTIONAL,
                context=ctx,
            )
        )
    return out
