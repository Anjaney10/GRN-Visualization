"""Compare two GRNs or two databases inside one network (shared/unique/conflict)."""

from __future__ import annotations

from dataclasses import dataclass

from grn_viz.core.network import GRNNetwork
from grn_viz.core.schema import ConsensusSign


@dataclass(frozen=True)
class DiffEdgeRow:
    """Comparison status for one directed ``(source, target)`` pair."""

    source: str
    target: str
    sign_a: str
    sign_b: str
    status: str  # "shared_agree" | "shared_conflict" | "shared_mixed" | "only_a" | "only_b"


@dataclass(frozen=True)
class NetworkDiffReport:
    """Summary metrics and edge-by-edge diff between two regulatory graphs."""

    label_a: str
    label_b: str
    shared_agree: int
    shared_conflict: int
    shared_mixed: int
    only_a: int
    only_b: int
    jaccard_similarity: float
    sign_agreement_rate: float | None
    rows: list[DiffEdgeRow]


def compare_networks(
    net_a: GRNNetwork,
    net_b: GRNNetwork,
    *,
    label_a: str = "Network A",
    label_b: str = "Network B",
) -> NetworkDiffReport:
    """Compare directed edges and consensus signs between two ``GRNNetwork``s."""
    map_a = {(e.source, e.target): e.consensus_sign for e in net_a.aggregated_edges()}
    map_b = {(e.source, e.target): e.consensus_sign for e in net_b.aggregated_edges()}
    all_pairs = sorted(set(map_a.keys()) | set(map_b.keys()))

    definite = {ConsensusSign.ACTIVATION, ConsensusSign.INHIBITION}
    agree = conflict = mixed = only_a = only_b = 0
    rows: list[DiffEdgeRow] = []

    for src, tgt in all_pairs:
        sa = map_a.get((src, tgt))
        sb = map_b.get((src, tgt))
        if sa is not None and sb is None:
            only_a += 1
            status = "only_a"
        elif sa is None and sb is not None:
            only_b += 1
            status = "only_b"
        else:
            assert sa is not None and sb is not None
            if sa == sb and sa in definite:
                agree += 1
                status = "shared_agree"
            elif sa in definite and sb in definite and sa != sb:
                conflict += 1
                status = "shared_conflict"
            else:
                mixed += 1
                status = "shared_mixed"

        rows.append(
            DiffEdgeRow(
                source=src,
                target=tgt,
                sign_a=(sa.value if sa is not None else ""),
                sign_b=(sb.value if sb is not None else ""),
                status=status,
            )
        )

    union_n = len(all_pairs)
    inter_n = agree + conflict + mixed
    jaccard = round(inter_n / union_n, 4) if union_n > 0 else 0.0
    signed_shared = agree + conflict
    agreement_rate = round(agree / signed_shared, 4) if signed_shared > 0 else None

    return NetworkDiffReport(
        label_a=label_a,
        label_b=label_b,
        shared_agree=agree,
        shared_conflict=conflict,
        shared_mixed=mixed,
        only_a=only_a,
        only_b=only_b,
        jaccard_similarity=jaccard,
        sign_agreement_rate=agreement_rate,
        rows=rows,
    )


def compare_databases(
    network: GRNNetwork,
    db_a: str,
    db_b: str,
) -> NetworkDiffReport:
    """Compare two database subsets loaded inside ``network``."""
    net_a = network.filter_network(databases=[db_a])
    net_b = network.filter_network(databases=[db_b])
    return compare_networks(net_a, net_b, label_a=db_a, label_b=db_b)
