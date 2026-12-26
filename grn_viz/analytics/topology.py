"""Network topology, master-regulator centrality, and community detection."""

from __future__ import annotations

from dataclasses import dataclass

import networkx as nx

from grn_viz.core.network import GRNNetwork


@dataclass(frozen=True)
class NodeCentralityRow:
    """Centrality metrics and regulatory role for one node."""

    symbol: str
    molecule_type: str
    in_degree: int
    out_degree: int
    total_degree: int
    betweenness: float
    pagerank: float
    scc_size: int
    role: str  # "master_regulator" | "relay_hub" | "target" | "isolated"


@dataclass(frozen=True)
class CommunitySummary:
    """Modularity community summary with top regulatory hubs."""

    community_id: int
    size: int
    top_hubs: tuple[str, ...]
    members: tuple[str, ...]


def _pure_python_pagerank(
    graph: nx.DiGraph,
    *,
    alpha: float = 0.85,
    max_iter: int = 100,
    tol: float = 1e-6,
) -> dict[str, float]:
    """Deterministic power-iteration PageRank requiring no numpy/scipy."""
    nodes = sorted(graph.nodes())
    n = len(nodes)
    if n == 0:
        return {}

    rank = {node: 1.0 / n for node in nodes}
    out_deg = {node: graph.out_degree(node) for node in nodes}
    dangling = [node for node in nodes if out_deg[node] == 0]
    preds = {node: list(graph.predecessors(node)) for node in nodes}

    for _ in range(max_iter):
        dangling_sum = alpha * sum(rank[d] for d in dangling) / n
        base = (1.0 - alpha) / n + dangling_sum
        new_rank: dict[str, float] = {}
        diff = 0.0
        for node in nodes:
            incoming = sum(rank[p] / out_deg[p] for p in preds[node] if out_deg[p] > 0)
            val = base + alpha * incoming
            new_rank[node] = val
            diff += abs(val - rank[node])
        rank = new_rank
        if diff < tol * n:
            break
    return rank


def _build_simple_digraph(network: GRNNetwork) -> nx.DiGraph:
    g = nx.DiGraph()
    for node in network.nodes():
        g.add_node(node.symbol)
    for edge in network.aggregated_edges():
        g.add_edge(edge.source, edge.target)
    return g


def compute_centrality_table(
    network: GRNNetwork,
    *,
    max_exact_betweenness_nodes: int = 350,
) -> list[NodeCentralityRow]:
    """Rank nodes by master-regulator metrics without requiring numpy/scipy."""
    g = _build_simple_digraph(network)
    n = g.number_of_nodes()
    if n == 0:
        return []

    node_types = {info.symbol: info.molecule_type.value for info in network.nodes()}
    pagerank = _pure_python_pagerank(g)

    if n <= max_exact_betweenness_nodes:
        betweenness = nx.betweenness_centrality(g, normalized=True)
    else:
        betweenness = nx.betweenness_centrality(
            g,
            k=min(100, n),
            normalized=True,
            seed=42,
        )

    scc_size_map: dict[str, int] = {}
    for comp in nx.strongly_connected_components(g):
        sz = len(comp)
        for node in comp:
            scc_size_map[node] = sz

    rows: list[NodeCentralityRow] = []
    for node in sorted(g.nodes()):
        in_d = int(g.in_degree(node))
        out_d = int(g.out_degree(node))
        tot = in_d + out_d
        if tot == 0:
            role = "isolated"
        elif out_d > 0 and in_d == 0:
            role = "master_regulator"
        elif out_d > 0:
            role = "relay_hub"
        else:
            role = "target"

        rows.append(
            NodeCentralityRow(
                symbol=node,
                molecule_type=node_types.get(node, "unknown"),
                in_degree=in_d,
                out_degree=out_d,
                total_degree=tot,
                betweenness=round(float(betweenness.get(node, 0.0)), 5),
                pagerank=round(float(pagerank.get(node, 0.0)), 5),
                scc_size=scc_size_map.get(node, 1),
                role=role,
            )
        )

    rows.sort(key=lambda r: (-r.out_degree, -r.betweenness, -r.pagerank, r.symbol))
    return rows


def detect_communities(
    network: GRNNetwork,
) -> tuple[dict[str, int], list[CommunitySummary]]:
    """Detect regulatory modules via greedy modularity on the undirected projection."""
    g = _build_simple_digraph(network)
    if g.number_of_nodes() == 0:
        return {}, []

    ug = g.to_undirected()
    if ug.number_of_edges() == 0:
        nodes = sorted(ug.nodes())
        assignment = {n: idx for idx, n in enumerate(nodes)}
        summaries = [
            CommunitySummary(idx, 1, (n,), (n,)) for idx, n in enumerate(nodes)
        ]
        return assignment, summaries

    # Louvain is ~40x faster than greedy modularity on 10k+ edge GRNs in pure Python
    # and requires no numpy/scipy.
    raw_comms = list(nx.community.louvain_communities(ug, seed=42))
    raw_comms.sort(key=lambda c: (-len(c), sorted(c)[0]))

    assignment: dict[str, int] = {}
    summaries: list[CommunitySummary] = []
    for cid, comm in enumerate(raw_comms):
        members = sorted(comm)
        for member in members:
            assignment[member] = cid
        hubs = sorted(members, key=lambda m: (-g.out_degree(m), -g.degree(m), m))[:5]
        summaries.append(
            CommunitySummary(
                community_id=cid,
                size=len(members),
                top_hubs=tuple(hubs),
                members=tuple(members),
            )
        )
    return assignment, summaries
