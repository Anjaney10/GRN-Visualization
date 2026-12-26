"""Serialize ``GRNNetwork`` into a compact WebGL payload for Sigma.js."""

from __future__ import annotations

import math
from typing import Any

import networkx as nx

from grn_viz.core.network import GRNNetwork
from grn_viz.core.schema import ConsensusSign, MoleculeType
from grn_viz.viz.layouts import compute_layout

SIGMA_PALETTES: dict[str, dict[str, str]] = {
    "classic": {
        "activation": "#DC2626",
        "inhibition": "#2563EB",
        "unknown": "#94A3B8",
        "conflict_act": "#9333EA",
        "conflict_inh": "#C026D3",
    },
    "colorblind_safe": {
        "activation": "#009E73",
        "inhibition": "#D55E00",
        "unknown": "#94A3B8",
        "conflict_act": "#CC79A7",
        "conflict_inh": "#56B4E9",
    },
}

NODE_TYPE_COLORS: dict[MoleculeType, str] = {
    MoleculeType.TF: "#2563EB",
    MoleculeType.GENE: "#475569",
    MoleculeType.MIRNA: "#D97706",
    MoleculeType.LNCRNA: "#059669",
    MoleculeType.CIRCRNA: "#DC2626",
    MoleculeType.UNKNOWN: "#3B82F6",
}


def _activity_color(score: float, max_abs: float) -> str:
    """Map signed regulon activity score onto a blue-gray-red diverging hex color."""
    if max_abs <= 1e-9:
        return "#94A3B8"
    norm = max(-1.0, min(1.0, score / max_abs))
    if norm >= 0:
        r = int(148 + (220 - 148) * norm)
        g = int(163 + (38 - 163) * norm)
        b = int(184 + (38 - 184) * norm)
    else:
        t = -norm
        r = int(148 + (37 - 148) * t)
        g = int(163 + (99 - 163) * t)
        b = int(184 + (235 - 184) * t)
    return f"#{r:02X}{g:02X}{b:02X}"


def build_sigma_payload(
    network: GRNNetwork,
    *,
    layout: str = "layered",
    palette: str = "classic",
    max_edges: int = 3000,
    selected_pair: tuple[str, str] | None = None,
    selected_node: str | None = None,
    activity_scores: dict[str, float] | None = None,
) -> dict[str, Any]:
    """Build a JSON-serializable Graphology/Sigma.js payload from ``network``.

    Conflicting ``(source, target)`` pairs (both activation and inhibition
    evidence) are emitted as **two curved parallel edges** so researchers can
    see both regulatory signs simultaneously. Clicking either curve selects
    the shared ``(pair_source, pair_target)`` in the Evidence & DOI Inspector.
    """
    palette_key = palette if palette in SIGMA_PALETTES else "classic"
    colors = SIGMA_PALETTES[palette_key]

    all_edges = network.aggregated_edges()
    total_edges = len(all_edges)
    truncated = total_edges > max_edges
    visible_edges = all_edges[:max_edges] if truncated else all_edges

    # Keep highest-degree nodes visible when truncated, or all nodes if not.
    visible_node_set: set[str] = set()
    for edge in visible_edges:
        visible_node_set.add(edge.source)
        visible_node_set.add(edge.target)
    if not visible_node_set:
        visible_node_set.update(network.node_symbols())

    layout_graph = nx.DiGraph()
    for sym in sorted(visible_node_set):
        layout_graph.add_node(sym)
    for edge in visible_edges:
        layout_graph.add_edge(edge.source, edge.target)

    node_info_map = {info.symbol: info for info in network.nodes()}
    mol_types = {
        sym: (node_info_map[sym].molecule_type if sym in node_info_map else MoleculeType.UNKNOWN)
        for sym in visible_node_set
    }
    coords = compute_layout(layout_graph, layout=layout, molecule_types=mol_types)

    max_abs_act = max((abs(v) for v in activity_scores.values()), default=0.0) if activity_scores else 0.0
    nodes_payload: list[dict[str, Any]] = []
    for sym in sorted(visible_node_set):
        in_d = int(layout_graph.in_degree(sym))
        out_d = int(layout_graph.out_degree(sym))
        deg = in_d + out_d
        mtype = mol_types[sym]
        x_val, y_val = coords.get(sym, (0.0, 0.0))
        size = min(22.0, max(5.5, 5.0 + math.log1p(deg) * 3.6))
        if activity_scores is not None and sym in activity_scores:
            node_color = _activity_color(activity_scores[sym], max_abs_act)
        elif activity_scores is not None:
            node_color = "#CBD5E1"
        else:
            node_color = NODE_TYPE_COLORS.get(mtype, NODE_TYPE_COLORS[MoleculeType.UNKNOWN])
        nodes_payload.append(
            {
                "key": sym,
                "label": sym,
                "x": round(x_val, 4),
                "y": round(y_val, 4),
                "size": round(size, 2),
                "color": node_color,
                "molecule_type": mtype.value,
                "in_degree": in_d,
                "out_degree": out_d,
                "is_selected": selected_node == sym,
            }
        )

    edges_payload: list[dict[str, Any]] = []
    for edge in visible_edges:
        is_self_loop = edge.source == edge.target
        is_selected = selected_pair == (edge.source, edge.target)
        base_width = min(4.0, max(1.4, 1.3 + math.log1p(edge.total_references) * 0.55))
        if is_selected:
            base_width = max(base_width + 1.2, 3.2)

        common = {
            "source": edge.source,
            "target": edge.target,
            "pair_source": edge.source,
            "pair_target": edge.target,
            "consensus": edge.consensus_sign.value,
            "has_conflict": edge.has_conflict,
            "activation_count": edge.activation_count,
            "inhibition_count": edge.inhibition_count,
            "unknown_count": edge.unknown_count,
            "databases": list(edge.databases),
            "ref_count": edge.total_references,
            "is_selected": is_selected,
        }

        if edge.consensus_sign == ConsensusSign.CONFLICT:
            edges_payload.append(
                {
                    **common,
                    "key": f"{edge.source}->{edge.target}#act",
                    "type": "curved_arrow",
                    "curvature": 0.34 if is_self_loop else 0.24,
                    "color": colors["conflict_act"],
                    "size": round(base_width, 2),
                    "sign_role": "activation",
                }
            )
            edges_payload.append(
                {
                    **common,
                    "key": f"{edge.source}->{edge.target}#inh",
                    "type": "curved_bar",
                    "curvature": -0.34 if is_self_loop else -0.24,
                    "color": colors["conflict_inh"],
                    "size": round(base_width, 2),
                    "sign_role": "inhibition",
                }
            )
        elif edge.consensus_sign == ConsensusSign.ACTIVATION:
            edges_payload.append(
                {
                    **common,
                    "key": f"{edge.source}->{edge.target}",
                    "type": "curved_arrow" if is_self_loop else "arrow",
                    "curvature": 0.35 if is_self_loop else 0.0,
                    "color": colors["activation"],
                    "size": round(base_width, 2),
                    "sign_role": "activation",
                }
            )
        elif edge.consensus_sign == ConsensusSign.INHIBITION:
            edges_payload.append(
                {
                    **common,
                    "key": f"{edge.source}->{edge.target}",
                    "type": "curved_bar" if is_self_loop else "bar",
                    "curvature": 0.35 if is_self_loop else 0.0,
                    "color": colors["inhibition"],
                    "size": round(base_width, 2),
                    "sign_role": "inhibition",
                }
            )
        else:
            edges_payload.append(
                {
                    **common,
                    "key": f"{edge.source}->{edge.target}",
                    "type": "curved_unknown" if is_self_loop else "unknown",
                    "curvature": 0.35 if is_self_loop else 0.0,
                    "color": colors["unknown"],
                    "size": round(max(1.0, base_width * 0.78), 2),
                    "sign_role": "unknown",
                }
            )

    return {
        "nodes": nodes_payload,
        "edges": edges_payload,
        "palette": palette_key,
        "colors": colors,
        "node_colors": {k.value: v for k, v in NODE_TYPE_COLORS.items()},
        "layout": layout,
        "truncated": truncated,
        "total_edges": total_edges,
        "total_nodes": network.node_count,
        "visible_edges": len(visible_edges),
        "visible_nodes": len(visible_node_set),
    }
