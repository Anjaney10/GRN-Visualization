"""Interoperable exports: GraphML, GML, SIF, Cytoscape CX2/NDEx, and vector SVG."""

from __future__ import annotations

import html
import json
import math
from typing import Any

import networkx as nx

from grn_viz.core.network import GRNNetwork
from grn_viz.core.schema import ConsensusSign, MoleculeType
from grn_viz.viz.layouts import compute_layout
from grn_viz.viz.sigma_payload import NODE_TYPE_COLORS, SIGMA_PALETTES


def _build_export_digraph(network: GRNNetwork) -> nx.DiGraph:
    """Build a flat-attribute DiGraph safe for GraphML and GML writers."""
    g = nx.DiGraph()
    for info in network.nodes():
        g.add_node(
            info.symbol,
            label=info.symbol,
            molecule_type=info.molecule_type.value,
            species=info.species.value,
        )
    for edge in network.aggregated_edges():
        g.add_edge(
            edge.source,
            edge.target,
            consensus_sign=edge.consensus_sign.value,
            has_conflict=bool(edge.has_conflict),
            activation_count=int(edge.activation_count),
            inhibition_count=int(edge.inhibition_count),
            unknown_count=int(edge.unknown_count),
            databases=";".join(edge.databases),
            evidence_tiers=";".join(t.value for t in edge.evidence_tiers),
            pmids=";".join(edge.pmids),
            dois=";".join(edge.dois),
            total_refs=int(edge.total_references),
        )
    return g


def export_graphml(network: GRNNetwork) -> str:
    """Export aggregated GRN to GraphML XML (Cytoscape / Gephi compatible)."""
    g = _build_export_digraph(network)
    return "\n".join(nx.generate_graphml(g))


def export_gml(network: GRNNetwork) -> str:
    """Export aggregated GRN to GML format."""
    g = _build_export_digraph(network)
    return "\n".join(nx.generate_gml(g))


def export_sif(network: GRNNetwork) -> str:
    """Export aggregated GRN to Cytoscape Simple Interaction Format (SIF)."""
    lines: list[str] = []
    for edge in network.aggregated_edges():
        lines.append(f"{edge.source}\t{edge.consensus_sign.value}\t{edge.target}")
    return "\n".join(lines) + ("\n" if lines else "")


def export_cx2(
    network: GRNNetwork,
    *,
    network_name: str = "GRN-Visualization Network",
) -> str:
    """Export aggregated GRN to Cytoscape Exchange v2 (CX2) JSON for NDEx/Cytoscape."""
    node_list = network.nodes()
    edge_list = network.aggregated_edges()
    id_map = {info.symbol: idx + 1 for idx, info in enumerate(node_list)}

    cx_nodes: list[dict[str, Any]] = [
        {
            "id": id_map[info.symbol],
            "v": {
                "name": info.symbol,
                "molecule_type": info.molecule_type.value,
                "species": info.species.value,
            },
        }
        for info in node_list
    ]
    cx_edges: list[dict[str, Any]] = [
        {
            "id": idx + 1,
            "s": id_map[e.source],
            "t": id_map[e.target],
            "v": {
                "interaction": e.consensus_sign.value,
                "has_conflict": e.has_conflict,
                "activation_count": e.activation_count,
                "inhibition_count": e.inhibition_count,
                "unknown_count": e.unknown_count,
                "databases": list(e.databases),
                "evidence_tiers": [t.value for t in e.evidence_tiers],
                "pmids": list(e.pmids),
                "dois": list(e.dois),
                "total_refs": e.total_references,
            },
        }
        for idx, e in enumerate(edge_list)
    ]

    cx2_doc = [
        {"CXVersion": "2.0", "hasFragments": False},
        {
            "metaData": [
                {"name": "attributeDeclarations", "elementCount": 1},
                {"name": "networkAttributes", "elementCount": 1},
                {"name": "nodes", "elementCount": len(cx_nodes)},
                {"name": "edges", "elementCount": len(cx_edges)},
            ]
        },
        {
            "attributeDeclarations": [
                {
                    "networkAttributes": {"name": {"d": "string"}},
                    "nodes": {
                        "name": {"d": "string"},
                        "molecule_type": {"d": "string"},
                        "species": {"d": "string"},
                    },
                    "edges": {
                        "interaction": {"d": "string"},
                        "has_conflict": {"d": "boolean"},
                        "activation_count": {"d": "integer"},
                        "inhibition_count": {"d": "integer"},
                        "unknown_count": {"d": "integer"},
                        "databases": {"d": "list_of_string"},
                        "evidence_tiers": {"d": "list_of_string"},
                        "pmids": {"d": "list_of_string"},
                        "dois": {"d": "list_of_string"},
                        "total_refs": {"d": "integer"},
                    },
                }
            ]
        },
        {"networkAttributes": [{"name": network_name}]},
        {"nodes": cx_nodes},
        {"edges": cx_edges},
        {"status": [{"error": "", "success": True}]},
    ]
    return json.dumps(cx2_doc, indent=2, ensure_ascii=False)


def export_svg(
    network: GRNNetwork,
    *,
    layout: str = "layered",
    palette: str = "classic",
    width: int = 1000,
    height: int = 720,
    max_edges: int = 400,
) -> str:
    """Render a standalone publication-ready vector SVG of the active subnetwork."""
    colors = SIGMA_PALETTES.get(palette, SIGMA_PALETTES["classic"])
    all_edges = network.aggregated_edges()
    edges = all_edges[:max_edges]
    truncated = len(all_edges) > max_edges

    nodes_set: set[str] = set()
    for e in edges:
        nodes_set.add(e.source)
        nodes_set.add(e.target)
    if not nodes_set:
        nodes_set.update(network.node_symbols())

    g = nx.DiGraph()
    for sym in sorted(nodes_set):
        g.add_node(sym)
    for e in edges:
        g.add_edge(e.source, e.target)

    mol_map = {n.symbol: n.molecule_type for n in network.nodes()}
    raw_pos = compute_layout(g, layout=layout, molecule_types=mol_map)

    margin = 70.0
    legend_h = 44.0
    draw_w = width - 2 * margin
    draw_h = height - 2 * margin - legend_h

    if raw_pos:
        xs = [xy[0] for xy in raw_pos.values()]
        ys = [xy[1] for xy in raw_pos.values()]
        min_x, max_x = min(xs), max(xs)
        min_y, max_y = min(ys), max(ys)
        span_x = max(1e-6, max_x - min_x)
        span_y = max(1e-6, max_y - min_y)
        screen_pos = {
            n: (
                margin + ((xy[0] - min_x) / span_x) * draw_w if len(raw_pos) > 1 else width / 2.0,
                margin + ((max_y - xy[1]) / span_y) * draw_h if len(raw_pos) > 1 else (height - legend_h) / 2.0,
            )
            for n, xy in raw_pos.items()
        }
    else:
        screen_pos = {}

    def marker_id(name: str) -> str:
        return f"m-{name}"

    parts: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" font-family="Arial, sans-serif">',
        "<defs>",
    ]
    for name in ("activation", "conflict_act", "unknown"):
        c = colors[name]
        parts.append(
            f'<marker id="{marker_id(name)}" viewBox="0 0 10 10" refX="9" refY="5" '
            f'markerWidth="7" markerHeight="7" orient="auto-start-reverse">'
            f'<path d="M 0 1 L 10 5 L 0 9 z" fill="{c}"/></marker>'
        )
    for name in ("inhibition", "conflict_inh"):
        c = colors[name]
        parts.append(
            f'<marker id="{marker_id(name)}" viewBox="0 0 6 12" refX="4" refY="6" '
            f'markerWidth="7" markerHeight="10" orient="auto">'
            f'<rect x="2.2" y="1" width="2.2" height="10" fill="{c}"/></marker>'
        )
    parts.append("</defs>")
    parts.append(f'<rect width="{width}" height="{height}" fill="#ffffff"/>')

    node_radius = 16.0 if len(nodes_set) <= 35 else 11.0

    def draw_edge_path(x1: float, y1: float, x2: float, y2: float, curve: float, color: str, marker: str, dash: str = "") -> str:
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        if x1 == x2 and y1 == y2:
            r = node_radius + 12.0
            return (
                f'<path d="M {x1 + node_radius * 0.6:.1f} {y1 - node_radius * 0.8:.1f} '
                f'C {x1 + r * 1.4:.1f} {y1 - r * 1.9:.1f}, {x1 - r * 1.4:.1f} {y1 - r * 1.9:.1f}, '
                f'{x1 - node_radius * 0.6:.1f} {y1 - node_radius * 0.8:.1f}" '
                f'fill="none" stroke="{color}" stroke-width="1.8"{dash_attr} marker-end="url(#{marker_id(marker)})"/>'
            )
        dx, dy = x2 - x1, y2 - y1
        dist = math.hypot(dx, dy) or 1.0
        ux, uy = dx / dist, dy / dist
        sx, sy = x1 + ux * node_radius, y1 + uy * node_radius
        ex, ey = x2 - ux * (node_radius + 2.0), y2 - uy * (node_radius + 2.0)
        if abs(curve) < 1e-6:
            return (
                f'<line x1="{sx:.1f}" y1="{sy:.1f}" x2="{ex:.1f}" y2="{ey:.1f}" '
                f'stroke="{color}" stroke-width="1.8"{dash_attr} marker-end="url(#{marker_id(marker)})"/>'
            )
        mx, my = (sx + ex) / 2.0, (sy + ey) / 2.0
        nx_v, ny_v = -uy, ux
        cx = mx + nx_v * dist * curve
        cy = my + ny_v * dist * curve
        return (
            f'<path d="M {sx:.1f} {sy:.1f} Q {cx:.1f} {cy:.1f} {ex:.1f} {ey:.1f}" '
            f'fill="none" stroke="{color}" stroke-width="1.8"{dash_attr} marker-end="url(#{marker_id(marker)})"/>'
        )

    parts.append('<g id="edges">')
    for e in edges:
        x1, y1 = screen_pos[e.source]
        x2, y2 = screen_pos[e.target]
        if e.consensus_sign == ConsensusSign.CONFLICT:
            parts.append(draw_edge_path(x1, y1, x2, y2, 0.22, colors["conflict_act"], "conflict_act"))
            parts.append(draw_edge_path(x1, y1, x2, y2, -0.22, colors["conflict_inh"], "conflict_inh"))
        elif e.consensus_sign == ConsensusSign.ACTIVATION:
            parts.append(draw_edge_path(x1, y1, x2, y2, 0.0, colors["activation"], "activation"))
        elif e.consensus_sign == ConsensusSign.INHIBITION:
            parts.append(draw_edge_path(x1, y1, x2, y2, 0.0, colors["inhibition"], "inhibition"))
        else:
            parts.append(draw_edge_path(x1, y1, x2, y2, 0.0, colors["unknown"], "unknown", dash="5,4"))
    parts.append("</g>")

    parts.append('<g id="nodes">')
    font_size = 11 if len(nodes_set) <= 45 else 9
    for sym in sorted(nodes_set):
        x, y = screen_pos[sym]
        mtype = mol_map.get(sym, MoleculeType.UNKNOWN)
        color = NODE_TYPE_COLORS.get(mtype, NODE_TYPE_COLORS[MoleculeType.UNKNOWN])
        parts.append(
            f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{node_radius:.1f}" '
            f'fill="#ffffff" stroke="{color}" stroke-width="2.2"/>'
        )
        parts.append(
            f'<text x="{x:.1f}" y="{y + 3.5:.1f}" text-anchor="middle" '
            f'font-size="{font_size}" font-weight="600" fill="#0f172a">{html.escape(sym)}</text>'
        )
    parts.append("</g>")

    # Legend bar
    ly = height - 18
    note = f" (showing first {max_edges} of {len(all_edges)} edges)" if truncated else ""
    parts.append(
        f'<g font-size="11" fill="#334155">'
        f'<text x="20" y="{ly}">Activation (arrow): {colors["activation"]}  |  '
        f'Inhibition (T-bar): {colors["inhibition"]}  |  '
        f'Unknown (dashed): {colors["unknown"]}  |  '
        f'Conflict (split): {colors["conflict_act"]} / {colors["conflict_inh"]}{html.escape(note)}</text>'
        f"</g>"
    )
    parts.append("</svg>")
    return "\n".join(parts)
